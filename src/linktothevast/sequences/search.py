"""Compare all structure sequences with all activity sequences using BLAST (decision D3).

``linktothevast link sequences``:

1. Exports ``core.activity_sequences`` to FASTA and builds a BLAST database
   from it, and exports ``core.structure_sequences`` as query chunks. Both are
   written under their sequence MD5, not under the generated key.
2. Runs ``blastp`` chunk by chunk (structure sequences as queries, the smaller
   activity set as the database) into one tabular hit file per chunk.
3. Loads the hit files into ``derived.sequence_alignments`` (all stored HSPs,
   with BLAST's trace-back) and ``derived.sequence_matches`` (one row per
   sequence pair: its chained alignment, the coverages, and the best-match flags),
   mapping the MD5s back to the current keys. A pair with several HSPs is
   merged over its collinear HSPs (``sequences/hsp_chain.py``, D3 amendment of
   2026-12-11), so an interrupted construct (a GPCR with an inserted fusion
   partner, a two-segment ligand-binding domain) is judged as a whole; the
   chained HSPs are marked ``is_chained``.

Why it is organized this way:

- **Resumable and reusable.** The run's directory is named after a fingerprint
  of everything that could change the hits: BLAST+ version, parameters, and
  both sequence sets (:func:`blast.fingerprint`). Inside it, each chunk is
  recorded in ``manifest.json`` only once its hit file is complete, so an
  interrupted search continues where it stopped. Because the FASTA files are
  keyed by sequence MD5, a rebuild of ``core`` (which renumbers the sequences
  and, through ``TRUNCATE ... CASCADE``, empties these tables) does not
  invalidate the hits: ``--reload-only`` maps the existing files onto the new
  keys in minutes instead of searching again.
- **No parsing on the way into the database.** BLAST's tabular output is
  already valid input for ``COPY ... FROM STDIN``, so the hit files are
  streamed into a staging table unchanged (:data:`blast.OUTFMT_COLUMNS`).
- **Everything is kept on disk, the thresholds only decide what is stored.**
  The hit files hold every hit down to the search E-value; the storage
  thresholds (``sequences/rules.py``) are applied when loading, so a lower
  threshold costs a reload, not a new search.

A sequence pair's hits all come from the same chunk (a query sequence is in
exactly one chunk), so the per-pair work -- ranking and chaining the HSPs --
is done per chunk file and the staging table stays small.
"""

from __future__ import annotations

import json
import logging
import subprocess
import time
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from itertools import groupby
from pathlib import Path
from typing import Any

from sqlalchemy import Connection, text

from linktothevast.db.engine import CORE_SCHEMA, DERIVED_SCHEMA, make_engine
from linktothevast.ingestion.base import Manifest, utc_now
from linktothevast.ingestion.entries import copy_rows
from linktothevast.linking.sides import (
    MUST_MATCH_SEQUENCES,
    LinkError,
    require_matching_builds,
)
from linktothevast.sequences import blast
from linktothevast.sequences.fasta import MIN_SEQUENCE_LENGTH, write_fasta
from linktothevast.sequences.hsp_chain import (
    MAX_OVERLAP,
    MIN_HSP_IDENTITY,
    Hsp,
    chain_hsps,
    merge_chain,
)
from linktothevast.sequences.rules import (
    STORE_MIN_COVERAGE,
    STORE_MIN_IDENTITY,
    TargetRule,
)

logger = logging.getLogger(__name__)

C, D = CORE_SCHEMA, DERIVED_SCHEMA
SOURCE = "blast"
#: Component name in ``derived.run_info``.
COMPONENT = "sequence_alignments"
#: Query sequences per ``blastp`` call: small enough to restart cheaply, large
#: enough that starting BLAST and reading the database is not the main cost.
DEFAULT_CHUNK_SIZE = 2_000
WORK_MEM = "512MB"
#: Bytes per read when streaming a hit file into ``COPY``.
BLOCK = 1 << 20

#: Emptied by a load: these, and the tables built on them (target and entry links).
TABLES = (
    "sequence_alignments",
    "sequence_matches",
    "target_links",
    "entry_link_details",
    "entry_links",
)


class BlastRunError(RuntimeError):
    """A BLAST+ command failed."""


@dataclass
class SearchResult:
    directory: Path
    fingerprint: str
    blast_version: str
    sample: str
    n_structure_sequences: int = 0
    n_activity_sequences: int = 0
    n_chunks: int = 0
    n_chunks_searched: int = 0
    n_hits: int = 0
    n_alignments: int = 0
    n_matches: int = 0
    n_linked_matches: int = 0
    #: Pairs with several HSPs that were chained (D3 amendment), and stored matches
    #: whose chain has more than one HSP.
    n_multi_hsp_pairs: int = 0
    n_chained_matches: int = 0
    seconds: dict[str, float] = field(default_factory=dict)


# --- Export ------------------------------------------------------------------

#: One fingerprint per sequence set: the MD5 of its sorted sequence MD5s, so the
#: cached hits are reused exactly while the set is unchanged.
SET_FINGERPRINT = """
SELECT COALESCE(md5(string_agg(sequence_md5, ',' ORDER BY sequence_md5)), 'empty'), COUNT(*)
FROM {schema}.{table} WHERE length >= :min_length
"""

SEQUENCES = """
SELECT sequence_md5, sequence FROM {schema}.{table}
WHERE length >= :min_length ORDER BY sequence_md5
"""


def set_fingerprint(conn: Connection, table: str, min_length: int) -> tuple[str, int]:
    digest, count = conn.execute(
        text(SET_FINGERPRINT.format(schema=C, table=table)), {"min_length": min_length}
    ).one()
    return digest, count


def _sequences(conn: Connection, table: str, min_length: int) -> Iterator[tuple[str, str]]:
    statement = text(SEQUENCES.format(schema=C, table=table)).execution_options(
        stream_results=True, yield_per=1_000
    )
    result = conn.execute(statement, {"min_length": min_length})
    yield from result


def _chunks(records: Iterable[tuple[str, str]], size: int) -> Iterator[list[tuple[str, str]]]:
    chunk: list[tuple[str, str]] = []
    for record in records:
        chunk.append(record)
        if len(chunk) >= size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def _require_tables(conn: Connection, tables: Iterable[str]) -> None:
    missing = [
        t
        for t in tables
        if conn.execute(text("SELECT to_regclass(:name)"), {"name": f"{D}.{t}"}).scalar() is None
    ]
    if missing:
        raise LinkError(
            f"Tables {', '.join(missing)} are missing from schema {D}; "
            "run `alembic upgrade head` first"
        )


# --- Running BLAST -----------------------------------------------------------


def _run(command: list[str], run: Callable[..., subprocess.CompletedProcess[Any]]) -> None:
    logger.debug("Running %s", " ".join(command))
    try:
        completed = run(command, capture_output=True, text=True)
    except OSError as exc:
        raise blast.BlastNotInstalledError(f"Cannot run {command[0]}: {exc}") from exc
    if completed.returncode != 0:
        raise BlastRunError(
            f"{command[0]} failed with exit code {completed.returncode}: "
            f"{(completed.stderr or '').strip()}"
        )


def _chunk_name(index: int) -> str:
    return f"chunk_{index:04d}"


def prepare(
    conn: Connection,
    directory: Path,
    manifest: Manifest,
    *,
    min_length: int,
    chunk_size: int,
    run: Callable[..., subprocess.CompletedProcess[Any]],
) -> int:
    """Write the FASTA files and the BLAST database; returns the number of query chunks."""
    activity_fasta = directory / "activity.fasta"
    if not (manifest.is_done("activity_fasta") and activity_fasta.is_file()):
        count = write_fasta(activity_fasta, _sequences(conn, "activity_sequences", min_length))
        manifest.record("activity_fasta", status="complete", n_sequences=count)
        logger.info("Wrote %d activity sequences to %s", count, activity_fasta)

    database = directory / "db" / "activity"
    if not manifest.is_done("database"):
        database.parent.mkdir(parents=True, exist_ok=True)
        _run(
            blast.makeblastdb_command(activity_fasta, database, title="activity_sequences"),
            run,
        )
        manifest.record("database", status="complete", path=str(database))
        logger.info("Built the BLAST database %s", database)

    queries = manifest.items.get("queries", {})
    if queries.get("status") == "complete" and queries.get("chunk_size") == chunk_size:
        return int(queries["n_chunks"])
    n_chunks = 0
    n_sequences = 0
    for index, chunk in enumerate(
        _chunks(_sequences(conn, "structure_sequences", min_length), chunk_size), start=1
    ):
        write_fasta(directory / "queries" / f"{_chunk_name(index)}.fasta", chunk)
        n_chunks, n_sequences = index, n_sequences + len(chunk)
    manifest.record(
        "queries",
        status="complete",
        n_chunks=n_chunks,
        chunk_size=chunk_size,
        n_sequences=n_sequences,
    )
    logger.info("Wrote %d structure sequences in %d chunks", n_sequences, n_chunks)
    return n_chunks


def search_chunks(
    directory: Path,
    manifest: Manifest,
    n_chunks: int,
    *,
    params: blast.BlastParams,
    run: Callable[..., subprocess.CompletedProcess[Any]],
) -> int:
    """Run ``blastp`` for every chunk that has no complete hit file yet."""
    database = directory / "db" / "activity"
    searched = 0
    for index in range(1, n_chunks + 1):
        name = _chunk_name(index)
        hits = directory / "hits" / f"{name}.tsv"
        if manifest.is_done(name) and hits.is_file():
            continue
        hits.parent.mkdir(parents=True, exist_ok=True)
        partial = hits.with_name(hits.name + ".part")
        started = time.monotonic()
        _run(
            blast.blastp_command(
                directory / "queries" / f"{name}.fasta", database, partial, params=params
            ),
            run,
        )
        partial.replace(hits)
        elapsed = time.monotonic() - started
        searched += 1
        manifest.record(
            name, status="complete", bytes=hits.stat().st_size, seconds=round(elapsed, 1)
        )
        logger.info(
            "Searched chunk %d/%d in %.0f s (%.1f MB of hits)",
            index,
            n_chunks,
            elapsed,
            hits.stat().st_size / 1e6,
        )
    return searched


# --- Loading -----------------------------------------------------------------

HITS_DDL = """
CREATE TEMP TABLE tmp_hits (
    hit_id bigserial,
    structure_md5 text, activity_md5 text, identity numeric, alignment_length integer,
    n_mismatches integer, n_gap_opens integer, n_gaps integer,
    structure_start integer, structure_end integer, activity_start integer, activity_end integer,
    structure_length integer, activity_length integer, n_identical integer,
    evalue double precision, bit_score double precision, score integer, btop text
)
"""

#: Coverage is the alignment's span on a sequence, in percent of its length.
STRUCTURE_COVERAGE = "100.0 * (h.structure_end - h.structure_start + 1) / h.structure_length"
ACTIVITY_COVERAGE = "100.0 * (h.activity_end - h.activity_start + 1) / h.activity_length"
SHORTER_COVERAGE = (
    f"CASE WHEN h.structure_length <= h.activity_length THEN {STRUCTURE_COVERAGE} "
    f"ELSE {ACTIVITY_COVERAGE} END"
)

#: HSPs per sequence pair of the chunk, and the best HSP identity.
PAIRS_DDL = """
CREATE TEMP TABLE tmp_pairs AS
SELECT structure_md5, activity_md5, COUNT(*) AS n_hsps, max(identity) AS max_identity
FROM tmp_hits GROUP BY 1, 2
"""

#: The HSPs of the pairs with several, for chaining in Python (``sequences/hsp_chain.py``);
#: a pair none of whose HSPs reaches the storage identity cannot be stored anyway.
MULTI_HITS = """
SELECT h.structure_md5, h.activity_md5, h.hit_id, h.identity, h.n_identical,
       h.alignment_length, h.n_mismatches, h.n_gaps, h.structure_start, h.structure_end,
       h.activity_start, h.activity_end, h.structure_length, h.activity_length, h.evalue,
       h.bit_score, h.btop
FROM tmp_hits h
JOIN tmp_pairs p ON p.structure_md5 = h.structure_md5 AND p.activity_md5 = h.activity_md5
WHERE p.n_hsps > 1 AND p.max_identity >= :min_identity
ORDER BY h.structure_md5, h.activity_md5
"""

CHAINED_DDL = "CREATE TEMP TABLE tmp_chained (hit_id bigint PRIMARY KEY)"
MERGED_DDL = """
CREATE TEMP TABLE tmp_merged (
    structure_md5 text, activity_md5 text, identity numeric, n_identical integer,
    alignment_length integer, n_mismatches integer, n_gaps integer,
    evalue double precision, bit_score double precision, structure_coverage numeric,
    activity_coverage numeric, shorter_coverage numeric, best_hsp_identity numeric,
    best_hsp_shorter_coverage numeric, n_chained_hsps integer
)
"""
MERGED_COLUMNS = (
    "structure_md5", "activity_md5", "identity", "n_identical", "alignment_length",
    "n_mismatches", "n_gaps", "evalue", "bit_score", "structure_coverage", "activity_coverage",
    "shorter_coverage", "best_hsp_identity", "best_hsp_shorter_coverage", "n_chained_hsps",
)  # fmt: skip

#: Every sequence pair of the chunk with its (chained) match: a pair with one HSP as it
#: is, a pair with several as merged in Python (D3 amendment, 2026-12-11).
BEST_DDL = f"""
CREATE TEMP TABLE tmp_best AS
SELECT h.structure_md5, h.activity_md5, h.identity, h.n_identical, h.alignment_length,
       h.n_mismatches, h.n_gaps, h.evalue, h.bit_score, p.n_hsps,
       {STRUCTURE_COVERAGE} AS structure_coverage,
       {ACTIVITY_COVERAGE} AS activity_coverage,
       {SHORTER_COVERAGE} AS shorter_coverage,
       h.identity AS best_hsp_identity, {SHORTER_COVERAGE} AS best_hsp_shorter_coverage,
       1 AS n_chained_hsps
FROM tmp_hits h
JOIN tmp_pairs p ON p.structure_md5 = h.structure_md5 AND p.activity_md5 = h.activity_md5
WHERE p.n_hsps = 1
UNION ALL
SELECT m.structure_md5, m.activity_md5, m.identity, m.n_identical, m.alignment_length,
       m.n_mismatches, m.n_gaps, m.evalue, m.bit_score, p.n_hsps, m.structure_coverage,
       m.activity_coverage, m.shorter_coverage, m.best_hsp_identity,
       m.best_hsp_shorter_coverage, m.n_chained_hsps
FROM tmp_merged m
JOIN tmp_pairs p ON p.structure_md5 = m.structure_md5 AND p.activity_md5 = m.activity_md5
"""

#: Pairs worth storing: the thresholds apply to the pair's (chained) match, so a
#: stored pair keeps all of its alignments.
KEPT_DDL = """
CREATE TEMP TABLE tmp_kept AS
SELECT b.structure_md5, b.activity_md5, b.n_hsps
FROM tmp_best b
WHERE b.identity >= :min_identity AND b.shorter_coverage >= :min_coverage
"""

INSERT_ALIGNMENTS = f"""
INSERT INTO {D}.sequence_alignments
    (structure_sequence_id, activity_sequence_id, hsp_index, identity, n_identical,
     alignment_length, n_mismatches, n_gap_opens, n_gaps, structure_start, structure_end,
     activity_start, activity_end, evalue, bit_score, score, btop, is_chained)
SELECT s.structure_sequence_id, a.activity_sequence_id,
       row_number() OVER (
           PARTITION BY s.structure_sequence_id, a.activity_sequence_id
           ORDER BY h.bit_score DESC, h.evalue, h.structure_start, h.activity_start, h.hit_id),
       h.identity, h.n_identical, h.alignment_length, h.n_mismatches, h.n_gap_opens, h.n_gaps,
       h.structure_start, h.structure_end, h.activity_start, h.activity_end,
       h.evalue, h.bit_score, h.score, h.btop,
       k.n_hsps = 1 OR c.hit_id IS NOT NULL
FROM tmp_hits h
JOIN tmp_kept k ON k.structure_md5 = h.structure_md5 AND k.activity_md5 = h.activity_md5
JOIN {C}.structure_sequences s ON s.sequence_md5 = h.structure_md5
JOIN {C}.activity_sequences a ON a.sequence_md5 = h.activity_md5
LEFT JOIN tmp_chained c ON c.hit_id = h.hit_id
ON CONFLICT DO NOTHING
"""

INSERT_MATCHES = f"""
INSERT INTO {D}.sequence_matches
    (structure_sequence_id, activity_sequence_id, identity, n_identical, alignment_length,
     n_mismatches, n_gaps, structure_coverage, activity_coverage, shorter_coverage, evalue,
     bit_score, n_hsps, n_chained_hsps, best_hsp_identity, best_hsp_shorter_coverage)
SELECT s.structure_sequence_id, a.activity_sequence_id, b.identity, b.n_identical,
       b.alignment_length, b.n_mismatches, b.n_gaps, b.structure_coverage,
       b.activity_coverage, b.shorter_coverage, b.evalue, b.bit_score,
       LEAST(k.n_hsps, 32767), LEAST(b.n_chained_hsps, 32767), b.best_hsp_identity,
       b.best_hsp_shorter_coverage
FROM tmp_best b
JOIN tmp_kept k ON k.structure_md5 = b.structure_md5 AND k.activity_md5 = b.activity_md5
JOIN {C}.structure_sequences s ON s.sequence_md5 = b.structure_md5
JOIN {C}.activity_sequences a ON a.sequence_md5 = b.activity_md5
ON CONFLICT DO NOTHING
"""

#: The best match of each sequence (both directions) and the identity rule of D3,
#: in one pass over the finished table.
FLAG_MATCHES = f"""
WITH ranked AS (
    SELECT structure_sequence_id, activity_sequence_id,
           row_number() OVER (PARTITION BY structure_sequence_id
                              ORDER BY bit_score DESC, identity DESC, activity_sequence_id)
               AS rank_structure,
           row_number() OVER (PARTITION BY activity_sequence_id
                              ORDER BY bit_score DESC, identity DESC, structure_sequence_id)
               AS rank_activity
    FROM {D}.sequence_matches
)
UPDATE {D}.sequence_matches m
SET is_best_for_structure = r.rank_structure = 1,
    is_best_for_activity = r.rank_activity = 1,
    is_linked = m.identity >= :min_identity AND m.shorter_coverage >= :min_coverage
                AND m.evalue <= :max_evalue
FROM ranked r
WHERE r.structure_sequence_id = m.structure_sequence_id
  AND r.activity_sequence_id = m.activity_sequence_id
"""


def chain_pairs(conn: Connection, *, min_identity: float) -> int:
    """Chain the HSPs of every pair with several (``sequences/hsp_chain.py``) into
    ``tmp_merged`` (one row per pair) and ``tmp_chained`` (the HSPs used); return the
    number of pairs."""
    result = conn.execute(text(MULTI_HITS), {"min_identity": min_identity})
    merged_rows: list[tuple] = []
    chained_ids: list[tuple[int]] = []
    for (structure_md5, activity_md5), rows in groupby(result, key=lambda r: (r[0], r[1])):
        hsps = [
            Hsp(
                hit_id=r.hit_id,
                identity=float(r.identity),
                n_identical=r.n_identical,
                alignment_length=r.alignment_length,
                n_mismatches=r.n_mismatches,
                n_gaps=r.n_gaps,
                structure_start=r.structure_start,
                structure_end=r.structure_end,
                activity_start=r.activity_start,
                activity_end=r.activity_end,
                structure_length=r.structure_length,
                activity_length=r.activity_length,
                evalue=r.evalue,
                bit_score=r.bit_score,
                btop=r.btop,
            )
            for r in rows
        ]
        match = merge_chain(chain_hsps(hsps))
        merged_rows.append(
            (
                structure_md5,
                activity_md5,
                match.identity,
                match.n_identical,
                match.alignment_length,
                match.n_mismatches,
                match.n_gaps,
                match.evalue,
                match.bit_score,
                match.structure_coverage,
                match.activity_coverage,
                match.shorter_coverage,
                match.best_hsp_identity,
                match.best_hsp_shorter_coverage,
                match.n_chained,
            )  # fmt: skip
        )
        chained_ids.extend((hit_id,) for hit_id in match.hit_ids)
    copy_rows(conn, "tmp_merged", MERGED_COLUMNS, merged_rows)
    copy_rows(conn, "tmp_chained", ("hit_id",), chained_ids)
    return len(merged_rows)


def copy_hits(conn: Connection, path: Path) -> int:
    """Stream a tabular BLAST hit file into ``tmp_hits`` with ``COPY``.

    The file is not parsed: ``-outfmt 6`` is tab separated, cannot contain a tab,
    a backslash, or a quote in any field, and so is valid ``COPY`` text input.
    """
    statement = f"COPY tmp_hits ({', '.join(blast.OUTFMT_COLUMNS)}) FROM STDIN"
    with (
        conn.connection.driver_connection.cursor() as cursor,
        path.open("rb") as handle,
    ):
        with cursor.copy(statement) as copy:
            while block := handle.read(BLOCK):
                copy.write(block)
        return cursor.rowcount or 0


def load_hits(
    conn: Connection,
    directory: Path,
    n_chunks: int,
    *,
    min_identity: float,
    min_coverage: float,
    rule: TargetRule,
    result: SearchResult,
) -> None:
    """Rebuild ``sequence_alignments`` and ``sequence_matches`` from the hit files."""
    conn.execute(text(f"SET work_mem = '{WORK_MEM}'"))
    conn.execute(text(f"TRUNCATE {', '.join(f'{D}.{t}' for t in TABLES)}"))
    conn.execute(text(HITS_DDL))
    for index in range(1, n_chunks + 1):
        path = directory / "hits" / f"{_chunk_name(index)}.tsv"
        if not path.is_file():
            raise LinkError(f"Missing hit file {path}; run `link sequences` without --reload-only")
        conn.execute(text("TRUNCATE tmp_hits"))
        result.n_hits += copy_hits(conn, path)
        conn.execute(text("ANALYZE tmp_hits"))
        conn.execute(text(PAIRS_DDL))
        conn.execute(text("CREATE INDEX ON tmp_pairs (structure_md5, activity_md5)"))
        conn.execute(text("ANALYZE tmp_pairs"))
        conn.execute(text(CHAINED_DDL))
        conn.execute(text(MERGED_DDL))
        result.n_multi_hsp_pairs += chain_pairs(conn, min_identity=min_identity)
        conn.execute(text("ANALYZE tmp_merged"))
        conn.execute(text("ANALYZE tmp_chained"))
        conn.execute(text(BEST_DDL))
        conn.execute(text(KEPT_DDL), {"min_identity": min_identity, "min_coverage": min_coverage})
        conn.execute(text("CREATE INDEX ON tmp_kept (structure_md5, activity_md5)"))
        conn.execute(text("ANALYZE tmp_best"))
        conn.execute(text("ANALYZE tmp_kept"))
        conn.execute(text(INSERT_ALIGNMENTS))
        conn.execute(text(INSERT_MATCHES))
        conn.execute(text("DROP TABLE tmp_best, tmp_kept, tmp_pairs, tmp_merged, tmp_chained"))
        if index % 10 == 0 or index == n_chunks:
            logger.info("Loaded the hits of %d/%d chunks", index, n_chunks)
    conn.execute(text(FLAG_MATCHES), rule.params())
    result.n_alignments = conn.execute(
        text(f"SELECT COUNT(*) FROM {D}.sequence_alignments")
    ).scalar_one()
    result.n_matches, result.n_linked_matches, result.n_chained_matches = conn.execute(
        text(
            f"SELECT COUNT(*), COUNT(*) FILTER (WHERE is_linked), "
            f"COUNT(*) FILTER (WHERE n_chained_hsps > 1) FROM {D}.sequence_matches"
        )
    ).one()


def record_run_info(conn: Connection, component: str, info: dict[str, Any]) -> None:
    """Replace a component's rows in ``derived.run_info`` (as ``core.build_info``)."""
    conn.execute(
        text(f"DELETE FROM {D}.run_info WHERE component = :component"), {"component": component}
    )
    conn.execute(
        text(f"INSERT INTO {D}.run_info (component, key, value) VALUES (:c, :k, :v)"),
        [
            {"c": component, "k": key, "v": None if value is None else str(value)}
            for key, value in {"run_at": utc_now(), **info}.items()
        ],
    )


def search_sequences(
    database_url: str,
    data_dir: Path,
    *,
    params: blast.BlastParams | None = None,
    chunk_size: int = DEFAULT_CHUNK_SIZE,
    min_length: int = MIN_SEQUENCE_LENGTH,
    min_identity: float = STORE_MIN_IDENTITY,
    min_coverage: float = STORE_MIN_COVERAGE,
    rule: TargetRule | None = None,
    reload_only: bool = False,
    run: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
) -> SearchResult:
    """BLAST all structure sequences against all activity sequences and store the hits.

    ``reload_only`` skips BLAST and only maps the hit files of the matching run
    directory onto the current keys (after a rebuild of ``core``).
    """
    params = params or blast.BlastParams()
    rule = rule or TargetRule()
    version = blast.blast_version(run=run)
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            sides = require_matching_builds(conn, MUST_MATCH_SEQUENCES)
            _require_tables(conn, TABLES)
            structure_set, n_structure = set_fingerprint(conn, "structure_sequences", min_length)
            activity_set, n_activity = set_fingerprint(conn, "activity_sequences", min_length)
            if not n_structure or not n_activity:
                raise LinkError(
                    f"Nothing to compare: {n_structure} structure and {n_activity} activity "
                    f"sequences of at least {min_length} residues"
                )
            digest = blast.fingerprint(
                params=params,
                version=version,
                structure_set=structure_set,
                activity_set=activity_set,
                extra={"min_length": min_length, "chunk_size": chunk_size},
            )
            directory = data_dir / SOURCE / digest[:12]
            result = SearchResult(
                directory=directory,
                fingerprint=digest,
                blast_version=version,
                sample=sides["sample"],
                n_structure_sequences=n_structure,
                n_activity_sequences=n_activity,
            )
            manifest = Manifest.load_or_create(directory, source=SOURCE, release=digest[:12])
            manifest.data["search"] = {
                "blast_version": version,
                "params": params.as_dict(),
                "min_length": min_length,
                "chunk_size": chunk_size,
                "structure_set": structure_set,
                "activity_set": activity_set,
                "n_structure_sequences": n_structure,
                "n_activity_sequences": n_activity,
                "sample": sides["sample"],
            }
            manifest.save()
            logger.info(
                "Comparing %d structure with %d activity sequences in %s",
                n_structure,
                n_activity,
                directory,
            )

            started = time.monotonic()
            if reload_only:
                queries = manifest.items.get("queries", {})
                if queries.get("status") != "complete":
                    raise LinkError(
                        f"{directory} has no complete search to reload; run without --reload-only"
                    )
                n_chunks = int(queries["n_chunks"])
            else:
                n_chunks = prepare(
                    conn,
                    directory,
                    manifest,
                    min_length=min_length,
                    chunk_size=chunk_size,
                    run=run,
                )
                result.seconds["prepare"] = time.monotonic() - started
                started = time.monotonic()
                result.n_chunks_searched = search_chunks(
                    directory, manifest, n_chunks, params=params, run=run
                )
                result.seconds["blastp"] = time.monotonic() - started
            result.n_chunks = n_chunks
            manifest.mark_complete()

            started = time.monotonic()
            load_hits(
                conn,
                directory,
                n_chunks,
                min_identity=min_identity,
                min_coverage=min_coverage,
                rule=rule,
                result=result,
            )
            result.seconds["load"] = time.monotonic() - started
            record_run_info(
                conn,
                COMPONENT,
                {
                    "blast_version": version,
                    "blast_params": json.dumps(params.as_dict(), sort_keys=True),
                    "fingerprint": digest,
                    "directory": str(directory),
                    "sample": sides["sample"],
                    "min_sequence_length": min_length,
                    "store_min_identity": min_identity,
                    "store_min_coverage": min_coverage,
                    "n_structure_sequences": n_structure,
                    "n_activity_sequences": n_activity,
                    "n_chunks": n_chunks,
                    "n_hits": result.n_hits,
                    "n_alignments": result.n_alignments,
                    "n_matches": result.n_matches,
                    "hsp_chaining": json.dumps(
                        {"max_overlap": MAX_OVERLAP, "min_hsp_identity": MIN_HSP_IDENTITY}
                    ),
                    "n_chained_matches": result.n_chained_matches,
                },
            )
            conn.commit()
            for table in ("sequence_alignments", "sequence_matches"):
                conn.execute(text(f"ANALYZE {D}.{table}"))
            conn.commit()
    finally:
        engine.dispose()
    return result
