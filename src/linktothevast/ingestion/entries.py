"""Shared steps for building the ``core`` tables of one side (structure or activity).

A build runs on a single connection to the ``linker`` database:

1. Source rows are collected into session-local temporary tables (``tmp_*``),
   committed as they go. Temporary tables need no cleanup and are invisible to
   other sessions.
2. One final transaction truncates the side's ``core`` tables and fills them
   from the temporary tables with SQL. Readers see the previous build until
   it commits; a failed build leaves it in place.

Molecules are registered in worker processes
(:mod:`linktothevast.molecules.registration`, D19: standardized, then RDKit's
registration hash) and deduplicated by their **registration hash** within their
source: a source ID ``<source>:<id>`` belongs to that source, any other to the
build's default source (D17: on the activity side, PDBbind ligands are
``pdbbind:<comp_id>`` and never merged with ChEMBL compounds). Each build writes
reports to ``DATA_DIR/builds/<side>/``: which source molecules were merged because
they share a registration hash, and which could not be registered.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import logging
import multiprocessing
import os
import re
import tomllib
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from importlib.metadata import version as package_version
from importlib.resources import files
from pathlib import Path
from typing import Any

from sqlalchemy import Connection, text

from linktothevast import __version__
from linktothevast.db.engine import CORE_SCHEMA
from linktothevast.ingestion.base import atomic_write_text, utc_now
from linktothevast.molecules import registration as reg
from linktothevast.molecules.counterions import counterion_keys, unwanted_keys
from linktothevast.molecules.registration import build_record, quiet_rdkit
from linktothevast.molecules.representations import DEFAULT_MAX_TAUTOMERS, set_max_tautomers

logger = logging.getLogger(__name__)

#: Records per worker task: large enough to keep inter-process overhead low, small
#: enough that runs of slow molecules (peptides) don't leave one worker last.
CHUNKSIZE = 100
#: Rows per COPY write when streaming Python rows into PostgreSQL.
COPY_BATCH = 10_000


class CoreTablesMissingError(RuntimeError):
    """The ``core`` tables do not exist yet (migrations not applied)."""


@dataclass
class BuildResult:
    side: str
    counts: dict[str, int] = field(default_factory=dict)
    #: Registration hashes shared by more than one source molecule.
    duplicate_molecules: int = 0
    #: Source molecules merged into another one's row because of a shared hash.
    merged_molecules: int = 0
    #: Merged molecules whose source molecules have different InChIKeys (tautomers that
    #: standard InChI keeps apart, ``docs/cases.md`` case 16).
    merged_different_inchikeys: int = 0
    standardization_failures: int = 0
    #: Molecules with parts that have no InChI.
    representation_failures: int = 0
    #: Source molecules left out because none of their parts is linkable (D12).
    excluded_molecules: int = 0
    #: Parts of the stored molecules flagged as counter-ion/solvent or unwanted ligand.
    counterion_parts: int = 0
    unwanted_parts: int = 0
    #: The first cases, for the terminal: (registration hash, source labels).
    duplicate_examples: list[tuple[str, str]] = field(default_factory=list)
    reports: dict[str, Path] = field(default_factory=dict)


def sample_condition(inchikey_sql: str, sample: int) -> str:
    """SQL condition: the InChIKey's connectivity block falls into bucket 0 of ``sample``.

    The sample for fast iteration (decision D14): both sides keep the molecules
    whose *parent* InChIKey hashes into the same bucket, so a molecule, its
    salts, stereoisomers, and tautomers are all in the sample or all out of
    it, and every link between them survives. Same as :func:`in_sample`.
    """
    return (
        f"(('x' || substr(md5(left({inchikey_sql}, 14)), 1, 8))::bit(32)::int & 2147483647)"
        f" % {int(sample)} = 0"
    )


def entry_sample_condition(pdb_id_sql: str, sample: int) -> str:
    """SQL condition: the PDB ID falls into bucket 0 of ``sample`` (D23).

    For the structure side's entries without a sampled ligand: a sample keeps, besides the
    entries of its ligands, the PDB entries whose (lower-case) ID hashes into the bucket, so
    entries without a usable ligand are sampled too, the same ones on every run.
    """
    return (
        f"(('x' || substr(md5(lower({pdb_id_sql})), 1, 8))::bit(32)::int & 2147483647)"
        f" % {int(sample)} = 0"
    )


def in_sample(inchikey: str, sample: int) -> bool:
    """Python twin of :func:`sample_condition`."""
    return (int(hashlib.md5(inchikey[:14].encode()).hexdigest()[:8], 16) & 0x7FFFFFFF) % sample == 0


def sample_label(sample: int | None) -> str:
    return f"1/{sample}" if sample else "full"


def default_data_release() -> str:
    """The data release label of a build (D20) unless one is given: ``YYYY.MM`` (UTC)."""
    return datetime.now(UTC).strftime("%Y.%m")


_PDB_ID = re.compile(r"^[0-9A-Za-z_]{4,12}$")
_CHEMBL_ID = re.compile(r"^CHEMBL[0-9]+$")
_INCHIKEY_BLOCK = re.compile(r"^[A-Z]{14}$")


@dataclass(frozen=True)
class SampleExtras:
    """What every sample build includes on top of the bucket rule (D14).

    Read from ``resources/sample_extras.toml``: all ligands of ``pdb_ids``, all
    activities on ``chembl_targets`` (with their variant assays), and on both sides
    every molecule whose InChIKey connectivity block is in ``inchikey_blocks`` (the
    bucket rule's key, so stereoisomers and salts come along). The IDs end up in SQL
    as literals, so they are checked against strict patterns.
    """

    pdb_ids: tuple[str, ...] = ()
    chembl_targets: tuple[str, ...] = ()
    inchikey_blocks: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        for value, pattern in (
            *((v, _PDB_ID) for v in self.pdb_ids),
            *((v, _CHEMBL_ID) for v in self.chembl_targets),
            *((v, _INCHIKEY_BLOCK) for v in self.inchikey_blocks),
        ):
            if not pattern.match(value):
                raise ValueError(f"Not a valid ID for the sample extras: {value!r}")

    @classmethod
    def load(cls, path: Path | None = None) -> SampleExtras:
        """The extras from ``path``, by default the packaged ``sample_extras.toml``."""
        if path is None:
            data = tomllib.loads(
                files("linktothevast.resources").joinpath(SAMPLE_EXTRAS).read_text("utf-8")
            )
        else:
            data = tomllib.loads(path.read_text("utf-8"))
        return cls(
            tuple(sorted({v.upper() for v in data.get("pdb_ids", [])})),
            tuple(sorted({v.upper() for v in data.get("chembl_targets", [])})),
            tuple(sorted({v.upper() for v in data.get("inchikey_blocks", [])})),
        )

    @staticmethod
    def sql_list(values: Iterable[str]) -> str:
        """A SQL ``IN`` list of the (validated) values; ``NULL`` if empty, matching nothing."""
        return ", ".join(f"'{v}'" for v in values) or "NULL"

    def condition(self, inchikey_sql: str, sample: int) -> str:
        """:func:`sample_condition` widened by ``inchikey_blocks`` (same on both sides)."""
        bucket = sample_condition(inchikey_sql, sample)
        if not self.inchikey_blocks:
            return bucket
        return f"({bucket} OR left({inchikey_sql}, 14) IN ({self.sql_list(self.inchikey_blocks)}))"

    def label(self) -> str:
        """For ``build_info``: equal on both sides iff the extras are equal."""
        label = {"pdb_ids": list(self.pdb_ids), "chembl_targets": list(self.chembl_targets)}
        if self.inchikey_blocks:  # older builds have no blocks and keep their label
            label["inchikey_blocks"] = list(self.inchikey_blocks)
        return json.dumps(label, sort_keys=True)


#: Resource file with the sample extras.
SAMPLE_EXTRAS = "sample_extras.toml"


def default_workers() -> int:
    return max(1, (os.cpu_count() or 2) - 2)


def require_core_tables(conn: Connection, tables: Iterable[str]) -> None:
    missing = [
        t
        for t in tables
        if conn.execute(text("SELECT to_regclass(:name)"), {"name": f"{CORE_SCHEMA}.{t}"}).scalar()
        is None
    ]
    if missing:
        raise CoreTablesMissingError(
            f"Tables {', '.join(missing)} are missing from schema {CORE_SCHEMA}; "
            "run `alembic upgrade head` first"
        )


def _init_worker(max_tautomers: int) -> None:
    quiet_rdkit()
    set_max_tautomers(max_tautomers)


def standardize_all(
    records: Iterable[tuple[str, str, str | None]],
    *,
    workers: int,
    max_tautomers: int = DEFAULT_MAX_TAUTOMERS,
) -> Iterator[tuple[str, Any, str | None]]:
    """Register ``(source_id, kind, text)`` records, in worker processes if ``workers > 1``.

    Yields ``(source_id, Registration | None, error)`` (see ``registration.build_record``).
    ``max_tautomers`` limits the canonical-tautomer search (D13).

    Workers are spawned rather than forked, so they never inherit the parent's
    database connections (nor its settings: each worker sets the limit itself).
    """
    if workers <= 1:
        _init_worker(max_tautomers)
        yield from map(build_record, records)
        return
    context = multiprocessing.get_context("spawn")
    with context.Pool(workers, initializer=_init_worker, initargs=(max_tautomers,)) as pool:
        yield from pool.imap(build_record, records, chunksize=CHUNKSIZE)


def copy_rows(conn: Connection, table: str, columns: Sequence[str], rows: Iterable[Any]) -> int:
    """``COPY`` Python rows (sequences in ``columns`` order) into ``table``."""
    statement = f"COPY {table} ({', '.join(columns)}) FROM STDIN"
    count = 0
    with conn.connection.driver_connection.cursor() as cursor, cursor.copy(statement) as copy:
        for row in rows:
            copy.write_row(row)
            count += 1
    return count


def transfer(source: Connection, query: str, target: Connection, table: str) -> int:
    """Stream the result of ``query`` on ``source`` into ``table`` on ``target`` with COPY.

    Data blocks pass through unparsed, so the query's columns must match the
    table's columns in order and type.
    """
    with (
        source.connection.driver_connection.cursor() as read_cursor,
        target.connection.driver_connection.cursor() as write_cursor,
        read_cursor.copy(f"COPY ({query}) TO STDOUT") as read,
        write_cursor.copy(f"COPY {table} FROM STDIN") as write,
    ):
        for block in read:
            write.write(block)
    count = target.execute(text(f"SELECT COUNT(*) FROM {table}")).scalar_one()
    logger.info("Copied %d rows into %s", count, table)
    return count


#: One row per part of each registered source molecule (part columns NULL if it
#: has none): a single COPY stream, since one connection cannot run two COPYs.
RESULTS_DDL = """
CREATE TEMP TABLE tmp_results (
    source_id text, label text, inchi text, inchikey text, smiles text,
    n_fragments integer, error text, representation_error text, registration_hash text,
    registered_drawn_form boolean,
    part_index integer, part_inchi text, part_inchikey text, part_smiles text,
    part_scaffold text, part_is_organic boolean, part_n_copies integer,
    part_n_heavy_atoms integer, part_error text, part_smiles_without_stereo text,
    part_stereoisomers text, part_stereo_capped boolean, part_registration_hash text,
    part_tautomer_hash text, part_registered_drawn_form boolean,
    -- Set by FLAG_PARTS (decision D12), not by the COPY.
    part_on_list boolean NOT NULL DEFAULT false,
    part_is_counterion boolean NOT NULL DEFAULT false,
    part_is_unwanted boolean NOT NULL DEFAULT false,
    part_is_linkable boolean NOT NULL DEFAULT false,
    part_excluded_as text
)
"""
RESULT_COLUMNS = (
    "source_id", "label", "inchi", "inchikey", "smiles", "n_fragments", "error",
    "representation_error", "registration_hash", "registered_drawn_form", "part_index",
    "part_inchi", "part_inchikey",
    "part_smiles", "part_scaffold", "part_is_organic", "part_n_copies", "part_n_heavy_atoms",
    "part_error", "part_smiles_without_stereo", "part_stereoisomers", "part_stereo_capped",
    "part_registration_hash", "part_tautomer_hash", "part_registered_drawn_form",
)  # fmt: skip

#: Reference keys of excluded parts: counter-ions/solvents (InChIKey connectivity
#: block) and unwanted ligands (full InChIKey); see molecules/counterions.py.
EXCLUSIONS_DDL = """
CREATE TEMP TABLE tmp_exclusions (kind text, key text, name text, PRIMARY KEY (kind, key))
"""
COUNTERION, UNWANTED = "counterion", "unwanted"

#: Decision D12. A part on the counter-ion/solvent list is a counter-ion only
#: if the molecule has another organic part that is neither listed nor
#: unwanted (as ChEMBL's get_parent: a molecule never loses all its parts to
#: the list). Unwanted ligands are excluded wherever they occur. Linkable
#: parts are the remaining organic parts with an InChI, or, in molecules
#: without any organic part (metal complexes), the remaining parts.
FLAG_PARTS = [
    """
    UPDATE tmp_results r SET part_is_unwanted = true, part_excluded_as = e.name
    FROM tmp_exclusions e
    WHERE e.kind = 'unwanted' AND e.key = r.part_inchikey
    """,
    """
    UPDATE tmp_results r SET part_on_list = true
    FROM tmp_exclusions e
    WHERE e.kind = 'counterion' AND e.key = left(r.part_inchikey, 14)
    """,
    """
    CREATE TEMP TABLE tmp_source_flags AS
    SELECT source_id,
           COALESCE(bool_or(part_is_organic), false) AS has_organic,
           COALESCE(bool_or(part_is_organic AND part_inchikey IS NOT NULL
                            AND NOT part_is_unwanted AND NOT part_on_list), false) AS has_drug
    FROM tmp_results GROUP BY source_id
    """,
    """
    UPDATE tmp_results r
    SET part_is_counterion = r.part_on_list AND f.has_drug,
        part_excluded_as = CASE
            WHEN r.part_on_list AND f.has_drug AND NOT r.part_is_unwanted
            THEN (SELECT e.name FROM tmp_exclusions e
                  WHERE e.kind = 'counterion' AND e.key = left(r.part_inchikey, 14))
            ELSE r.part_excluded_as END,
        part_is_linkable = r.part_inchikey IS NOT NULL
            AND NOT r.part_is_unwanted
            AND NOT (r.part_on_list AND f.has_drug)
            AND (COALESCE(r.part_is_organic, false) OR NOT f.has_organic)
    FROM tmp_source_flags f
    WHERE f.source_id = r.source_id AND r.part_index IS NOT NULL
    """,
]

#: Separates the source from the ID in a source ID of another source (D17).
SOURCE_SEPARATOR = ":"

#: One row per source molecule, for the dedup, sources, and reports; ``source`` is the
#: prefix of a ``<source>:<id>`` source ID, else ``{default_source}``.
STANDARDIZED = """
CREATE TEMP TABLE tmp_standardized AS
SELECT DISTINCT ON (r.source_id) r.source_id, r.label, r.inchi, r.inchikey, r.smiles,
       r.n_fragments, r.error, r.representation_error, r.registration_hash,
       r.registered_drawn_form, c.n_linkable_parts,
       CASE WHEN strpos(r.source_id, ':') > 0 THEN split_part(r.source_id, ':', 1)
            ELSE {default_source} END AS source
FROM tmp_results r
JOIN (SELECT source_id, COUNT(*) FILTER (WHERE part_is_linkable) AS n_linkable_parts
      FROM tmp_results GROUP BY source_id) c ON c.source_id = r.source_id
ORDER BY r.source_id, r.part_index
"""

#: The source molecule whose representations a deduplicated molecule gets (the
#: first by source ID of its source; they share the registration hash, so only the
#: InChI can differ, for tautomers it keeps apart). Sources are not merged (D17).
REPRESENTATIVES = """
CREATE TEMP TABLE tmp_representatives AS
SELECT DISTINCT ON (source, registration_hash) source, registration_hash, source_id
FROM tmp_standardized WHERE registration_hash IS NOT NULL
ORDER BY source, registration_hash, source_id
"""


#: Part columns per tmp_results row.
PART_FIELDS = 15
STEREOISOMER_SEPARATOR = "\n"


def _result_rows(
    source_id: str, label: str | None, result: reg.Registration | None, error: str | None
) -> list:
    if result is None:
        return [
            (source_id, label, None, None, None, None, error, None, None, None)
            + (None,) * PART_FIELDS
        ]
    molecule = (
        source_id, label, result.inchi, result.inchikey, result.molecule.smiles,
        result.n_fragments, None, None, result.molecule.fullhash, result.drawn_form,
    )  # fmt: skip
    if not result.parts:
        return [molecule + (None,) * PART_FIELDS]
    return [
        molecule
        + (
            index,
            p.inchi,
            p.inchikey,
            p.structure.smiles,
            p.scaffold.canonical_smiles if p.scaffold else None,
            p.structure.is_organic,
            p.n_copies,
            p.structure.n_heavy_atoms,
            None if p.inchikey else "no InChI could be generated",
            # The stereo link types compare canonical tautomers, also for a part
            # registered as drawn (D19: its canonical tautomer lost stereo).
            p.skeleton.no_stereo_smiles,
            # One text field: a second COPY stream is not possible on this connection,
            # and SMILES never contain newlines.
            STEREOISOMER_SEPARATOR.join(p.stereoisomers) if p.stereoisomers else None,
            p.stereo_capped,
            p.structure.fullhash,
            p.skeleton.tautomer_hash,
            p.drawn_form,
        )  # fmt: skip
        for index, p in enumerate(result.parts, start=1)
    ]


UNWANTED_STRUCTURES = """
SELECT u.het_code, c.smiles
FROM pdb_staging.unwanted_ligands u
JOIN pdb_staging.ccd_components c ON c.comp_id = u.het_code
WHERE u.status = 'exclude'
ORDER BY u.het_code
"""


def exclusion_rows(conn: Connection) -> list[tuple[str, str, str]]:
    """``(kind, key, name)`` for :data:`FLAG_PARTS` (decision D12).

    The unwanted ligands' structures come from the CCD in ``pdb_staging``; if
    it has not been loaded, only counter-ions and solvents are excluded.
    """
    quiet_rdkit()  # the keys are computed in this process, not in the workers
    rows = [(COUNTERION, key, name) for key, name in counterion_keys().items()]
    if conn.execute(text("SELECT to_regclass('pdb_staging.ccd_components')")).scalar() is None:
        logger.warning("pdb_staging is not loaded; unwanted ligands are not excluded from parts")
        return rows
    structures = conn.execute(text(UNWANTED_STRUCTURES)).all()
    rows += [(UNWANTED, key, code) for key, code in unwanted_keys(structures).items()]
    return rows


def standardize_into_temp(
    conn: Connection,
    records: Iterable[tuple[str, str | None, str, str | None]],
    *,
    workers: int,
    max_tautomers: int = DEFAULT_MAX_TAUTOMERS,
    default_source: str = "",
) -> int:
    """Register ``(source_id, label, kind, text)`` records into temporary tables.

    ``kind`` is one of :data:`registration.KINDS`. Fills ``tmp_results`` (per part,
    with the exclusion flags of D12), ``tmp_standardized`` (per source molecule, with
    ``n_linkable_parts`` and its ``source``: ``default_source`` unless the source ID
    is ``<source>:<id>``), and ``tmp_representatives`` (per source and registration
    hash). ``label`` is what reports
    show for the source molecule (CCD code, ChEMBL ID).
    """
    set_max_tautomers(max_tautomers)  # also for the unwanted ligands' parts, in this process
    exclusions = exclusion_rows(conn)
    labels: dict[str, str | None] = {}

    def inputs() -> Iterator[tuple[str, str, str | None]]:
        for source_id, label, kind, value in records:
            labels[source_id] = label
            yield source_id, kind, value

    def rows() -> Iterator[tuple]:
        done = 0
        for source_id, result, error in standardize_all(
            inputs(), workers=workers, max_tautomers=max_tautomers
        ):
            done += 1
            if done % 100_000 == 0:
                logger.info("Registered %d molecules", done)
            yield from _result_rows(source_id, labels.pop(source_id, None), result, error)

    conn.execute(text(RESULTS_DDL))
    conn.execute(text(EXCLUSIONS_DDL))
    copy_rows(conn, "tmp_exclusions", ("kind", "key", "name"), exclusions)
    copy_rows(conn, "tmp_results", RESULT_COLUMNS, rows())
    conn.execute(text("CREATE INDEX ON tmp_results (part_inchikey)"))
    conn.execute(text("ANALYZE tmp_results"))
    for statement in FLAG_PARTS:
        conn.execute(text(statement))
    conn.execute(text(STANDARDIZED.format(default_source=_literal(default_source))))
    conn.execute(text("ALTER TABLE tmp_standardized ADD PRIMARY KEY (source_id)"))
    conn.execute(text(REPRESENTATIVES))
    conn.execute(text("CREATE INDEX ON tmp_results (source_id)"))
    for table in ("tmp_results", "tmp_standardized", "tmp_representatives"):
        conn.execute(text(f"ANALYZE {table}"))
    count = conn.execute(text("SELECT COUNT(*) FROM tmp_standardized")).scalar_one()
    conn.commit()
    logger.info("Registered %d source molecules", count)
    return count


def _literal(value: str) -> str:
    """A SQL string literal (for code constants such as a source name)."""
    return "'" + value.replace("'", "''") + "'"


def molecule_join(molecule: str, source: str, *, by_source: bool) -> str:
    """Join condition of a molecule table alias to a temp-table alias with
    ``registration_hash`` (and ``source`` on a side that keeps sources apart, D17)."""
    condition = f"{molecule}.registration_hash = {source}.registration_hash"
    return f"{condition} AND {molecule}.source = {source}.source" if by_source else condition


def insert_molecules(conn: Connection, side: str, *, by_source: bool = False) -> None:
    """Fill ``<side>_molecules`` and ``<side>_molecule_parts`` (one molecule per
    registration hash, or per source and hash with ``by_source``, which also fills the
    ``source`` column).

    Molecules are numbered in InChIKey order (then hash); their representations and parts
    come from the representative source molecule. Molecules without a
    linkable part (only unwanted ligands, decision D12) are left out, so their
    sources and entries are too.
    """
    source_column, source_value = (", source", ", s.source") if by_source else ("", "")
    join = molecule_join("m", "rep", by_source=by_source)
    conn.execute(
        text(
            f"""
            INSERT INTO {CORE_SCHEMA}.{side}_molecules
                ({side}_molecule_id, inchi, inchikey, smiles, registration_hash,
                 registered_drawn_form, is_mixture, n_fragments, n_parts, n_organic_parts,
                 n_linkable_parts{source_column})
            SELECT row_number() OVER (ORDER BY s.inchikey, s.registration_hash, s.source),
                   s.inchi, s.inchikey, s.smiles, s.registration_hash, s.registered_drawn_form,
                   s.n_fragments > 1, s.n_fragments,
                   (SELECT COUNT(*) FROM tmp_results r
                    WHERE r.source_id = s.source_id AND r.part_index IS NOT NULL),
                   (SELECT COUNT(*) FROM tmp_results r
                    WHERE r.source_id = s.source_id AND r.part_is_organic),
                   s.n_linkable_parts{source_value}
            FROM tmp_representatives rep
            JOIN tmp_standardized s ON s.source_id = rep.source_id
            WHERE s.n_linkable_parts > 0
            """
        )
    )
    conn.execute(
        text(
            f"""
            INSERT INTO {CORE_SCHEMA}.{side}_molecule_parts
                ({side}_molecule_part_id, {side}_molecule_id, part_index, inchi, inchikey,
                 smiles, scaffold_smiles,
                 is_organic, n_copies, n_heavy_atoms, error, is_counterion, is_unwanted,
                 is_linkable, excluded_as, smiles_without_stereo, n_stereoisomers, stereo_capped,
                 registration_hash, tautomer_hash, registered_drawn_form)
            SELECT row_number() OVER (ORDER BY m.{side}_molecule_id, r.part_index),
                   m.{side}_molecule_id, r.part_index,
                   r.part_inchi, r.part_inchikey, r.part_smiles, r.part_scaffold,
                   r.part_is_organic, r.part_n_copies, r.part_n_heavy_atoms, r.part_error,
                   r.part_is_counterion, r.part_is_unwanted, r.part_is_linkable,
                   r.part_excluded_as, r.part_smiles_without_stereo,
                   cardinality(string_to_array(NULLIF(r.part_stereoisomers, ''), E'\\n')),
                   COALESCE(r.part_stereo_capped, false),
                   r.part_registration_hash, r.part_tautomer_hash, r.part_registered_drawn_form
            FROM tmp_representatives rep
            JOIN {CORE_SCHEMA}.{side}_molecules m ON {join}
            JOIN tmp_results r ON r.source_id = rep.source_id AND r.part_index IS NOT NULL
            """
        )
    )
    conn.execute(
        text(
            f"""
            INSERT INTO {CORE_SCHEMA}.{side}_molecule_part_stereoisomers
                ({side}_molecule_part_id, stereoisomer_index, stereo_smiles)
            SELECT p.{side}_molecule_part_id, u.stereoisomer_index, u.stereo_smiles
            FROM tmp_representatives rep
            JOIN {CORE_SCHEMA}.{side}_molecules m ON {join}
            JOIN tmp_results r ON r.source_id = rep.source_id AND r.part_index IS NOT NULL
            JOIN {CORE_SCHEMA}.{side}_molecule_parts p
              ON p.{side}_molecule_id = m.{side}_molecule_id AND p.part_index = r.part_index
            CROSS JOIN LATERAL unnest(string_to_array(r.part_stereoisomers, E'\\n'))
                 WITH ORDINALITY AS u(stereo_smiles, stereoisomer_index)
            WHERE r.part_stereoisomers <> ''
            """
        )
    )


DUPLICATES_QUERY = """
SELECT t.registration_hash, m.{key}, COUNT(*) AS n_sources,
       COUNT(DISTINCT t.inchikey) > 1 AS different_inchikey,
       string_agg(COALESCE(t.label, t.source_id), ' ' ORDER BY COALESCE(t.label, t.source_id)),
       string_agg(DISTINCT t.inchikey, ' ') AS inchikeys
FROM tmp_standardized t
JOIN {molecules} m ON {join}
GROUP BY t.registration_hash, m.{key}
HAVING COUNT(*) > 1
ORDER BY COUNT(*) DESC, t.registration_hash
"""

FAILURES_QUERY = """
SELECT source_id, label, error FROM tmp_standardized
WHERE inchikey IS NULL ORDER BY label, source_id
"""

#: Source molecules left out because no part is linkable (D12), with the reasons.
EXCLUDED_QUERY = """
SELECT s.source_id, s.label, s.inchikey,
       string_agg(COALESCE(r.part_excluded_as,
                           CASE WHEN r.part_inchikey IS NULL THEN 'no InChI'
                                WHEN NOT r.part_is_organic THEN 'inorganic' END),
                  ' ' ORDER BY r.part_index) AS parts
FROM tmp_standardized s
JOIN tmp_results r ON r.source_id = s.source_id
WHERE s.inchikey IS NOT NULL AND s.n_linkable_parts = 0
GROUP BY s.source_id, s.label, s.inchikey
ORDER BY s.label, s.source_id
"""

#: Registered molecules with parts that have no InChI.
REPRESENTATION_FAILURES_QUERY = """
SELECT r.source_id, r.label, r.inchikey, r.part_index,
       COALESCE(r.representation_error, r.part_error) AS error
FROM tmp_results r
JOIN tmp_representatives rep ON rep.source_id = r.source_id
WHERE r.representation_error IS NOT NULL OR r.part_error IS NOT NULL
ORDER BY r.label, r.source_id, r.part_index
"""


def csv_text(header: Sequence[str], rows: Iterable[Sequence[Any]]) -> str:
    """CSV text with a header row, for the build reports."""
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return buffer.getvalue()


def molecule_reports(
    conn: Connection,
    side: str,
    report_dir: Path,
    result: BuildResult,
    *,
    examples: int = 10,
    by_source: bool = False,
) -> None:
    """Count and report merged and failed source molecules (from ``tmp_standardized``)."""
    duplicates = conn.execute(
        text(
            DUPLICATES_QUERY.format(
                molecules=f"{CORE_SCHEMA}.{side}_molecules",
                key=f"{side}_molecule_id",
                join=molecule_join("m", "t", by_source=by_source),
            )
        )
    ).all()
    failures = conn.execute(text(FAILURES_QUERY)).all()
    representation_failures = conn.execute(text(REPRESENTATION_FAILURES_QUERY)).all()
    result.representation_failures = len(representation_failures)
    excluded = conn.execute(text(EXCLUDED_QUERY)).all()
    result.excluded_molecules = len(excluded)
    parts = f"{CORE_SCHEMA}.{side}_molecule_parts"
    result.counterion_parts, result.unwanted_parts = conn.execute(
        text(
            f"SELECT COUNT(*) FILTER (WHERE is_counterion), COUNT(*) FILTER (WHERE is_unwanted) "
            f"FROM {parts}"
        )
    ).one()
    result.duplicate_molecules = len(duplicates)
    result.merged_molecules = sum(row.n_sources - 1 for row in duplicates)
    result.merged_different_inchikeys = sum(1 for row in duplicates if row.different_inchikey)
    result.standardization_failures = len(failures)
    result.duplicate_examples = [(row[0], row[4]) for row in duplicates[:examples]]

    report_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "molecule_duplicates": report_dir / "molecule_duplicates.csv",
        "standardization_failures": report_dir / "standardization_failures.csv",
        "representation_failures": report_dir / "representation_failures.csv",
        "excluded_molecules": report_dir / "excluded_molecules.csv",
    }
    atomic_write_text(
        paths["molecule_duplicates"],
        csv_text(
            (
                "registration_hash",
                f"{side}_molecule_id",
                "n_sources",
                "different_inchikey",
                "sources",
                "inchikeys",
            ),
            (tuple(row) for row in duplicates),
        ),
    )
    atomic_write_text(
        paths["standardization_failures"],
        csv_text(("source_id", "label", "error"), (tuple(row) for row in failures)),
    )
    atomic_write_text(
        paths["representation_failures"],
        csv_text(
            ("source_id", "label", "inchikey", "part_index", "error"),
            (tuple(row) for row in representation_failures),
        ),
    )
    atomic_write_text(
        paths["excluded_molecules"],
        csv_text(("source_id", "label", "inchikey", "parts"), (tuple(row) for row in excluded)),
    )
    result.reports.update(paths)
    if result.merged_different_inchikeys:
        logger.info(
            "%d merged molecules have different InChIKeys (tautomers); see %s",
            result.merged_different_inchikeys,
            paths["molecule_duplicates"],
        )


def record_build_info(conn: Connection, side: str, info: dict[str, Any]) -> None:
    """Replace the side's rows in ``core.build_info`` (inside the build transaction)."""
    info = {
        "built_at": utc_now(),
        "code_version": __version__,
        "rdkit_version": package_version("rdkit"),
        # Only its salt and solvent lists are used (D12), not its standardizer.
        "chembl_structure_pipeline_version": package_version("chembl_structure_pipeline"),
        "standardization": reg.STANDARDIZATION,
        "tautomer_hash_v2": str(reg.TAUTOMER_HASH_V2),
        **info,
    }
    conn.execute(text(f"DELETE FROM {CORE_SCHEMA}.build_info WHERE side = :side"), {"side": side})
    conn.execute(
        text(f"INSERT INTO {CORE_SCHEMA}.build_info (side, key, value) VALUES (:side, :k, :v)"),
        [{"side": side, "k": k, "v": None if v is None else str(v)} for k, v in info.items()],
    )


def table_counts(conn: Connection, tables: Iterable[str]) -> dict[str, int]:
    return {
        t: conn.execute(text(f"SELECT COUNT(*) FROM {CORE_SCHEMA}.{t}")).scalar_one()
        for t in tables
    }


def analyze(conn: Connection, tables: Iterable[str]) -> None:
    """Fresh planner statistics after a rebuild (outside the build transaction)."""
    for table in tables:
        conn.execute(text(f"ANALYZE {CORE_SCHEMA}.{table}"))
    conn.commit()
