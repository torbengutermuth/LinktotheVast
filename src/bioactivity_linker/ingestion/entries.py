"""Shared steps for building the ``core`` tables of one side (structure or activity).

A build runs on a single connection to the ``linker`` database:

1. Source rows are collected into session-local temporary tables (``tmp_*``),
   committed as they go. Temporary tables need no cleanup and are invisible to
   other sessions.
2. One final transaction truncates the side's ``core`` tables and fills them
   from the temporary tables with SQL. Readers see the previous build until
   it commits; a failed build leaves it in place.

Molecules are standardized in worker processes
(:mod:`bioactivity_linker.molecules.standardize`) and deduplicated by
InChIKey. Each build writes two reports to ``DATA_DIR/builds/<side>/``:
which source molecules were merged because they share an InChIKey, and which
could not be standardized.
"""

from __future__ import annotations

import csv
import io
import logging
import multiprocessing
import os
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from importlib.metadata import version as package_version
from pathlib import Path
from typing import Any

from sqlalchemy import Connection, text

from bioactivity_linker import __version__
from bioactivity_linker.db.engine import CORE_SCHEMA
from bioactivity_linker.ingestion.base import atomic_write_text, utc_now
from bioactivity_linker.molecules.standardize import quiet_rdkit, standardize_record

logger = logging.getLogger(__name__)

#: Records per worker task; large enough to keep inter-process overhead low.
CHUNKSIZE = 500
#: Rows per COPY write when streaming Python rows into PostgreSQL.
COPY_BATCH = 10_000


class CoreTablesMissingError(RuntimeError):
    """The ``core`` tables do not exist yet (migrations not applied)."""


@dataclass
class BuildResult:
    side: str
    counts: dict[str, int] = field(default_factory=dict)
    #: InChIKeys shared by more than one source molecule.
    duplicate_inchikeys: int = 0
    #: Source molecules merged into another one's row because of a shared InChIKey.
    merged_molecules: int = 0
    #: InChIKeys whose source molecules have different InChIs (true key collisions).
    inchikey_collisions: int = 0
    standardization_failures: int = 0
    #: The first cases, for the terminal: (inchikey, source labels).
    duplicate_examples: list[tuple[str, str]] = field(default_factory=list)
    reports: dict[str, Path] = field(default_factory=dict)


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


def standardize_all(
    records: Iterable[tuple[str, str, str | None]], *, workers: int
) -> Iterator[tuple[str, str | None, str | None, str | None]]:
    """Standardize ``(source_id, kind, text)`` records, in worker processes if ``workers > 1``.

    Workers are spawned rather than forked, so they never inherit the parent's
    database connections.
    """
    if workers <= 1:
        quiet_rdkit()
        yield from map(standardize_record, records)
        return
    context = multiprocessing.get_context("spawn")
    with context.Pool(workers, initializer=quiet_rdkit) as pool:
        yield from pool.imap(standardize_record, records, chunksize=CHUNKSIZE)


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


STANDARDIZED_DDL = """
CREATE TEMP TABLE tmp_standardized (
    source_id text PRIMARY KEY,
    label text,
    inchi text,
    inchikey text,
    error text
)
"""


def standardize_into_temp(
    conn: Connection,
    records: Iterable[tuple[str, str | None, str, str | None]],
    *,
    workers: int,
) -> int:
    """Standardize ``(source_id, label, kind, text)`` records into ``tmp_standardized``.

    ``label`` is what reports show for the source molecule (CCD code, ChEMBL ID).
    """
    labels: dict[str, str | None] = {}

    def inputs() -> Iterator[tuple[str, str, str | None]]:
        for source_id, label, kind, value in records:
            labels[source_id] = label
            yield source_id, kind, value

    def rows() -> Iterator[tuple[str, str | None, str | None, str | None, str | None]]:
        done = 0
        for source_id, inchi, inchikey, error in standardize_all(inputs(), workers=workers):
            done += 1
            if done % 100_000 == 0:
                logger.info("Standardized %d molecules", done)
            yield source_id, labels.pop(source_id, None), inchi, inchikey, error

    conn.execute(text(STANDARDIZED_DDL))
    count = copy_rows(
        conn, "tmp_standardized", ("source_id", "label", "inchi", "inchikey", "error"), rows()
    )
    conn.execute(text("ANALYZE tmp_standardized"))
    conn.commit()
    logger.info("Standardized %d source molecules", count)
    return count


def insert_molecules(conn: Connection, side: str) -> None:
    """Fill ``<side>_molecules``: one row per InChIKey, numbered in InChIKey order."""
    conn.execute(
        text(
            f"""
            INSERT INTO {CORE_SCHEMA}.{side}_molecules (id, inchi, inchikey)
            SELECT row_number() OVER (ORDER BY inchikey), min(inchi), inchikey
            FROM tmp_standardized
            WHERE inchikey IS NOT NULL
            GROUP BY inchikey
            """
        )
    )


DUPLICATES_QUERY = """
SELECT t.inchikey, m.id, COUNT(*) AS n_sources,
       COUNT(DISTINCT t.inchi) > 1 AS different_inchi,
       string_agg(COALESCE(t.label, t.source_id), ' ' ORDER BY COALESCE(t.label, t.source_id))
FROM tmp_standardized t
JOIN {molecules} m ON m.inchikey = t.inchikey
GROUP BY t.inchikey, m.id
HAVING COUNT(*) > 1
ORDER BY COUNT(*) DESC, t.inchikey
"""

FAILURES_QUERY = """
SELECT source_id, label, error FROM tmp_standardized
WHERE inchikey IS NULL ORDER BY label, source_id
"""


def _csv(header: Sequence[str], rows: Iterable[Sequence[Any]]) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return buffer.getvalue()


def molecule_reports(
    conn: Connection, side: str, report_dir: Path, result: BuildResult, *, examples: int = 10
) -> None:
    """Count and report merged and failed source molecules (from ``tmp_standardized``)."""
    duplicates = conn.execute(
        text(DUPLICATES_QUERY.format(molecules=f"{CORE_SCHEMA}.{side}_molecules"))
    ).all()
    failures = conn.execute(text(FAILURES_QUERY)).all()
    result.duplicate_inchikeys = len(duplicates)
    result.merged_molecules = sum(row.n_sources - 1 for row in duplicates)
    result.inchikey_collisions = sum(1 for row in duplicates if row.different_inchi)
    result.standardization_failures = len(failures)
    result.duplicate_examples = [(row[0], row[4]) for row in duplicates[:examples]]

    report_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "molecule_duplicates": report_dir / "molecule_duplicates.csv",
        "standardization_failures": report_dir / "standardization_failures.csv",
    }
    atomic_write_text(
        paths["molecule_duplicates"],
        _csv(
            ("inchikey", "molecule_id", "n_sources", "different_inchi", "sources"),
            (tuple(row) for row in duplicates),
        ),
    )
    atomic_write_text(
        paths["standardization_failures"],
        _csv(("source_id", "label", "error"), (tuple(row) for row in failures)),
    )
    result.reports.update(paths)
    if result.inchikey_collisions:
        logger.warning(
            "%d InChIKeys are shared by different InChIs (merged anyway); see %s",
            result.inchikey_collisions,
            paths["molecule_duplicates"],
        )


def record_build_info(conn: Connection, side: str, info: dict[str, Any]) -> None:
    """Replace the side's rows in ``core.build_info`` (inside the build transaction)."""
    info = {
        "built_at": utc_now(),
        "code_version": __version__,
        "rdkit_version": package_version("rdkit"),
        "chembl_structure_pipeline_version": package_version("chembl_structure_pipeline"),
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
