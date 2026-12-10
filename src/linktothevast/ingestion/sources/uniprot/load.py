"""Load a UniProt download into schema ``uniprot_staging`` (D21), and read the accessions.

:func:`accessions_from_database` gives ``download uniprot`` the accessions to fetch: every
accession of ``ids.public_target_accessions`` (both sides, all sources). :func:`load_uniprot`
copies the release's batch files into ``uniprot_staging_loading``, which replaces
``uniprot_staging`` by a schema rename in one transaction, like the other loaders.

Tables:

- ``sequences``: one row per requested accession (key ``requested_accession``, the
  accession as the sources annotate it), with how it was resolved, the entry it resolved
  to (``accession``, ``entry_name``, ``reviewed``, names, ``organism_id``,
  ``sequence_version``), ``uniparc_id`` for deleted entries, and the sequence with its
  length and MD5 (the MD5 of the upper-case sequence, as ``core.*_sequences.sequence_md5``).
- ``load_info``: release, counts by resolution.
"""

from __future__ import annotations

import hashlib
import logging
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from sqlalchemy import Boolean, Column, Connection, Integer, MetaData, Table, Text, text
from sqlalchemy.schema import CreateTable

from linktothevast import __version__
from linktothevast.db.engine import (
    IDS_SCHEMA,
    UNIPROT_STAGING_SCHEMA,
    make_engine,
    quote_ident,
    redact,
)
from linktothevast.ingestion.base import Manifest, utc_now
from linktothevast.ingestion.sources.uniprot.download import (
    SOURCE,
    UniprotFilesError,
    batch_files,
    read_batch,
)

logger = logging.getLogger(__name__)

metadata = MetaData()

sequences = Table(
    "sequences",
    metadata,
    Column("requested_accession", Text, primary_key=True),
    Column("resolved", Text, nullable=False),
    Column("accession", Text),
    Column("entry_name", Text),
    Column("reviewed", Boolean),
    Column("protein_name", Text),
    Column("gene", Text),
    Column("organism_id", Integer),
    Column("sequence_version", Integer),
    Column("uniparc_id", Text),
    Column("note", Text),
    Column("sequence", Text),
    Column("length", Integer),
    Column("sequence_md5", Text),
)
load_info = Table(
    "load_info",
    metadata,
    Column("key", Text, primary_key=True),
    Column("value", Text),
)
INDEXES = {
    "ix_sequences_accession": ("sequences", "accession"),
    "ix_sequences_sequence_md5": ("sequences", "sequence_md5"),
}


@dataclass
class UniprotLoadResult:
    release: str
    location: str
    counts: dict[str, int] = field(default_factory=dict)
    by_resolved: dict[str, int] = field(default_factory=dict)


def accessions_from_database(database_url: str) -> list[str]:
    """Every accession annotated to a public target (``ids.public_target_accessions``)."""
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            exists = conn.execute(
                text("SELECT to_regclass(:t)"), {"t": f"{IDS_SCHEMA}.public_target_accessions"}
            ).scalar()
            if exists is None:
                raise UniprotFilesError(
                    f"{redact(database_url)} has no {IDS_SCHEMA}.public_target_accessions "
                    "(migration 0019 and a build are needed first)"
                )
            return list(
                conn.execute(
                    text(
                        f"SELECT DISTINCT accession FROM {IDS_SCHEMA}.public_target_accessions "
                        "ORDER BY 1"
                    )
                ).scalars()
            )
    finally:
        engine.dispose()


def sequence_row(row: dict[str, str | None]) -> dict[str, Any]:
    """A batch file row as a ``sequences`` row (types, length, MD5)."""
    sequence = (row.get("sequence") or "").strip().upper() or None

    def integer(name: str) -> int | None:
        value = row.get(name)
        return int(value) if value else None

    reviewed = row.get("reviewed")
    return {
        **{c.name: row.get(c.name) for c in sequences.columns},
        "reviewed": None if reviewed is None else reviewed == "true",
        "organism_id": integer("organism_id"),
        "sequence_version": integer("sequence_version"),
        "sequence": sequence,
        "length": len(sequence) if sequence else None,
        "sequence_md5": hashlib.md5(sequence.encode()).hexdigest() if sequence else None,
    }


def rows_of(files: Sequence[Path]) -> list[dict[str, Any]]:
    """One row per requested accession; a later batch wins (none should repeat one)."""
    rows: dict[str, dict[str, Any]] = {}
    for path in files:
        for row in read_batch(path):
            rows[row["requested_accession"]] = sequence_row(row)
    return [rows[k] for k in sorted(rows)]


def _copy(conn: Connection, table: Table, rows: Iterable[dict[str, Any]]) -> int:
    columns = [c.name for c in table.columns]
    statement = f"COPY {quote_ident(table.name)} ({', '.join(columns)}) FROM STDIN"
    count = 0
    with conn.connection.driver_connection.cursor() as cursor, cursor.copy(statement) as copy:
        for row in rows:
            copy.write_row([row.get(c) for c in columns])
            count += 1
    return count


def load_uniprot(
    release_dir: Path, database_url: str, *, schema: str = UNIPROT_STAGING_SCHEMA
) -> UniprotLoadResult:
    """Copy the release's batch files into ``schema`` (PostgreSQL)."""
    rows = rows_of(batch_files(release_dir))
    result = UniprotLoadResult(release_dir.name, f"{redact(database_url)} (schema {schema})")
    for row in rows:
        result.by_resolved[row["resolved"]] = result.by_resolved.get(row["resolved"], 0) + 1
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=release_dir.name)

    loading = f"{schema}_loading"
    engine = make_engine(database_url)
    try:
        with engine.begin() as conn:
            conn.execute(text(f"DROP SCHEMA IF EXISTS {quote_ident(loading)} CASCADE"))
            conn.execute(text(f"CREATE SCHEMA {quote_ident(loading)}"))
            conn.execute(text(f"SET LOCAL search_path TO {quote_ident(loading)}"))
            for table in metadata.sorted_tables:
                conn.execute(CreateTable(table))
            result.counts["sequences"] = _copy(conn, sequences, rows)
            for name, (table, column) in INDEXES.items():
                conn.execute(text(f"CREATE INDEX {name} ON {table} ({column})"))
            info = {
                "release": release_dir.name,
                "loaded_at": utc_now(),
                "code_version": __version__,
                "n_sequences": result.counts["sequences"],
                **{f"n_{k}": v for k, v in sorted(result.by_resolved.items())},
            }
            _copy(conn, load_info, ({"key": k, "value": str(v)} for k, v in info.items()))
            for table in metadata.sorted_tables:
                conn.execute(text(f"ANALYZE {quote_ident(table.name)}"))
        with engine.begin() as conn:
            conn.execute(text(f"DROP SCHEMA IF EXISTS {quote_ident(schema)} CASCADE"))
            conn.execute(
                text(f"ALTER SCHEMA {quote_ident(loading)} RENAME TO {quote_ident(schema)}")
            )
    finally:
        engine.dispose()
    manifest.record(
        "postgres",
        status="complete",
        database=redact(database_url),
        schema=schema,
        table_counts=result.counts,
    )
    logger.info("Loaded UniProt %s into %s", release_dir.name, result.location)
    return result
