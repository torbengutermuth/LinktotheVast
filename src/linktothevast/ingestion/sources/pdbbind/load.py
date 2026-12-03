"""Load a registered PDBbind release into schema ``pdbbind_staging`` of ``linker`` (D17).

The index files are parsed (:mod:`.index`) and copied into
``pdbbind_staging_loading``, which replaces ``pdbbind_staging`` by a schema
rename in one transaction, like the PDB loader: readers see the previous
release or the new one, never a half-built load. ``build activity`` reads it
from the same database, where it can be joined with ``pdb_staging``.

"Keep everything": every data line is stored, the ones that can't become
activities with their ``skip_reason`` (and the raw ``line``), together with
the PDBbind fields that have no ChEMBL counterpart (resolution, release year,
reference, note, -logK, refined-set membership, UniProt ID, protein name).

Tables:

- ``affinities``: one row per data line (key ``line_number``; ``pdb_id`` is
  indexed but not unique: a repeated code is kept and marked
  ``duplicate_pdb_id``), parsed and standardized.
- ``protein_names``: one row per PDB code of the name file.
- ``load_info``: release, file hashes, counts.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from sqlalchemy import (
    Boolean,
    Column,
    Connection,
    Float,
    Integer,
    MetaData,
    Numeric,
    SmallInteger,
    String,
    Table,
    Text,
    text,
)
from sqlalchemy.schema import CreateTable

from linktothevast import __version__
from linktothevast.db.engine import PDBBIND_STAGING_SCHEMA, make_engine, quote_ident, redact
from linktothevast.ingestion.base import Manifest, utc_now
from linktothevast.ingestion.sources.pdbbind import index
from linktothevast.ingestion.sources.pdbbind.download import SOURCE, index_files

logger = logging.getLogger(__name__)

metadata = MetaData()

affinities = Table(
    "affinities",
    metadata,
    Column("line_number", Integer, primary_key=True, autoincrement=False),
    Column("pdb_id", String(12)),
    Column("resolution", Text),
    Column("release_year", Integer),
    Column("neg_log_affinity", Numeric),
    Column("affinity", Text),
    Column("reference", Text),
    Column("ligand_name", Text),
    Column("note", Text),
    Column("comp_id", Text),
    # The measurement in ChEMBL's activities fields (index.Measurement).
    Column("type", Text),
    Column("relation", Text),
    Column("value", Numeric),
    Column("units", Text),
    Column("standard_type", Text),
    Column("standard_relation", Text),
    Column("standard_value", Numeric),
    Column("standard_units", Text),
    Column("standard_flag", SmallInteger),
    Column("pchembl_value", Numeric),
    Column("uo_units", Text),
    Column("qudt_units", Text),
    Column("bao_endpoint", Text),
    Column("neg_log_value", Float),
    Column("neg_log_mismatch", Boolean),
    Column("in_refined_set", Boolean),
    Column("skip_reason", Text),
    Column("line", Text),
)
protein_names = Table(
    "protein_names",
    metadata,
    Column("pdb_id", String(12), primary_key=True),
    Column("release_year", Integer),
    Column("uniprot_id", Text),
    Column("protein_name", Text),
)
load_info = Table(
    "load_info",
    metadata,
    Column("key", Text, primary_key=True),
    Column("value", Text),
)
INDEXES = {"ix_affinities_pdb_id": ("affinities", "pdb_id")}


@dataclass
class PdbbindLoadResult:
    release: str
    location: str
    version: str = ""
    counts: dict[str, int] = field(default_factory=dict)
    parse: index.ParseCounts = field(default_factory=index.ParseCounts)


def affinity_row(record: index.AffinityRecord, refined: set[str]) -> dict[str, Any]:
    m = record.measurement
    return {
        "line_number": record.line_number,
        "pdb_id": record.pdb_id,
        "resolution": record.resolution,
        "release_year": record.release_year,
        "neg_log_affinity": record.neg_log_affinity,
        "affinity": record.affinity,
        "reference": record.reference,
        "ligand_name": record.ligand_name,
        "note": record.note,
        "comp_id": record.comp_id,
        "type": m and m.type,
        "relation": m and m.relation,
        "value": m and m.value,
        "units": m and m.units,
        "standard_type": m and m.standard_type,
        "standard_relation": m and m.standard_relation,
        "standard_value": m and m.standard_value,
        "standard_units": m and index.STANDARD_UNITS,
        "standard_flag": m and 1,
        "pchembl_value": m and m.pchembl_value,
        "uo_units": m and index.UO_NM,
        "qudt_units": m and index.QUDT_NM,
        "bao_endpoint": m and m.bao_endpoint,
        "neg_log_value": m and m.neg_log_value,
        "neg_log_mismatch": record.neg_log_mismatch if m else None,
        "in_refined_set": record.pdb_id in refined if record.pdb_id else None,
        "skip_reason": record.skip_reason,
        "line": record.line,
    }


def _read_lines(path: Path) -> list[str]:
    # PDBbind's files are ASCII; replace rather than fail on a stray byte.
    return path.read_text(encoding="utf-8", errors="replace").splitlines()


def _copy(conn: Connection, table: Table, rows: Iterable[dict[str, Any]]) -> int:
    columns: Sequence[str] = [c.name for c in table.columns]
    statement = f"COPY {quote_ident(table.name)} ({', '.join(columns)}) FROM STDIN"
    count = 0
    with conn.connection.driver_connection.cursor() as cursor, cursor.copy(statement) as copy:
        for row in rows:
            copy.write_row([row.get(c) for c in columns])
            count += 1
    return count


def load_pdbbind(
    release_dir: Path, database_url: str, *, schema: str = PDBBIND_STAGING_SCHEMA
) -> PdbbindLoadResult:
    """Parse the registered index files of ``release_dir`` into ``schema`` (PostgreSQL)."""
    files = index_files(release_dir)
    data_file = next(files[p] for p in index.DATA_FILES if p in files)
    records = index.parse_data_file(_read_lines(data_file))
    # v2020.R1 has no name or refined-set file.
    names = (
        index.parse_name_file(_read_lines(files[index.NAME_FILE]))
        if index.NAME_FILE in files
        else {}
    )
    refined = (
        index.refined_ids(_read_lines(files[index.REFINED_FILE]))
        if index.REFINED_FILE in files
        else set()
    )
    result = PdbbindLoadResult(
        release_dir.name,
        f"{redact(database_url)} (schema {schema})",
        version=index.file_version(data_file.name),
    )
    result.parse = index.ParseCounts.of(records)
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
            result.counts["affinities"] = _copy(
                conn, affinities, (affinity_row(r, refined) for r in records)
            )
            result.counts["protein_names"] = _copy(
                conn, protein_names, (n.__dict__ for n in names.values())
            )
            result.counts["refined_set"] = len(refined)
            for name, (table, columns) in INDEXES.items():
                conn.execute(text(f"CREATE INDEX {name} ON {table} ({columns})"))
            info = {
                "release": release_dir.name,
                # From the data file's name, e.g. 2020R1: what the build records.
                "version": result.version,
                "data_file": data_file.name,
                "loaded_at": utc_now(),
                "code_version": __version__,
                **{f"sha256_{prefix}": manifest.items[prefix].get("sha256") for prefix in files},
                **{f"n_{name}": n for name, n in result.counts.items()},
                **{f"skipped_{reason}": n for reason, n in result.parse.by_reason.items()},
                "neg_log_mismatches": result.parse.neg_log_mismatches,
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
    logger.info("Loaded PDBbind %s into %s", release_dir.name, result.location)
    return result
