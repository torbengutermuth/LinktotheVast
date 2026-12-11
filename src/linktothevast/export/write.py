"""Write a file export of the linked data (``linktothevast export``, decision D22).

One directory per release and variant (``tables.directory_name``), holding every table of
``tables.TABLES`` as Parquet (zstd) and as gzipped TSV, a ``README.md`` with the data
dictionary and licence, and a ``manifest.json`` with row counts and checksums.

- **One snapshot.** All tables are read in one REPEATABLE READ transaction, so they agree
  with each other even if the database changes meanwhile.
- **Streaming.** Rows come from a server-side cursor in batches and are written to both
  formats as they arrive; a table never has to fit in memory.
- **Never a partial export.** Files are written into ``<name>.partial`` and the directory is
  renamed only when everything (README and manifest included) is written.
- **PDBbind guard.** The public variant is checked row by row: a ``pdbbind`` value in a
  source column aborts the export (PDBbind may not be redistributed).
"""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

from linktothevast import __version__
from linktothevast.db.engine import make_engine
from linktothevast.export.tables import (
    TABLES,
    Table,
    directory_name,
    render_readme,
    setup_statements,
    variant_name,
)
from linktothevast.ingestion.base import atomic_write_text, utc_now

if TYPE_CHECKING:
    import pyarrow as pa

logger = logging.getLogger(__name__)

#: Rows fetched and written per batch (one Parquet row group each).
BATCH_ROWS = 100_000

#: Columns whose values name a source; none may say ``pdbbind`` in the public variant.
SOURCE_COLUMNS = ("activity_source", "source", "target_source")

FORMATS = ("parquet", "tsv.gz")


class ExportError(RuntimeError):
    """The database cannot be exported as asked (or the PDBbind guard tripped)."""


@dataclass
class ExportResult:
    directory: Path
    release: str
    variant: str
    sample: bool
    row_counts: dict[str, int] = field(default_factory=dict)
    seconds: float = 0.0


def arrow_schema(table: Table) -> pa.Schema:
    """The table's columns as an Arrow schema, each with its description as metadata."""
    import pyarrow as pa

    types = {
        "string": pa.string(),
        "int64": pa.int64(),
        "float64": pa.float64(),
        "bool": pa.bool_(),
    }
    return pa.schema(
        [
            pa.field(c.name, types[c.type], metadata={"description": c.description})
            for c in table.columns
        ]
    )


class TableWriter:
    """Writes batches of row tuples of one table to ``<name>.parquet`` and ``<name>.tsv.gz``."""

    def __init__(self, directory: Path, table: Table, *, forbid_pdbbind: bool) -> None:
        import pyarrow as pa
        import pyarrow.csv as pacsv
        import pyarrow.parquet as pq

        self.table = table
        self.schema = arrow_schema(table)
        self.paths = {
            "parquet": directory / f"{table.name}.parquet",
            "tsv.gz": directory / f"{table.name}.tsv.gz",
        }
        self.n_rows = 0
        self._guarded = (
            [i for i, c in enumerate(table.columns) if c.name in SOURCE_COLUMNS]
            if forbid_pdbbind
            else []
        )
        self._parquet = pq.ParquetWriter(self.paths["parquet"], self.schema, compression="zstd")
        self._tsv_stream = pa.CompressedOutputStream(str(self.paths["tsv.gz"]), "gzip")
        self._tsv = pacsv.CSVWriter(
            self._tsv_stream,
            self.schema,
            write_options=pacsv.WriteOptions(delimiter="\t", quoting_style="needed"),
        )

    def write(self, rows: list[tuple[Any, ...]]) -> None:
        import pyarrow as pa

        if not rows:
            return
        for i in self._guarded:
            if any(row[i] == "pdbbind" for row in rows):
                raise ExportError(
                    f"{self.table.name}: a PDBbind row reached the public variant "
                    f"(column {self.table.columns[i].name}); nothing was published"
                )
        columns = list(zip(*rows, strict=True))
        batch = pa.RecordBatch.from_arrays(
            [pa.array(col, type=f.type) for col, f in zip(columns, self.schema, strict=True)],
            schema=self.schema,
        )
        self._parquet.write_batch(batch)
        self._tsv.write_batch(batch)
        self.n_rows += len(rows)

    def close(self) -> None:
        self._parquet.close()
        self._tsv.close()
        self._tsv_stream.close()

    def __enter__(self) -> TableWriter:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _key_values(conn: Any, sql: str) -> dict[str, str]:
    """Key/value rows of a metadata table; empty if the table does not exist (a sample
    without UniProt, …). Checked first, so a missing table never aborts the snapshot."""
    table = sql.split(" FROM ", 1)[1].split()[0]
    if conn.execute("SELECT to_regclass(%s)", (table,)).fetchone()[0] is None:
        return {}
    return {str(k): str(v) for k, v in conn.execute(sql).fetchall()}


def read_versions(conn: Any, *, with_pdbbind: bool) -> tuple[str, bool, dict[str, str]]:
    """(data release, is sample, source versions) of the database; refuses mixed builds."""
    structure = _key_values(conn, "SELECT key, value FROM core.build_info WHERE side = 'structure'")
    activity = _key_values(conn, "SELECT key, value FROM core.build_info WHERE side = 'activity'")
    links = _key_values(
        conn, "SELECT key, value FROM derived.run_info WHERE component = 'entry_links'"
    )
    blast = _key_values(
        conn, "SELECT key, value FROM derived.run_info WHERE component = 'sequence_alignments'"
    )
    pdb = _key_values(conn, "SELECT key, value FROM pdb_staging.load_info")
    uniprot = _key_values(conn, "SELECT key, value FROM uniprot_staging.load_info")
    if not links:
        raise ExportError("no entry links: run the link steps (link entries) first")
    releases = {structure.get("data_release"), activity.get("data_release")}
    releases.add(links.get("data_release"))
    if len(releases) != 1 or None in releases:
        raise ExportError(f"the builds and links disagree on the data release: {releases}")
    samples = {structure.get("sample"), activity.get("sample"), links.get("sample")}
    if len(samples) != 1:
        raise ExportError(f"the builds and links come from different samples: {samples}")
    versions = {
        "data release": next(iter(releases)),
        "PDB release": structure.get("pdb_release", ""),
        "SIFTS": pdb.get("sifts_release", ""),
        "ChEMBL": activity.get("chembl_version", ""),
        "BindingDB": activity.get("bindingdb_release", ""),
        "UniProt": uniprot.get("release", ""),
        "BLAST+": blast.get("blast_version", ""),
        "RDKit": activity.get("rdkit_version", ""),
        "standardization": activity.get("standardization", ""),
        "LinktotheVast": __version__,
    }
    if with_pdbbind:
        versions["PDBbind"] = activity.get("pdbbind_release", "")
    versions = {k: v for k, v in versions.items() if v}
    return next(iter(releases)), samples != {"full"}, versions


def export_tables(
    database_url: str,
    out_dir: Path,
    *,
    with_pdbbind: bool = False,
    replace: bool = False,
    tables: tuple[Table, ...] = TABLES,
) -> ExportResult:
    """Write one export directory under ``out_dir``; return where and how many rows."""
    start = time.monotonic()
    engine = make_engine(database_url)
    raw = engine.raw_connection()
    try:
        conn = raw.driver_connection  # psycopg: server-side cursors
        conn.execute("SET TRANSACTION ISOLATION LEVEL REPEATABLE READ")
        if conn.execute("SELECT to_regclass('ids.public_molecules')").fetchone()[0] is None:
            raise ExportError("no public IDs (schema ids): the database predates migration 0018")
        release, sample, versions = read_versions(conn, with_pdbbind=with_pdbbind)

        name = directory_name(release, with_pdbbind=with_pdbbind, sample=sample)
        final = out_dir / name
        partial = out_dir / f"{name}.partial"
        if final.exists() and not replace:
            raise ExportError(f"{final} exists; pass --replace to write it again")
        shutil.rmtree(partial, ignore_errors=True)
        partial.mkdir(parents=True)

        for statement in setup_statements(with_pdbbind):
            conn.execute(statement)
        result = ExportResult(final, release, variant_name(with_pdbbind), sample)
        manifest_tables: dict[str, Any] = {}
        for table in tables:
            t0 = time.monotonic()
            with conn.cursor(name=f"export_{table.name}") as cursor:
                cursor.itersize = BATCH_ROWS
                cursor.execute(table.query(with_pdbbind=with_pdbbind))
                with TableWriter(partial, table, forbid_pdbbind=not with_pdbbind) as writer:
                    while rows := cursor.fetchmany(BATCH_ROWS):
                        writer.write(rows)
            result.row_counts[table.name] = writer.n_rows
            manifest_tables[table.name] = {
                "rows": writer.n_rows,
                "files": {
                    fmt: {
                        "path": path.name,
                        "bytes": path.stat().st_size,
                        "sha256": sha256(path),
                    }
                    for fmt, path in writer.paths.items()
                },
            }
            logger.info("%s: %d rows in %.0f s", table.name, writer.n_rows, time.monotonic() - t0)
        conn.rollback()  # read only: drops the temp tables

        created_at = utc_now()
        atomic_write_text(
            partial / "README.md",
            render_readme(
                release=release,
                with_pdbbind=with_pdbbind,
                sample=sample,
                created_at=created_at,
                versions=versions,
                row_counts=result.row_counts,
                formats=FORMATS,
            ),
        )
        manifest = {
            "release": release,
            "variant": variant_name(with_pdbbind),
            "sample": sample,
            "created_at": created_at,
            "redistributable": not with_pdbbind,
            "licence": "INTERNAL (contains PDBbind)" if with_pdbbind else "CC BY-SA 3.0",
            "versions": versions,
            "tables": manifest_tables,
        }
        atomic_write_text(partial / "manifest.json", json.dumps(manifest, indent=2) + "\n")
        if final.exists():
            shutil.rmtree(final)
        partial.rename(final)
    finally:
        raw.close()
        engine.dispose()
    result.seconds = time.monotonic() - start
    return result
