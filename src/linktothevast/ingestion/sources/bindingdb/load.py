"""Load a downloaded BindingDB release into schema ``bindingdb_staging`` of ``linker`` (D18).

The TSV is read straight from the zip archive, parsed (:mod:`.tsv`), and
copied into ``bindingdb_staging_loading``, which replaces ``bindingdb_staging``
by a schema rename in one transaction, like the other loaders: readers see the
previous release or the new one, never a half-built load.

"Keep everything": every data line is stored, ChEMBL's imported rows
included (the build leaves them out) and unusable lines with their
``skip_reason``, together with the fields that have no ChEMBL counterpart
(pH, temperature, institution, PDB IDs of the complex, cross references).

The file has 3 million lines of up to 640 columns, so nothing is held in
memory: one pass feeds three ``COPY`` streams on three connections at once
(reactant sets, measurements, chains). Sequences repeat across lines and are
stored once, by MD5.

Tables:

- ``reactant_sets``: one row per data line (key ``reactant_set_id``).
- ``measurements``: one row per filled measurement column (key
  ``reactant_set_id``, ``type``), parsed the ChEMBL way, or unparsed with a reason.
- ``chains``: one row per target chain (key ``reactant_set_id``, ``chain_number``)
  with its sequence's MD5 and UniProt names and IDs.
- ``sequences``: the cleaned chain sequences (key ``sequence_md5``).
- ``load_info``: release, archive hash, counts.
"""

from __future__ import annotations

import io
import logging
import zipfile
from collections import Counter
from contextlib import ExitStack
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from sqlalchemy import (
    BigInteger,
    Column,
    Connection,
    Date,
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
from linktothevast.db.engine import BINDINGDB_STAGING_SCHEMA, make_engine, quote_ident, redact
from linktothevast.ingestion.base import Manifest, utc_now
from linktothevast.ingestion.sources.bindingdb import tsv
from linktothevast.ingestion.sources.bindingdb.download import ITEM, SOURCE, archive_path

logger = logging.getLogger(__name__)

metadata = MetaData()

reactant_sets = Table(
    "reactant_sets",
    metadata,
    Column("reactant_set_id", BigInteger, primary_key=True, autoincrement=False),
    Column("line_number", Integer, nullable=False),
    Column("monomer_id", BigInteger),
    Column("smiles", Text),
    Column("inchi", Text),
    Column("inchikey", String(27)),
    Column("ligand_name", Text),
    Column("target_name", Text),
    Column("organism", Text),
    Column("ph", Numeric),
    Column("temperature_c", Numeric),
    Column("data_source", Text),
    Column("article_doi", Text),
    Column("entry_doi", Text),
    Column("pmid", Text),
    Column("pubchem_aid", Text),
    Column("patent_number", Text),
    Column("authors", Text),
    Column("publication_date", Date),
    Column("date_in_bindingdb", Date),
    Column("institution", Text),
    Column("ligand_het_id", Text),
    Column("complex_pdb_ids", Text),
    Column("pubchem_cid", Text),
    Column("chebi_id", Text),
    Column("chembl_id", Text),
    Column("drugbank_id", Text),
    Column("n_chains", SmallInteger),
    #: MD5 of the sorted distinct chain sequence MD5s (NULL if a chain is invalid).
    Column("sequence_set_md5", String(32)),
    Column("n_sequences", SmallInteger),
    #: Point mutations the target name lists (not necessarily in the sequences).
    Column("named_mutations", Text),
    Column("skip_reason", Text),
)
measurements = Table(
    "measurements",
    metadata,
    Column("reactant_set_id", BigInteger, primary_key=True, autoincrement=False),
    Column("type", Text, primary_key=True),
    Column("text", Text),
    Column("relation", Text),
    Column("value", Numeric),
    Column("units", Text),
    Column("standard_type", Text),
    Column("standard_relation", Text),
    Column("standard_value", Numeric),
    Column("standard_units", Text),
    Column("pchembl_value", Numeric),
    Column("uo_units", Text),
    Column("qudt_units", Text),
    Column("bao_endpoint", Text),
    Column("skip_reason", Text),
)
chains = Table(
    "chains",
    metadata,
    Column("reactant_set_id", BigInteger, primary_key=True, autoincrement=False),
    Column("chain_number", SmallInteger, primary_key=True, autoincrement=False),
    Column("sequence_md5", String(32)),
    #: Only for an invalid sequence (the valid ones are in ``sequences``).
    Column("invalid_sequence", Text),
    Column("pdb_ids", Text),
    Column("swissprot_name", Text),
    Column("swissprot_entry", Text),
    Column("swissprot_id", Text),
    Column("trembl_name", Text),
    Column("trembl_entry", Text),
    Column("trembl_id", Text),
)
sequences = Table(
    "sequences",
    metadata,
    Column("sequence_md5", String(32), primary_key=True),
    Column("sequence", Text, nullable=False),
    Column("length", Integer, nullable=False),
)
load_info = Table(
    "load_info",
    metadata,
    Column("key", Text, primary_key=True),
    Column("value", Text),
)
#: Indexes besides the primary keys, added after COPY.
INDEXES = {
    "ix_reactant_sets_monomer_id": ("reactant_sets", "monomer_id"),
    "ix_reactant_sets_entry_doi": ("reactant_sets", "entry_doi"),
    "ix_chains_sequence_md5": ("chains", "sequence_md5"),
}


@dataclass
class BindingdbLoadResult:
    release: str
    location: str
    counts: dict[str, int] = field(default_factory=dict)
    #: Lines by curation source, and skipped lines by reason.
    by_source: Counter[str] = field(default_factory=Counter)
    skipped: Counter[str] = field(default_factory=Counter)
    unparsed_values: int = 0


def reactant_set_row(row: tsv.ReactantSet) -> dict[str, Any]:
    g = row.get
    return {
        "reactant_set_id": row.reactant_set_id,
        "line_number": row.line_number,
        "monomer_id": tsv.parse_int(g(tsv.MONOMER_ID) or ""),
        "smiles": g(tsv.SMILES),
        "inchi": g(tsv.INCHI),
        "inchikey": g(tsv.INCHIKEY),
        "ligand_name": g(tsv.LIGAND_NAME),
        "target_name": g(tsv.TARGET_NAME),
        "organism": g(tsv.ORGANISM),
        "ph": tsv.parse_decimal(g(tsv.PH) or ""),
        "temperature_c": tsv.parse_temperature(g(tsv.TEMPERATURE) or ""),
        "data_source": row.data_source,
        "article_doi": g(tsv.ARTICLE_DOI),
        "entry_doi": g(tsv.ENTRY_DOI),
        "pmid": g(tsv.PMID),
        "pubchem_aid": g(tsv.PUBCHEM_AID),
        "patent_number": g(tsv.PATENT),
        "authors": g(tsv.AUTHORS),
        "publication_date": tsv.parse_date(g(tsv.PUBLICATION_DATE) or ""),
        "date_in_bindingdb": tsv.parse_date(g(tsv.DATE_IN_BINDINGDB) or ""),
        "institution": g(tsv.INSTITUTION),
        "ligand_het_id": g(tsv.LIGAND_HET_ID),
        "complex_pdb_ids": g(tsv.COMPLEX_PDB_IDS),
        "pubchem_cid": g(tsv.PUBCHEM_CID),
        "chebi_id": g(tsv.CHEBI_ID),
        "chembl_id": g(tsv.CHEMBL_ID),
        "drugbank_id": g(tsv.DRUGBANK_ID),
        "n_chains": tsv.parse_int(g(tsv.N_CHAINS) or ""),
        "sequence_set_md5": row.sequence_set_md5,
        "n_sequences": row.n_distinct_sequences,
        "named_mutations": tsv.named_mutations(g(tsv.TARGET_NAME) or ""),
        "skip_reason": row.skip_reason,
    }


def measurement_row(reactant_set_id: int, m: tsv.Measurement) -> dict[str, Any]:
    return {"reactant_set_id": reactant_set_id, **m.__dict__}


def chain_row(reactant_set_id: int, c: tsv.Chain) -> dict[str, Any]:
    return {
        "reactant_set_id": reactant_set_id,
        "chain_number": c.number,
        "sequence_md5": c.sequence_md5,
        "invalid_sequence": None if c.sequence else c.raw_sequence,
        "pdb_ids": c.pdb_ids,
        "swissprot_name": c.swissprot_name,
        "swissprot_entry": c.swissprot_entry,
        "swissprot_id": c.swissprot_id,
        "trembl_name": c.trembl_name,
        "trembl_entry": c.trembl_entry,
        "trembl_id": c.trembl_id,
    }


def _columns(table: Table) -> list[str]:
    return [c.name for c in table.columns]


def _copy_statement(table: Table) -> str:
    return f"COPY {quote_ident(table.name)} ({', '.join(_columns(table))}) FROM STDIN"


def _open_copy(stack: ExitStack, conn: Connection, table: Table) -> Any:
    cursor = stack.enter_context(conn.connection.driver_connection.cursor())
    return stack.enter_context(cursor.copy(_copy_statement(table)))


def _write(copy: Any, table: Table, row: dict[str, Any]) -> None:
    copy.write_row([row.get(c) for c in _columns(table)])


def read_lines(archive: Path) -> io.TextIOWrapper:
    """The TSV inside the archive as text lines (UTF-8, stray bytes replaced)."""
    z = zipfile.ZipFile(archive)
    names = [n for n in z.namelist() if n.endswith(".tsv")]
    if len(names) != 1:
        raise ValueError(f"{archive.name}: expected one .tsv file, found {names}")
    return io.TextIOWrapper(z.open(names[0]), encoding="utf-8", errors="replace", newline="")


def copy_rows(
    connections: tuple[Connection, Connection, Connection],
    rows: Any,
    result: BindingdbLoadResult,
) -> dict[str, str]:
    """Stream parsed rows into reactant_sets, measurements, chains; return the sequences."""
    seen_sequences: dict[str, str] = {}
    seen_ids: set[int] = set()
    with ExitStack() as stack:
        copies = [
            _open_copy(stack, conn, table)
            for conn, table in zip(connections, (reactant_sets, measurements, chains), strict=True)
        ]
        for row in rows:
            if row.reactant_set_id is None or row.reactant_set_id in seen_ids:
                # Not a usable key: counted, not stored (never seen in 202612).
                result.skipped[
                    "unparsed_line" if row.reactant_set_id is None else "duplicate_id"
                ] += 1
                continue
            seen_ids.add(row.reactant_set_id)
            result.by_source[row.data_source or ""] += 1
            if row.skip_reason:
                result.skipped[row.skip_reason] += 1
            _write(copies[0], reactant_sets, reactant_set_row(row))
            for m in row.measurements:
                if not m.parsed:
                    result.unparsed_values += 1
                _write(copies[1], measurements, measurement_row(row.reactant_set_id, m))
            for c in row.chains:
                if c.sequence:
                    seen_sequences.setdefault(c.sequence_md5 or "", c.sequence)
                _write(copies[2], chains, chain_row(row.reactant_set_id, c))
    return seen_sequences


def load_bindingdb(
    release_dir: Path, database_url: str, *, schema: str = BINDINGDB_STAGING_SCHEMA
) -> BindingdbLoadResult:
    """Parse the downloaded TSV archive of ``release_dir`` into ``schema`` (PostgreSQL)."""
    archive = archive_path(release_dir)
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=release_dir.name)
    result = BindingdbLoadResult(release_dir.name, f"{redact(database_url)} (schema {schema})")
    loading = f"{schema}_loading"
    engine = make_engine(database_url)
    try:
        with engine.begin() as conn:
            conn.execute(text(f"DROP SCHEMA IF EXISTS {quote_ident(loading)} CASCADE"))
            conn.execute(text(f"CREATE SCHEMA {quote_ident(loading)}"))
            conn.execute(text(f"SET LOCAL search_path TO {quote_ident(loading)}"))
            for table in metadata.sorted_tables:
                conn.execute(CreateTable(table))
        # Three connections, one COPY each, fed from one pass over the file. They
        # commit separately, which is safe: nothing reads the loading schema.
        stream_engine = make_engine(database_url, search_path=loading)
        try:
            with ExitStack() as stack:
                conns = tuple(stack.enter_context(stream_engine.begin()) for _ in range(3))
                with read_lines(archive) as lines:
                    found = copy_rows(conns, tsv.parse_lines(lines), result)  # type: ignore[arg-type]
                with (
                    conns[0].connection.driver_connection.cursor() as cursor,
                    cursor.copy(_copy_statement(sequences)) as copy,
                ):
                    for md5, sequence in sorted(found.items()):
                        copy.write_row([md5, sequence, len(sequence)])
        finally:
            stream_engine.dispose()

        result.counts = {"sequences": len(found)}
        with engine.begin() as conn:
            conn.execute(text(f"SET LOCAL search_path TO {quote_ident(loading)}"))
            for name, (table, columns) in INDEXES.items():
                conn.execute(text(f"CREATE INDEX {name} ON {table} ({columns})"))
            for table in (reactant_sets, measurements, chains):
                result.counts[table.name] = conn.execute(
                    text(f"SELECT COUNT(*) FROM {quote_ident(table.name)}")
                ).scalar_one()
            info = {
                "release": release_dir.name,
                "archive": archive.name,
                "sha256_archive": manifest.items[ITEM].get("sha256"),
                "md5_archive": manifest.items[ITEM].get("md5"),
                "loaded_at": utc_now(),
                "code_version": __version__,
                **{f"n_{name}": n for name, n in result.counts.items()},
                **{f"source_{name}": n for name, n in sorted(result.by_source.items())},
                **{f"skipped_{reason}": n for reason, n in sorted(result.skipped.items())},
                "unparsed_values": result.unparsed_values,
            }
            for key, value in info.items():
                conn.execute(
                    text("INSERT INTO load_info (key, value) VALUES (:k, :v)"),
                    {"k": key, "v": str(value)},
                )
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
    logger.info("Loaded BindingDB %s into %s", release_dir.name, result.location)
    return result
