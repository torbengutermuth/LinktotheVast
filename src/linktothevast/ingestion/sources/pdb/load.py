"""Build queryable tables from a downloaded PDB release.

Targets:

- **PostgreSQL** (``DATABASE_URL``): the tables go into schema ``pdb_staging``
  of the ``linker`` database. They are built in ``pdb_staging_loading`` with
  ``COPY`` and swapped in by a schema rename in one transaction, so readers
  see either the previous release or the new one, never a half-built load.
- **SQLite** (no URL): ``DATA_DIR/pdb/<release>/pdb.sqlite``, built in a
  temporary file and renamed when finished, for the same reason.

Tables:

- ``ccd_components`` / ``ccd_descriptors``: every CCD entry, its descriptors
  (SMILES, InChI, InChIKey), and its full CIF block for inspection
- ``seqres``: SEQRES sequence of every chain of every entry, from
  ``pdb_seqres.txt`` (``source = 'pdb_seqres'``), with chains missing there
  filled from RCSB's entity sequences (``source = 'rcsb_graphql'``)
- ``entries``: experimental method, resolution, release date, primary citation
- ``polymer_chains``: label ↔ author chain IDs, polymer type, source organism
- ``ligand_instances``: every non-polymer ligand instance with its position
  (``resid_chain``, e.g. ``201_A``)
- ``ligand_chain_contacts``: which chains are close to each ligand instance
  (minimum distance, number of neighbouring residues); ``target_kind`` is
  ``polymer`` or ``branched`` (glycan)
- ``ligand_neighbor_residues``: the neighbouring residues themselves
- ``unwanted_ligands``: the project's unwanted-ligand list
- ``sifts_chain_uniprot``: SIFTS' UniProt segments per author chain (D21), if the
  ``sifts`` part was downloaded; all of them, also for entries newer than the release
- view ``entry_ligand_counts``: how often each component occurs per entry
- ``load_info``: which release was loaded, when, and by which code version

Keys: every table except ``ligand_neighbor_residues`` and ``sifts_chain_uniprot`` has a
primary key from the source's own identifiers (entry ID, label chain ID, CCD code), and the
tables reference each other with foreign keys (:data:`metadata`). On
PostgreSQL the foreign keys are added after ``COPY`` (much faster than
checking each row) and then validated. A key the data violates, for example
``seqres`` → ``entries`` after a ``--limit`` download, does not fail the
load: it stays ``NOT VALID`` and is listed in ``load_info``
(``unvalidated_foreign_keys``). SQLite gets the same keys in its
``CREATE TABLE`` statements but does not enforce foreign keys.
"""

from __future__ import annotations

import csv
import logging
import os
from collections.abc import Iterable, Iterator
from importlib.resources import files
from itertools import islice
from pathlib import Path
from typing import Any

from sqlalchemy import (
    Boolean,
    Column,
    Connection,
    Engine,
    Float,
    ForeignKeyConstraint,
    Integer,
    MetaData,
    String,
    Table,
    Text,
    UniqueConstraint,
    create_engine,
    event,
    inspect,
    text,
)
from sqlalchemy.exc import IntegrityError
from sqlalchemy.schema import AddConstraint, CreateTable

from linktothevast import __version__
from linktothevast.db.engine import (
    PDB_STAGING_SCHEMA,
    is_postgres,
    make_engine,
    quote_ident,
    redact,
)
from linktothevast.ingestion.base import Manifest, utc_now
from linktothevast.ingestion.sources.pdb import ccd, ligands, seqres, sifts

logger = logging.getLogger(__name__)

DATABASE_FILE = "pdb.sqlite"
CHUNK = 20_000

#: Deterministic constraint names, so warnings and ``load_info`` can name them.
NAMING_CONVENTION = {
    "pk": "pk_%(table_name)s",
    "uq": "uq_%(table_name)s_%(column_0_N_name)s",
    "fk": "fk_%(table_name)s_%(referred_table_name)s",
}

metadata = MetaData(naming_convention=NAMING_CONVENTION)

ccd_components = Table(
    "ccd_components",
    metadata,
    Column("comp_id", String(5), primary_key=True),
    Column("name", Text),
    Column("type", Text),
    Column("pdbx_type", Text),
    Column("formula", Text),
    Column("formula_weight", Float),
    Column("formal_charge", Integer),
    Column("n_atoms", Integer),
    Column("n_heavy_atoms", Integer),
    Column("smiles", Text),
    Column("inchi", Text),
    Column("inchikey", String(27)),
    Column("synonyms", Text),
    Column("one_letter_code", Text),
    Column("three_letter_code", Text),
    Column("parent_comp_id", Text),
    Column("release_status", Text),
    Column("replaced_by", Text),
    Column("initial_date", Text),
    Column("modified_date", Text),
    Column("ambiguous_flag", Text),
    Column("cif_block", Text),
)
#: Key as in the CCD's ``pdbx_chem_comp_descriptor`` category.
ccd_descriptors = Table(
    "ccd_descriptors",
    metadata,
    Column("comp_id", String(5), primary_key=True),
    Column("type", Text, primary_key=True),
    Column("program", Text, primary_key=True),
    Column("program_version", Text, primary_key=True),
    Column("descriptor", Text),
    ForeignKeyConstraint(["comp_id"], ["ccd_components.comp_id"]),
)
#: One row per author chain. No foreign key to ``polymer_chains``: pdb_seqres.txt
#: has chains RCSB does not list (36ZA has one with an empty chain ID), and
#: after a ``--limit`` download it covers far more entries than the ligand tables.
seqres_table = Table(
    "seqres",
    metadata,
    Column("entry_id", String(12), primary_key=True),
    Column("auth_asym_id", Text, primary_key=True),
    Column("mol_type", Text),
    Column("length", Integer),
    Column("description", Text),
    Column("sequence", Text),
    Column("source", Text),
    ForeignKeyConstraint(["entry_id"], ["entries.entry_id"]),
)
#: Per-chain SEQRES sequences from RCSB, used to fill chains missing from pdb_seqres.txt.
#: Dropped after the fill.
rcsb_chain_sequences = Table(
    "rcsb_chain_sequences",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("auth_asym_id", Text),
    Column("mol_type", Text),
    Column("length", Integer),
    Column("description", Text),
    Column("sequence", Text),
)
entries = Table(
    "entries",
    metadata,
    Column("entry_id", String(12), primary_key=True),
    Column("experimental_method", Text),
    Column("resolution", Float),
    Column("initial_release_date", Text),
    Column("doi", Text),
    Column("pubmed_id", Integer),
)
#: Keyed by label chain ID; the author chain ID is unique too and joins to ``seqres``.
polymer_chains = Table(
    "polymer_chains",
    metadata,
    Column("entry_id", String(12), primary_key=True),
    Column("entity_id", Text),
    Column("asym_id", Text, primary_key=True),
    Column("auth_asym_id", Text, nullable=False),
    Column("polymer_type", Text),
    Column("taxonomy_ids", Text),
    Column("organisms", Text),
    UniqueConstraint("entry_id", "auth_asym_id"),
    ForeignKeyConstraint(["entry_id"], ["entries.entry_id"]),
    ForeignKeyConstraint(["entry_id", "auth_asym_id"], ["seqres.entry_id", "seqres.auth_asym_id"]),
)
#: Each non-polymer instance has its own label chain ID (``asym_id``).
ligand_instances = Table(
    "ligand_instances",
    metadata,
    Column("entry_id", String(12), primary_key=True),
    Column("entity_id", Text),
    Column("asym_id", Text, primary_key=True),
    Column("auth_asym_id", Text),
    Column("auth_seq_id", Text),
    Column("resid_chain", Text),
    Column("comp_id", String(5)),
    Column("prd_id", Text),
    Column("is_subject_of_investigation", Boolean),
    Column("is_covalent_to_polymer", Boolean),
    Column("covalent_partner_asym_ids", Text),
    Column("n_neighbor_residues", Integer),
    ForeignKeyConstraint(["entry_id"], ["entries.entry_id"]),
    ForeignKeyConstraint(["comp_id"], ["ccd_components.comp_id"]),
)
#: No foreign key from the target chain: polymer targets are in ``polymer_chains``,
#: but glycan (``branched``) targets have no table of their own.
ligand_chain_contacts = Table(
    "ligand_chain_contacts",
    metadata,
    Column("entry_id", String(12), primary_key=True),
    Column("ligand_asym_id", Text, primary_key=True),
    Column("target_asym_id", Text, primary_key=True),
    Column("target_auth_asym_id", Text),
    Column("target_kind", Text),
    Column("target_entity_id", Text),
    Column("min_distance", Float),
    Column("n_residues", Integer),
    ForeignKeyConstraint(
        ["entry_id", "ligand_asym_id"], ["ligand_instances.entry_id", "ligand_instances.asym_id"]
    ),
)
#: No primary key: one row per residue and atom pair, with no identifier of its own.
ligand_neighbor_residues = Table(
    "ligand_neighbor_residues",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("ligand_asym_id", Text),
    Column("target_asym_id", Text),
    Column("target_entity_id", Text),
    Column("target_auth_seq_id", Integer),
    Column("target_seq_id", Integer),
    Column("target_comp_id", String(5)),
    Column("ligand_atom_id", Text),
    Column("target_atom_id", Text),
    Column("distance", Float),
    Column("target_is_bound", Text),
    ForeignKeyConstraint(
        ["entry_id", "ligand_asym_id", "target_asym_id"],
        [
            "ligand_chain_contacts.entry_id",
            "ligand_chain_contacts.ligand_asym_id",
            "ligand_chain_contacts.target_asym_id",
        ],
    ),
)
#: No primary key or foreign key: one row per mapped segment (a chain can map to several
#: accessions and segments), and SIFTS covers entries newer than the release.
sifts_chain_uniprot = Table(
    "sifts_chain_uniprot",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("auth_asym_id", Text, nullable=False),
    Column("accession", Text, nullable=False),
    Column("res_beg", Integer),
    Column("res_end", Integer),
    Column("pdb_beg", Text),
    Column("pdb_end", Text),
    Column("sp_beg", Integer),
    Column("sp_end", Integer),
)
unwanted_ligands = Table(
    "unwanted_ligands",
    metadata,
    Column("het_code", String(8), primary_key=True),
    Column("categories", Text),
    Column("ccd_name", Text),
    Column("ccd_type", Text),
    Column("status", Text),
    Column("note", Text),
    Column("source", Text),
)
load_info = Table(
    "load_info",
    metadata,
    Column("key", Text, primary_key=True),
    Column("value", Text),
)

#: Created after loading, which is much faster than maintaining them during inserts.
#: Lookups by key are covered by the primary keys.
INDEXES = {
    "ix_ccd_components_inchikey": ("ccd_components", "inchikey"),
    "ix_ligand_instances_comp": ("ligand_instances", "comp_id"),
    "ix_neighbors_contact": (
        "ligand_neighbor_residues",
        "entry_id, ligand_asym_id, target_asym_id",
    ),
    "ix_sifts_chain": ("sifts_chain_uniprot", "entry_id, auth_asym_id"),
}

FILL_SEQRES = """
INSERT INTO seqres (entry_id, auth_asym_id, mol_type, length, description, sequence, source)
SELECT g.entry_id, g.auth_asym_id, g.mol_type, g.length, g.description, g.sequence, 'rcsb_graphql'
FROM rcsb_chain_sequences g
WHERE NOT EXISTS (
    SELECT 1 FROM seqres s WHERE s.entry_id = g.entry_id AND s.auth_asym_id = g.auth_asym_id
)
"""

ENTRY_LIGAND_COUNTS_VIEW = """
CREATE VIEW entry_ligand_counts AS
SELECT entry_id, comp_id, COUNT(*) AS n_instances
FROM ligand_instances
GROUP BY entry_id, comp_id
"""


def _chunks(rows: Iterable[dict[str, Any]], size: int = CHUNK) -> Iterator[list[dict[str, Any]]]:
    iterator = iter(rows)
    while chunk := list(islice(iterator, size)):
        yield chunk


def _write(conn: Connection, table: Table, rows: list[dict[str, Any]]) -> None:
    """Insert ``rows``: with ``COPY`` on PostgreSQL, executemany elsewhere."""
    if conn.dialect.name != "postgresql":
        conn.execute(table.insert(), rows)
        return
    columns = [c.name for c in table.columns]
    statement = f"COPY {quote_ident(table.name)} ({', '.join(columns)}) FROM STDIN"
    driver = conn.connection.driver_connection
    with driver.cursor() as cursor, cursor.copy(statement) as copy:
        for row in rows:
            copy.write_row([row.get(c) for c in columns])


def _insert(engine: Engine, table: Table, rows: Iterable[dict[str, Any]]) -> int:
    count = 0
    with engine.begin() as conn:
        for chunk in _chunks(rows):
            _write(conn, table, chunk)
            count += len(chunk)
    logger.info("Loaded %d rows into %s", count, table.name)
    return count


def _unwanted_rows() -> Iterator[dict[str, Any]]:
    path = files("linktothevast").joinpath("resources/unwanted_ligands.csv")
    with path.open(newline="", encoding="utf-8") as fh:
        yield from csv.DictReader(fh)


def _ccd_rows(path: Path) -> tuple[Iterator[dict[str, Any]], list[dict[str, Any]]]:
    descriptors: list[dict[str, Any]] = []

    def components() -> Iterator[dict[str, Any]]:
        for component in ccd.iter_components(path):
            descriptors.extend(component.descriptors)
            yield component.row

    return components(), descriptors


LIGAND_TABLES = (
    entries,
    polymer_chains,
    ligand_instances,
    ligand_chain_contacts,
    ligand_neighbor_residues,
    rcsb_chain_sequences,
)


def _insert_ligand_tables(engine: Engine, release_dir: Path) -> dict[str, int]:
    """Stream all ligand batch files into the ligand tables, flushing in chunks."""
    buffers: dict[str, list[dict[str, Any]]] = {t.name: [] for t in LIGAND_TABLES}
    counts = dict.fromkeys(buffers, 0)
    by_name = {t.name: t for t in LIGAND_TABLES}

    with engine.begin() as conn:

        def flush(name: str) -> None:
            if buffers[name]:
                _write(conn, by_name[name], buffers[name])
                counts[name] += len(buffers[name])
                buffers[name] = []

        for batch in ligands.iter_batch_files(release_dir):
            for entry in ligands.read_batch(batch)["entries"]:
                for name, rows in ligands.entry_rows(entry).items():
                    buffers[name].extend(rows)
                    if len(buffers[name]) >= CHUNK:
                        flush(name)
        for name in buffers:
            flush(name)
    for name, count in counts.items():
        logger.info("Loaded %d rows into %s", count, name)
    return counts


def _sqlite_fast_pragmas(engine: Engine) -> None:
    @event.listens_for(engine, "connect")
    def _pragmas(dbapi_connection: Any, _record: Any) -> None:
        cursor = dbapi_connection.cursor()
        cursor.execute("PRAGMA journal_mode=OFF")
        cursor.execute("PRAGMA synchronous=OFF")
        cursor.close()


def _create_tables(engine: Engine) -> None:
    """Create all tables; on PostgreSQL without foreign keys (see :func:`_add_foreign_keys`)."""
    with engine.begin() as conn:
        conn.execute(text("DROP VIEW IF EXISTS entry_ligand_counts"))
    metadata.drop_all(engine)
    if engine.dialect.name != "postgresql":
        metadata.create_all(engine)
        return
    with engine.begin() as conn:
        for table in metadata.sorted_tables:
            conn.execute(CreateTable(table, include_foreign_key_constraints=[]))


def _orphans(conn: Connection, fk: ForeignKeyConstraint) -> int:
    """Rows of the referencing table whose key is missing from the referenced table."""
    child, parent = fk.parent, fk.referred_table
    on = " AND ".join(
        f"p.{quote_ident(e.column.name)} = c.{quote_ident(e.parent.name)}" for e in fk.elements
    )
    not_null = " AND ".join(f"c.{quote_ident(c.name)} IS NOT NULL" for c in fk.columns)
    query = (
        f"SELECT COUNT(*) FROM {quote_ident(child.name)} c WHERE {not_null} AND NOT EXISTS "
        f"(SELECT 1 FROM {quote_ident(parent.name)} p WHERE {on})"
    )
    return conn.execute(text(query)).scalar_one()


def _add_foreign_keys(engine: Engine) -> list[str]:
    """Add the foreign keys and validate them. Returns those the data violates.

    Each key is added ``NOT VALID`` (instant) and then validated in a savepoint.
    A violated key stays ``NOT VALID``: it documents the relation without
    rejecting the release.
    """
    unvalidated: list[str] = []
    with engine.begin() as conn:
        for table in metadata.sorted_tables:
            for fk in sorted(table.foreign_key_constraints, key=lambda c: str(c.name)):
                # isolate_from_table=False: by default AddConstraint marks the shared
                # constraint so later CREATE TABLEs (e.g. a SQLite load) omit it.
                ddl = AddConstraint(fk, isolate_from_table=False).compile(dialect=conn.dialect)
                conn.execute(text(f"{ddl} NOT VALID"))
                try:
                    with conn.begin_nested():
                        conn.execute(
                            text(
                                f"ALTER TABLE {quote_ident(table.name)} "
                                f"VALIDATE CONSTRAINT {quote_ident(str(fk.name))}"
                            )
                        )
                except IntegrityError:
                    unvalidated.append(str(fk.name))
                    logger.warning(
                        "%d rows of %s violate %s; it is kept NOT VALID",
                        _orphans(conn, fk),
                        table.name,
                        fk.name,
                    )
    return unvalidated


def _build(engine: Engine, release_dir: Path, manifest: Manifest) -> dict[str, int]:
    _create_tables(engine)
    counts: dict[str, int] = {}
    counts["unwanted_ligands"] = _insert(engine, unwanted_ligands, _unwanted_rows())

    if manifest.is_done("ccd"):
        components, descriptors = _ccd_rows(release_dir / ccd.CCD_FILE)
        counts["ccd_components"] = _insert(engine, ccd_components, components)
        counts["ccd_descriptors"] = _insert(engine, ccd_descriptors, descriptors)
    else:
        logger.warning("CCD not downloaded; skipping ccd tables")

    if manifest.is_done("seqres"):
        records = (
            {**r, "source": "pdb_seqres"}
            for r in seqres.iter_seqres(release_dir / seqres.SEQRES_FILE)
        )
        counts["seqres"] = _insert(engine, seqres_table, records)
    else:
        logger.warning("SEQRES not downloaded; skipping seqres table")

    if manifest.items.get("ligands", {}).get("status") in {"complete", "partial"}:
        counts.update(_insert_ligand_tables(engine, release_dir))
        with engine.begin() as conn:
            filled = conn.execute(text(FILL_SEQRES)).rowcount
            rcsb_chain_sequences.drop(conn)
        counts.pop("rcsb_chain_sequences", None)
        counts["seqres"] = counts.get("seqres", 0) + filled
        counts["seqres_filled_from_rcsb"] = filled
        logger.info("Added %d chains missing from pdb_seqres.txt", filled)
    else:
        logger.warning("Ligand data not (fully) downloaded; skipping ligand tables")

    sifts_release = None
    if manifest.is_done("sifts"):
        path = release_dir / sifts.SIFTS_FILE
        sifts_release = sifts.read_release(path)
        counts["sifts_chain_uniprot"] = _insert(engine, sifts_chain_uniprot, sifts.iter_sifts(path))
    else:
        logger.warning("SIFTS not downloaded; sifts_chain_uniprot stays empty")

    with engine.begin() as conn:
        for name, (table, columns) in INDEXES.items():
            conn.execute(text(f"CREATE INDEX {name} ON {table} ({columns})"))
        conn.execute(text(ENTRY_LIGAND_COUNTS_VIEW))
    with engine.begin() as conn:
        # Fresh planner statistics (also for validating the foreign keys);
        # autovacuum would only get to them later.
        for table in inspect(conn).get_table_names():
            conn.execute(text(f"ANALYZE {quote_ident(table)}"))
    info = [
        {"key": "release", "value": release_dir.name},
        {"key": "loaded_at", "value": utc_now()},
        {"key": "code_version", "value": __version__},
        {"key": "sifts_release", "value": sifts_release},
    ]
    if engine.dialect.name == "postgresql":
        unvalidated = _add_foreign_keys(engine)
        info.append({"key": "unvalidated_foreign_keys", "value": ",".join(unvalidated)})
    with engine.begin() as conn:
        conn.execute(load_info.insert(), info)
    return counts


def _load_postgres(
    release_dir: Path, manifest: Manifest, database_url: str, schema: str
) -> dict[str, int]:
    """Build ``schema`` via a loading schema and swap it in atomically."""
    loading = f"{schema}_loading"
    admin = make_engine(database_url)
    try:
        with admin.begin() as conn:
            conn.execute(text(f"DROP SCHEMA IF EXISTS {quote_ident(loading)} CASCADE"))
            conn.execute(text(f"CREATE SCHEMA {quote_ident(loading)}"))
        engine = make_engine(database_url, search_path=loading)
        try:
            counts = _build(engine, release_dir, manifest)
        finally:
            engine.dispose()
        with admin.begin() as conn:
            conn.execute(text(f"DROP SCHEMA IF EXISTS {quote_ident(schema)} CASCADE"))
            conn.execute(
                text(f"ALTER SCHEMA {quote_ident(loading)} RENAME TO {quote_ident(schema)}")
            )
    finally:
        admin.dispose()
    return counts


def load_pdb(
    release_dir: Path, *, database_url: str | None = None, schema: str = PDB_STAGING_SCHEMA
) -> tuple[str, dict[str, int]]:
    """Build the PDB tables for ``release_dir``. Returns (database location, row counts).

    With a PostgreSQL ``database_url`` the tables go into ``schema``; with any
    other URL they are replaced in that database; without one, ``pdb.sqlite`` is
    built in the release directory.
    """
    manifest = Manifest.load_or_create(release_dir, source="pdb", release=release_dir.name)
    if database_url and is_postgres(database_url):
        counts = _load_postgres(release_dir, manifest, database_url, schema)
        location = f"{redact(database_url)} (schema {schema})"
        manifest.record(
            "postgres",
            status="complete",
            database=redact(database_url),
            schema=schema,
            table_counts=counts,
        )
        return location, counts
    if database_url:
        engine = create_engine(database_url)
        try:
            counts = _build(engine, release_dir, manifest)
        finally:
            engine.dispose()
        return redact(database_url), counts

    final = release_dir / DATABASE_FILE
    tmp = release_dir / (DATABASE_FILE + ".building")
    tmp.unlink(missing_ok=True)
    engine = create_engine(f"sqlite:///{tmp}")
    _sqlite_fast_pragmas(engine)
    try:
        counts = _build(engine, release_dir, manifest)
    finally:
        engine.dispose()
    os.replace(tmp, final)
    manifest.record("database", status="complete", file=final.name, table_counts=counts)
    return str(final), counts
