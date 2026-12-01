"""Build queryable tables from a downloaded PDB release.

By default the tables go into ``DATA_DIR/pdb/<release>/pdb.sqlite``. The
database is built in a temporary file and renamed when finished, so an
interrupted load never leaves a half-built database behind. Any other
SQLAlchemy URL (for example PostgreSQL) can be given instead; existing tables
are then replaced.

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
- view ``entry_ligand_counts``: how often each component occurs per entry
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
    Engine,
    Float,
    Integer,
    MetaData,
    String,
    Table,
    Text,
    create_engine,
    event,
    text,
)

from bioactivity_linker.ingestion.base import Manifest
from bioactivity_linker.ingestion.sources.pdb import ccd, ligands, seqres

logger = logging.getLogger(__name__)

DATABASE_FILE = "pdb.sqlite"
CHUNK = 20_000

metadata = MetaData()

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
ccd_descriptors = Table(
    "ccd_descriptors",
    metadata,
    Column("comp_id", String(5), nullable=False),
    Column("type", Text),
    Column("program", Text),
    Column("program_version", Text),
    Column("descriptor", Text),
)
seqres_table = Table(
    "seqres",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("auth_asym_id", String(4)),
    Column("mol_type", Text),
    Column("length", Integer),
    Column("description", Text),
    Column("sequence", Text),
    Column("source", Text),
)
#: Per-chain SEQRES sequences from RCSB, used to fill chains missing from pdb_seqres.txt.
#: Dropped after the fill.
rcsb_chain_sequences = Table(
    "rcsb_chain_sequences",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("auth_asym_id", String(4)),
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
polymer_chains = Table(
    "polymer_chains",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("entity_id", Text),
    Column("asym_id", String(4)),
    Column("auth_asym_id", String(4)),
    Column("polymer_type", Text),
    Column("taxonomy_ids", Text),
    Column("organisms", Text),
)
ligand_instances = Table(
    "ligand_instances",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("entity_id", Text),
    Column("asym_id", String(4)),
    Column("auth_asym_id", String(4)),
    Column("auth_seq_id", Text),
    Column("resid_chain", Text),
    Column("comp_id", String(5)),
    Column("prd_id", Text),
    Column("is_subject_of_investigation", Boolean),
    Column("is_covalent_to_polymer", Boolean),
    Column("covalent_partner_asym_ids", Text),
    Column("n_neighbor_residues", Integer),
)
ligand_chain_contacts = Table(
    "ligand_chain_contacts",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("ligand_asym_id", String(4)),
    Column("target_asym_id", String(4)),
    Column("target_auth_asym_id", String(4)),
    Column("target_kind", Text),
    Column("target_entity_id", Text),
    Column("min_distance", Float),
    Column("n_residues", Integer),
)
ligand_neighbor_residues = Table(
    "ligand_neighbor_residues",
    metadata,
    Column("entry_id", String(12), nullable=False),
    Column("ligand_asym_id", String(4)),
    Column("target_asym_id", String(4)),
    Column("target_entity_id", Text),
    Column("target_auth_seq_id", Integer),
    Column("target_seq_id", Integer),
    Column("target_comp_id", String(5)),
    Column("ligand_atom_id", Text),
    Column("target_atom_id", Text),
    Column("distance", Float),
    Column("target_is_bound", Text),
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

#: Created after loading, which is much faster than maintaining them during inserts.
INDEXES = {
    "ix_ccd_descriptors_comp": ("ccd_descriptors", "comp_id"),
    "ix_ccd_components_inchikey": ("ccd_components", "inchikey"),
    "ix_polymer_chains_entry": ("polymer_chains", "entry_id, asym_id"),
    "ix_ligand_instances_entry": ("ligand_instances", "entry_id, asym_id"),
    "ix_ligand_instances_comp": ("ligand_instances", "comp_id"),
    "ix_contacts_ligand": ("ligand_chain_contacts", "entry_id, ligand_asym_id"),
    "ix_neighbors_ligand": ("ligand_neighbor_residues", "entry_id, ligand_asym_id"),
}

SEQRES_INDEX = "CREATE INDEX ix_seqres_entry ON seqres (entry_id, auth_asym_id)"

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


def _insert(engine: Engine, table: Table, rows: Iterable[dict[str, Any]]) -> int:
    count = 0
    with engine.begin() as conn:
        for chunk in _chunks(rows):
            conn.execute(table.insert(), chunk)
            count += len(chunk)
    logger.info("Loaded %d rows into %s", count, table.name)
    return count


def _unwanted_rows() -> Iterator[dict[str, Any]]:
    path = files("bioactivity_linker").joinpath("resources/unwanted_ligands.csv")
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
                conn.execute(by_name[name].insert(), buffers[name])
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


def _build(engine: Engine, release_dir: Path, manifest: Manifest) -> dict[str, int]:
    with engine.begin() as conn:
        conn.execute(text("DROP VIEW IF EXISTS entry_ligand_counts"))
    metadata.drop_all(engine)
    metadata.create_all(engine)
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
    with engine.begin() as conn:
        conn.execute(text(SEQRES_INDEX))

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

    with engine.begin() as conn:
        for name, (table, columns) in INDEXES.items():
            conn.execute(text(f"CREATE INDEX {name} ON {table} ({columns})"))
        conn.execute(text(ENTRY_LIGAND_COUNTS_VIEW))
    return counts


def load_pdb(release_dir: Path, *, database_url: str | None = None) -> tuple[str, dict[str, int]]:
    """Build the PDB tables for ``release_dir``. Returns (database location, row counts)."""
    manifest = Manifest.load_or_create(release_dir, source="pdb", release=release_dir.name)
    if database_url:
        engine = create_engine(database_url)
        try:
            counts = _build(engine, release_dir, manifest)
        finally:
            engine.dispose()
        return database_url, counts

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
