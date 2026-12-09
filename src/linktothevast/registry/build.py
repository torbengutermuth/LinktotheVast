"""Fill schema ``registry`` with the registered molecules of a (sample) database.

An experiment next to the core builds (2026-12-09), so it changes nothing in ``core`` or
``derived`` and needs no migration. Its inputs are the source molecules of the current
core build (``core.*_molecule_sources``), read again from the sources as SMILES:

- structure side: the CCD component's SMILES (``pdb_staging.ccd_components``);
- ChEMBL: ``compound_structures.canonical_smiles`` with ``molecule_dictionary.chirality``
  (and the molfile's chiral flag, kept for comparison only), from ``chembl_<v>``;
- BindingDB: the monomer's most frequent SMILES among its non-ChEMBL rows;
- PDBbind: the CCD SMILES of its (resolved) ligand code.

So the registry covers exactly the molecules the comparison with
``derived.molecule_links`` needs. Each one is registered in worker processes
(:func:`linktothevast.molecules.registration.register_record`), then written in one
transaction:

- lwreg's tables, as lwreg's ``initdb`` creates them on PostgreSQL: ``registration_metadata``,
  ``hashes`` (``molregno`` serial, unique ``fullhash`` and the layers), ``orig_data`` and
  ``molblocks``. Mixtures, parts and scaffolds are all registered structures. Rows are only
  added (``ON CONFLICT (fullhash) DO NOTHING``), so a ``molregno`` stays the same across runs.
- our relations, replaced on every run: ``source_molecules`` (source molecule ->
  registered whole molecule), ``mixture_parts`` (with the D12 flags),
  ``part_stereoisomers``, ``scaffolds`` (part and entry scaffolds), ``structure_properties``.

lwreg's ``query`` standardizes its input with its own configured chain, so querying this
registry through lwreg needs :func:`registration.register_molecule`'s chain; the tables
can be read with SQL or lwreg's ``retrieve`` directly.
"""

from __future__ import annotations

import logging
import multiprocessing
import time
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field

import rdkit
from sqlalchemy import Connection, text

from linktothevast.db.engine import make_engine, with_database
from linktothevast.ingestion.base import utc_now
from linktothevast.ingestion.entries import copy_rows, default_workers, exclusion_rows
from linktothevast.molecules import registration as reg
from linktothevast.molecules.registration import quiet_rdkit
from linktothevast.molecules.representations import DEFAULT_MAX_TAUTOMERS, set_max_tautomers

logger = logging.getLogger(__name__)

SCHEMA = "registry"
R = SCHEMA
CHUNKSIZE = 50


class RegistryError(RuntimeError):
    """The registry cannot be (re)filled as asked."""


# --------------------------------------------------------------------------- schema

#: lwreg's initdb on PostgreSQL (lwreg 0.2.0, utils._initdb), in schema ``registry``.
LWREG_DDL = [
    f"CREATE SCHEMA IF NOT EXISTS {R}",
    f"CREATE TABLE IF NOT EXISTS {R}.registration_metadata (key text, value text)",
    f"""CREATE TABLE IF NOT EXISTS {R}.hashes (molregno serial primary key, fullhash text unique,
        formula text, canonical_smiles text, no_stereo_smiles text,
        tautomer_hash text, no_stereo_tautomer_hash text, "escape" text, sgroup_data text,
        rdkitVersion text)""",
    f"CREATE INDEX IF NOT EXISTS registry_hashes_fullhash_idx ON {R}.hashes USING hash(fullhash)",
    f"""CREATE TABLE IF NOT EXISTS {R}.orig_data (molregno integer unique not null
        references {R}.hashes (molregno), data text, datatype text,
        timestamp TIMESTAMP default now())""",
    f"""CREATE TABLE IF NOT EXISTS {R}.molblocks (molregno integer unique not null
        references {R}.hashes (molregno), molblock text, standardization text)""",
]

#: Our tables next to lwreg's.
OWN_DDL = [
    f"""CREATE TABLE IF NOT EXISTS {R}.structure_properties (
        molregno integer PRIMARY KEY REFERENCES {R}.hashes (molregno),
        smiles text, n_heavy_atoms integer, is_organic boolean,
        n_stereoisomers integer, stereo_capped boolean,
        -- Parts: the canonical tautomer's stereo-free SMILES and tautomer hash, also when
        -- the drawn form is registered (its tautomer lost stereo); else the layers'.
        skeleton_smiles text, skeleton_tautomer_hash text, registered_drawn_form boolean)""",
    f"""CREATE TABLE IF NOT EXISTS {R}.source_molecules (
        side text NOT NULL, source text NOT NULL, source_id text NOT NULL, label text,
        kind text, input text, molregno integer REFERENCES {R}.hashes (molregno),
        inchi text, inchikey text, n_fragments integer,
        chembl_chirality integer, chembl_chiral_flag integer, error text,
        PRIMARY KEY (side, source_id))""",
    f"""CREATE TABLE IF NOT EXISTS {R}.mixture_parts (
        mixture_molregno integer NOT NULL REFERENCES {R}.hashes (molregno),
        part_molregno integer NOT NULL REFERENCES {R}.hashes (molregno),
        part_index integer NOT NULL, n_copies integer NOT NULL,
        inchi text, inchikey text, is_organic boolean NOT NULL,
        on_list boolean NOT NULL DEFAULT false,
        is_counterion boolean NOT NULL DEFAULT false,
        is_unwanted boolean NOT NULL DEFAULT false,
        is_linkable boolean NOT NULL DEFAULT false,
        excluded_as text,
        PRIMARY KEY (mixture_molregno, part_molregno))""",
    f"""CREATE TABLE IF NOT EXISTS {R}.part_stereoisomers (
        molregno integer NOT NULL REFERENCES {R}.hashes (molregno),
        stereo_smiles text NOT NULL, PRIMARY KEY (molregno, stereo_smiles))""",
    f"""CREATE TABLE IF NOT EXISTS {R}.scaffolds (
        molregno integer NOT NULL REFERENCES {R}.hashes (molregno),
        kind text NOT NULL CHECK (kind IN ('part', 'entry')),
        scaffold_molregno integer NOT NULL REFERENCES {R}.hashes (molregno),
        PRIMARY KEY (molregno, kind))""",
    f"CREATE TABLE IF NOT EXISTS {R}.run_info (key text PRIMARY KEY, value text)",
    f"CREATE INDEX IF NOT EXISTS registry_parts_part_idx ON {R}.mixture_parts (part_molregno)",
    f"CREATE INDEX IF NOT EXISTS registry_sources_molregno_idx ON {R}.source_molecules (molregno)",
    f"CREATE INDEX IF NOT EXISTS registry_hashes_taut_idx ON {R}.hashes USING hash(tautomer_hash)",
    f"""CREATE INDEX IF NOT EXISTS registry_hashes_nostereo_idx
        ON {R}.hashes USING hash(no_stereo_smiles)""",
]

#: Replaced on every run (derived from the current inputs).
RELATIONS = ("source_molecules", "mixture_parts", "part_stereoisomers", "scaffolds")


def metadata(database: str, max_tautomers: int) -> dict[str, str]:
    """lwreg's ``registration_metadata`` (its config keys) plus what changes our hashes."""
    return {
        "dbname": database,
        "dbtype": "postgresql",
        "standardization": reg.STANDARDIZATION,
        "removeHs": "1",
        "useTautomerHashv2": str(int(reg.TAUTOMER_HASH_V2)),
        "registerConformers": "0",
        "numConformerDigits": "3",
        "lwregSchema": SCHEMA,
        "rdkitVersion": rdkit.__version__,
        "maxTautomers": str(max_tautomers),
    }


#: Keys whose change makes stored hashes incomparable with new ones.
MUST_MATCH = ("standardization", "useTautomerHashv2", "rdkitVersion", "maxTautomers")


def create_schema(conn: Connection, meta: dict[str, str], *, replace: bool) -> None:
    """Create the tables; refuse (or with ``replace`` drop) a registry made differently."""
    exists = conn.execute(text(f"SELECT to_regclass('{R}.registration_metadata')")).scalar()
    if exists is not None:
        stored = dict(conn.execute(text(f"SELECT key, value FROM {R}.registration_metadata")).all())
        differs = {k: (stored.get(k), meta[k]) for k in MUST_MATCH if stored.get(k) != meta[k]}
        if differs and not replace:
            details = ", ".join(f"{k}: {old!r} -> {new!r}" for k, (old, new) in differs.items())
            raise RegistryError(
                f"Schema {SCHEMA} was registered differently ({details}); its hashes would not "
                "be comparable. Run again with --replace to start a new registry."
            )
        if replace:
            conn.execute(text(f"DROP SCHEMA {R} CASCADE"))
    for statement in LWREG_DDL + OWN_DDL:
        conn.execute(text(statement))
    if not conn.execute(text(f"SELECT COUNT(*) FROM {R}.registration_metadata")).scalar():
        conn.execute(
            text(f"INSERT INTO {R}.registration_metadata (key, value) VALUES (:k, :v)"),
            [{"k": k, "v": v} for k, v in meta.items()],
        )


# --------------------------------------------------------------------------- inputs

#: (side, source, source_id, label, kind, input, chirality, chiral flag) per source molecule.
STRUCTURE_INPUTS = f"""
SELECT 'structure', 'pdb', s.comp_id, s.comp_id, '{reg.SMILES}', c.smiles,
       NULL::integer, NULL::integer
FROM core.structure_molecule_sources s
LEFT JOIN pdb_staging.ccd_components c ON c.comp_id = s.comp_id
ORDER BY s.comp_id
"""
PDBBIND_INPUTS = f"""
SELECT 'activity', 'pdbbind', 'pdbbind:' || s.comp_id, s.comp_id, '{reg.SMILES}', c.smiles,
       NULL::integer, NULL::integer
FROM core.activity_molecule_sources s
LEFT JOIN pdb_staging.ccd_components c ON c.comp_id = s.comp_id
WHERE s.source = 'pdbbind'
ORDER BY s.comp_id
"""
#: As the BindingDB build: each monomer's most frequent SMILES among its usable rows.
BINDINGDB_INPUTS = f"""
SELECT DISTINCT ON (r.monomer_id) 'activity', 'bindingdb', 'bindingdb:' || r.monomer_id,
       r.monomer_id::text, '{reg.CXSMILES}', r.smiles, NULL::integer, NULL::integer
FROM bindingdb_staging.reactant_sets r
WHERE r.data_source IS DISTINCT FROM 'ChEMBL' AND r.skip_reason IS NULL
  AND r.smiles IS NOT NULL
  AND r.monomer_id IN (SELECT bindingdb_monomer_id FROM core.activity_molecule_sources
                       WHERE source = 'bindingdb')
GROUP BY r.monomer_id, r.smiles
ORDER BY r.monomer_id, COUNT(*) DESC, r.smiles
"""
CHEMBL_MOLREGNOS = """
SELECT DISTINCT chembl_molregno FROM core.activity_molecule_sources
WHERE source = 'chembl' AND chembl_molregno IS NOT NULL
"""
#: In chembl_<v>: canonical_smiles carries the molfile's structure; the chiral flag is read
#: from the molfile's counts line for comparison only.
CHEMBL_INPUTS = f"""
SELECT 'activity', 'chembl', cs.molregno::text, md.chembl_id, '{reg.CHEMBL_SMILES}',
       cs.canonical_smiles, md.chirality::integer,
       NULLIF(btrim(substring(split_part(cs.molfile, E'\\n', 4) from 13 for 3)), '')::integer
FROM compound_structures cs
JOIN molecule_dictionary md ON md.molregno = cs.molregno
WHERE cs.molregno = ANY(:molregnos)
ORDER BY cs.molregno
"""


def chembl_database(conn: Connection) -> str | None:
    """``chembl_<v>`` of the activity build (``build_info.chembl_version``, e.g. ChEMBL_37)."""
    version = conn.execute(
        text("SELECT value FROM core.build_info WHERE side = 'activity' AND key = 'chembl_version'")
    ).scalar()
    if not version:
        return None
    from linktothevast.ingestion.sources.chembl import database_name

    return database_name(version.rsplit("_", 1)[-1])


def build_value(conn: Connection, side: str, key: str) -> str | None:
    return conn.execute(
        text("SELECT value FROM core.build_info WHERE side = :s AND key = :k"),
        {"s": side, "k": key},
    ).scalar()


# --------------------------------------------------------------------------- registering


def _init_worker(max_tautomers: int) -> None:
    quiet_rdkit()
    set_max_tautomers(max_tautomers)


def _work(row: tuple) -> tuple[tuple, reg.Registration | None, str | None]:
    side, source, source_id, label, kind, value, chirality, flag = row
    _, result, error = reg.register_record((source_id, kind, value, chirality))
    return row, result, error


def register_all(
    rows: Iterable[tuple], *, workers: int, max_tautomers: int
) -> Iterator[tuple[tuple, reg.Registration | None, str | None]]:
    if workers <= 1:
        _init_worker(max_tautomers)
        yield from map(_work, rows)
        return
    context = multiprocessing.get_context("spawn")
    with context.Pool(workers, initializer=_init_worker, initargs=(max_tautomers,)) as pool:
        yield from pool.imap(_work, rows, chunksize=CHUNKSIZE)


@dataclass
class Collected:
    """Rows for the temp tables; structures deduplicated by full hash (first seen wins)."""

    structures: dict[str, list] = field(default_factory=dict)
    sources: list[tuple] = field(default_factory=list)
    parts: dict[tuple[str, str], tuple] = field(default_factory=dict)
    stereoisomers: dict[str, tuple[str, ...]] = field(default_factory=dict)
    scaffolds: dict[tuple[str, str], str] = field(default_factory=dict)

    def structure(self, item: reg.Registered, data: str | None, datatype: str) -> str:
        if item.fullhash not in self.structures:
            self.structures[item.fullhash] = [
                item.fullhash, *item.layers, item.molblock, data, datatype, item.smiles,
                item.n_heavy_atoms, item.is_organic, None, None,
                item.no_stereo_smiles, item.tautomer_hash, None, len(self.structures),
            ]  # fmt: skip
        return item.fullhash

    def add(self, row: tuple, result: reg.Registration | None, error: str | None) -> None:
        side, source, source_id, label, kind, value, chirality, flag = row
        if result is None:
            self.sources.append(
                (side, source, source_id, label, kind, value, None, None, None, None,
                 chirality, flag, error)
            )  # fmt: skip
            return
        whole = self.structure(result.molecule, value, kind)
        self.structures[whole][-2] = result.drawn_form
        self.sources.append(
            (side, source, source_id, label, kind, value, whole, result.inchi, result.inchikey,
             result.n_fragments, chirality, flag, None)
        )  # fmt: skip
        if result.scaffold is not None:
            self.scaffolds[(whole, "entry")] = self.structure(
                result.scaffold, result.scaffold.canonical_smiles, "scaffold"
            )
        for index, part in enumerate(result.parts, start=1):
            key = self.structure(part.structure, part.structure.canonical_smiles, "part")
            entry = self.structures[key]
            entry[-6:-1] = [
                len(part.stereoisomers) or None, part.stereo_capped,
                part.skeleton.no_stereo_smiles, part.skeleton.tautomer_hash, part.drawn_form,
            ]  # fmt: skip
            self.stereoisomers.setdefault(key, part.stereoisomers)
            self.parts.setdefault(
                (whole, key),
                (whole, key, index, part.n_copies, part.inchi, part.inchikey,
                 part.structure.is_organic),
            )  # fmt: skip
            if part.scaffold is not None:
                self.scaffolds[(key, "part")] = self.structure(
                    part.scaffold, part.scaffold.canonical_smiles, "scaffold"
                )


TEMP_DDL = [
    """CREATE TEMP TABLE tmp_reg_structures (
        fullhash text, formula text, canonical_smiles text, no_stereo_smiles text,
        tautomer_hash text, no_stereo_tautomer_hash text, escape text, sgroup_data text,
        molblock text, data text, datatype text, smiles text, n_heavy_atoms integer,
        is_organic boolean, n_stereoisomers integer, stereo_capped boolean,
        skeleton_smiles text, skeleton_tautomer_hash text, registered_drawn_form boolean,
        seq integer)""",
    """CREATE TEMP TABLE tmp_reg_sources (
        side text, source text, source_id text, label text, kind text, input text,
        fullhash text, inchi text, inchikey text, n_fragments integer,
        chembl_chirality integer, chembl_chiral_flag integer, error text)""",
    """CREATE TEMP TABLE tmp_reg_parts (
        mixture_hash text, part_hash text, part_index integer, n_copies integer,
        inchi text, inchikey text, is_organic boolean)""",
    "CREATE TEMP TABLE tmp_reg_stereo (part_hash text, stereo_smiles text)",
    "CREATE TEMP TABLE tmp_reg_scaffolds (fullhash text, kind text, scaffold_hash text)",
    "CREATE TEMP TABLE tmp_exclusions (kind text, key text, name text, PRIMARY KEY (kind, key))",
]

STRUCTURE_COLUMNS = (
    "fullhash", "formula", "canonical_smiles", "no_stereo_smiles", "tautomer_hash",
    "no_stereo_tautomer_hash", "escape", "sgroup_data", "molblock", "data", "datatype",
    "smiles", "n_heavy_atoms", "is_organic", "n_stereoisomers", "stereo_capped",
    "skeleton_smiles", "skeleton_tautomer_hash", "registered_drawn_form", "seq",
)  # fmt: skip
SOURCE_COLUMNS = (
    "side", "source", "source_id", "label", "kind", "input", "fullhash", "inchi", "inchikey",
    "n_fragments", "chembl_chirality", "chembl_chiral_flag", "error",
)  # fmt: skip

#: Register new structures (molregno stays for known ones), then replace the relations.
WRITE = [
    f"""INSERT INTO {R}.hashes (fullhash, formula, canonical_smiles, no_stereo_smiles,
            tautomer_hash, no_stereo_tautomer_hash, "escape", sgroup_data, rdkitversion)
        SELECT fullhash, formula, canonical_smiles, no_stereo_smiles, tautomer_hash,
               no_stereo_tautomer_hash, escape, sgroup_data, NULL
        FROM tmp_reg_structures ORDER BY seq
        ON CONFLICT (fullhash) DO NOTHING""",
    "CREATE TEMP TABLE tmp_reg_ids AS SELECT t.fullhash, h.molregno FROM tmp_reg_structures t "
    f"JOIN {R}.hashes h ON h.fullhash = t.fullhash",
    "ALTER TABLE tmp_reg_ids ADD PRIMARY KEY (fullhash)",
    f"""INSERT INTO {R}.orig_data (molregno, data, datatype)
        SELECT i.molregno, t.data, t.datatype
        FROM tmp_reg_structures t JOIN tmp_reg_ids i USING (fullhash)
        ON CONFLICT (molregno) DO NOTHING""",
    f"""INSERT INTO {R}.molblocks (molregno, molblock, standardization)
        SELECT i.molregno, t.molblock, NULL
        FROM tmp_reg_structures t JOIN tmp_reg_ids i USING (fullhash)
        ON CONFLICT (molregno) DO NOTHING""",
    f"""INSERT INTO {R}.structure_properties AS sp
            (molregno, smiles, n_heavy_atoms, is_organic, n_stereoisomers, stereo_capped,
             skeleton_smiles, skeleton_tautomer_hash, registered_drawn_form)
        SELECT i.molregno, t.smiles, t.n_heavy_atoms, t.is_organic, t.n_stereoisomers,
               t.stereo_capped, t.skeleton_smiles, t.skeleton_tautomer_hash,
               t.registered_drawn_form
        FROM tmp_reg_structures t JOIN tmp_reg_ids i USING (fullhash)
        ON CONFLICT (molregno) DO UPDATE SET
            smiles = EXCLUDED.smiles, n_heavy_atoms = EXCLUDED.n_heavy_atoms,
            is_organic = EXCLUDED.is_organic,
            n_stereoisomers = COALESCE(EXCLUDED.n_stereoisomers, sp.n_stereoisomers),
            stereo_capped = COALESCE(EXCLUDED.stereo_capped, sp.stereo_capped),
            skeleton_smiles = EXCLUDED.skeleton_smiles,
            skeleton_tautomer_hash = EXCLUDED.skeleton_tautomer_hash,
            registered_drawn_form = COALESCE(EXCLUDED.registered_drawn_form,
                                             sp.registered_drawn_form)""",
    f"TRUNCATE {', '.join(f'{R}.{t}' for t in RELATIONS)}",
    f"""INSERT INTO {R}.source_molecules
        SELECT s.side, s.source, s.source_id, s.label, s.kind, s.input, i.molregno, s.inchi,
               s.inchikey, s.n_fragments, s.chembl_chirality, s.chembl_chiral_flag, s.error
        FROM tmp_reg_sources s LEFT JOIN tmp_reg_ids i USING (fullhash)""",
    f"""INSERT INTO {R}.mixture_parts
            (mixture_molregno, part_molregno, part_index, n_copies, inchi, inchikey, is_organic)
        SELECT m.molregno, p.molregno, t.part_index, t.n_copies, t.inchi, t.inchikey, t.is_organic
        FROM tmp_reg_parts t
        JOIN tmp_reg_ids m ON m.fullhash = t.mixture_hash
        JOIN tmp_reg_ids p ON p.fullhash = t.part_hash""",
    f"""INSERT INTO {R}.part_stereoisomers (molregno, stereo_smiles)
        SELECT DISTINCT i.molregno, t.stereo_smiles
        FROM tmp_reg_stereo t JOIN tmp_reg_ids i ON i.fullhash = t.part_hash""",
    f"""INSERT INTO {R}.scaffolds (molregno, kind, scaffold_molregno)
        SELECT m.molregno, t.kind, s.molregno FROM tmp_reg_scaffolds t
        JOIN tmp_reg_ids m ON m.fullhash = t.fullhash
        JOIN tmp_reg_ids s ON s.fullhash = t.scaffold_hash""",
]

#: Decision D12 on the registered parts, as ``ingestion.entries.FLAG_PARTS`` does per build.
FLAG_PARTS = [
    f"""UPDATE {R}.mixture_parts p SET is_unwanted = true, excluded_as = e.name
        FROM tmp_exclusions e WHERE e.kind = 'unwanted' AND e.key = p.inchikey""",
    f"""UPDATE {R}.mixture_parts p SET on_list = true
        FROM tmp_exclusions e WHERE e.kind = 'counterion' AND e.key = left(p.inchikey, 14)""",
    f"""CREATE TEMP TABLE tmp_reg_flags AS
        SELECT mixture_molregno,
               COALESCE(bool_or(is_organic), false) AS has_organic,
               COALESCE(bool_or(is_organic AND inchikey IS NOT NULL AND NOT is_unwanted
                                AND NOT on_list), false) AS has_drug
        FROM {R}.mixture_parts GROUP BY mixture_molregno""",
    f"""UPDATE {R}.mixture_parts p
        SET is_counterion = p.on_list AND f.has_drug,
            excluded_as = CASE
                WHEN p.on_list AND f.has_drug AND NOT p.is_unwanted
                THEN (SELECT e.name FROM tmp_exclusions e
                      WHERE e.kind = 'counterion' AND e.key = left(p.inchikey, 14))
                ELSE p.excluded_as END,
            is_linkable = p.inchikey IS NOT NULL AND NOT p.is_unwanted
                AND NOT (p.on_list AND f.has_drug) AND (p.is_organic OR NOT f.has_organic)
        FROM tmp_reg_flags f WHERE f.mixture_molregno = p.mixture_molregno""",
]


@dataclass
class RegistryResult:
    sample: str
    counts: dict[str, int] = field(default_factory=dict)
    seconds: dict[str, float] = field(default_factory=dict)
    errors: int = 0


def build_registry(
    database_url: str,
    chembl_server_url: str,
    *,
    workers: int | None = None,
    replace: bool = False,
    allow_full: bool = False,
) -> RegistryResult:
    """Register every source molecule of the current core build into schema ``registry``."""
    workers = workers or default_workers()
    engine = make_engine(database_url)
    started = time.monotonic()
    try:
        with engine.connect() as conn:
            sample = build_value(conn, "activity", "sample") or "?"
            if sample == "full" and not allow_full:
                raise RegistryError(
                    "This database holds the full build; the registry is an experiment for the "
                    "sample (D14). Use the sample database, or --allow-full."
                )
            max_tautomers = int(
                build_value(conn, "activity", "max_tautomers") or DEFAULT_MAX_TAUTOMERS
            )
            database = conn.execute(text("SELECT current_database()")).scalar_one()
            create_schema(conn, metadata(database, max_tautomers), replace=replace)
            conn.commit()

            rows = conn.execute(text(STRUCTURE_INPUTS)).all()
            rows += conn.execute(text(PDBBIND_INPUTS)).all()
            if conn.execute(text("SELECT to_regclass('bindingdb_staging.reactant_sets')")).scalar():
                rows += conn.execute(text(BINDINGDB_INPUTS)).all()
            molregnos = [r[0] for r in conn.execute(text(CHEMBL_MOLREGNOS)).all()]
            chembl_db = chembl_database(conn)
            if molregnos:
                if chembl_db is None:
                    raise RegistryError("core.build_info has no chembl_version")
                chembl = make_engine(with_database(chembl_server_url, chembl_db))
                try:
                    with chembl.connect() as source:
                        rows += source.execute(text(CHEMBL_INPUTS), {"molregnos": molregnos}).all()
                finally:
                    chembl.dispose()
            result = RegistryResult(sample)
            result.seconds["read inputs"] = time.monotonic() - started
            logger.info("Registering %d source molecules (%d workers)", len(rows), workers)

            step = time.monotonic()
            collected = Collected()
            for done, (row, registration, error) in enumerate(
                register_all(map(tuple, rows), workers=workers, max_tautomers=max_tautomers),
                start=1,
            ):
                collected.add(row, registration, error)
                result.errors += error is not None
                if done % 50_000 == 0:
                    logger.info("Registered %d of %d", done, len(rows))
            result.seconds["register"] = time.monotonic() - step

            step = time.monotonic()
            for statement in TEMP_DDL:
                conn.execute(text(statement))
            copy_rows(conn, "tmp_reg_structures", STRUCTURE_COLUMNS, collected.structures.values())
            copy_rows(conn, "tmp_reg_sources", SOURCE_COLUMNS, collected.sources)
            copy_rows(
                conn,
                "tmp_reg_parts",
                ("mixture_hash", "part_hash", "part_index", "n_copies", "inchi", "inchikey",
                 "is_organic"),
                collected.parts.values(),
            )  # fmt: skip
            copy_rows(
                conn,
                "tmp_reg_stereo",
                ("part_hash", "stereo_smiles"),
                ((h, s) for h, isomers in collected.stereoisomers.items() for s in isomers),
            )
            copy_rows(
                conn,
                "tmp_reg_scaffolds",
                ("fullhash", "kind", "scaffold_hash"),
                ((h, kind, s) for (h, kind), s in collected.scaffolds.items()),
            )
            copy_rows(conn, "tmp_exclusions", ("kind", "key", "name"), exclusion_rows(conn))
            conn.execute(text("ANALYZE tmp_reg_structures"))
            for statement in WRITE + FLAG_PARTS:
                conn.execute(text(statement))
            counts = {
                "source molecules": len(collected.sources),
                "registration errors": result.errors,
                "registered structures (all runs)": conn.execute(
                    text(f"SELECT COUNT(*) FROM {R}.hashes")
                ).scalar_one(),
                "structures of this run": len(collected.structures),
                "distinct whole molecules": conn.execute(
                    text(f"SELECT COUNT(DISTINCT molregno) FROM {R}.source_molecules")
                ).scalar_one(),
                "distinct parts": conn.execute(
                    text(f"SELECT COUNT(DISTINCT part_molregno) FROM {R}.mixture_parts")
                ).scalar_one(),
                "distinct scaffolds": conn.execute(
                    text(f"SELECT COUNT(DISTINCT scaffold_molregno) FROM {R}.scaffolds")
                ).scalar_one(),
            }
            result.counts = counts
            conn.execute(text(f"DELETE FROM {R}.run_info"))
            conn.execute(
                text(f"INSERT INTO {R}.run_info (key, value) VALUES (:k, :v)"),
                [
                    {"k": k, "v": str(v)}
                    for k, v in {
                        "run_at": utc_now(),
                        "sample": sample,
                        "workers": workers,
                        **counts,
                    }.items()
                ],
            )
            conn.commit()
            result.seconds["write"] = time.monotonic() - step
            for table in ("hashes", *RELATIONS, "structure_properties"):
                conn.execute(text(f"ANALYZE {R}.{table}"))
            conn.commit()
    finally:
        engine.dispose()
    return result
