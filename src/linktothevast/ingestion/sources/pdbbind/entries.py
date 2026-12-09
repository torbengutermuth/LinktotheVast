"""PDBbind activities in the activity build (decision D17).

``build activity`` rebuilds all activity tables in one transaction and its
keys are only stable within a build, so PDBbind can't be appended later: it is
staged next to ChEMBL and filled in the same transaction
(:func:`linktothevast.ingestion.sources.chembl_entries.build_activity`).
Everything here is SQL in the ``linker`` database, over ``pdbbind_staging``
(:mod:`.load`) and ``pdb_staging``.

Rules (D17):

- **Ligand:** the CCD component PDBbind names, standardized from the CCD's
  SMILES exactly as the structure side does. An obsolete code is replaced by
  its ``replaced_by`` code once. PDBbind molecules are their own molecules
  (source ``pdbbind``, source ID ``pdbbind:<comp_id>``), never merged with a
  ChEMBL compound of the same InChIKey.
- **Target:** the distinct protein SEQRES sequences of the PDB entry, the
  structure side's target rule (``pdb/entries.py``). Entries with the same set
  share one target, named after the most frequent PDBbind protein name;
  ``target_type`` is ``SINGLE PROTEIN`` for one sequence, ``PROTEIN COMPLEX``
  for several (all chains are present together). Sequences are shared with
  ChEMBL's in ``activity_sequences``.
- **Activity:** one entry per PDB code, with the measurement as loaded
  (published and standardized the ChEMBL way) and PDBbind's note as
  ``activity_comment``. Fields PDBbind has no value for stay NULL (assay,
  document, ChEMBL IDs, organism, accession).
- **Left out, with a reason** (``DATA_DIR/builds/activity/pdbbind_skipped.csv``):
  the parse reasons of ``pdbbind_staging`` (peptides, several codes, ...),
  codes not in the CCD, obsolete codes without a replacement, no CCD SMILES,
  PDB entries not in ``pdb_staging``, molecules that don't standardize or have
  no linkable part (D12), entries without a protein sequence. Entries whose
  ligand isn't among the PDB entry's ligand instances are kept and listed in
  ``pdbbind_ligand_not_in_entry.csv``.
- **Sample (D14):** a PDBbind row is in the sample if its CCD component's
  InChIKey is (the structure side's condition), or its PDB entry is a sample
  extra, so it is always in the sample together with its own complex.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from sqlalchemy import Connection, text

from linktothevast.db.engine import CORE_SCHEMA, PDB_STAGING_SCHEMA, PDBBIND_STAGING_SCHEMA
from linktothevast.ingestion.base import atomic_write_text
from linktothevast.ingestion.entries import (
    SOURCE_SEPARATOR,
    SampleExtras,
    csv_text,
    sample_condition,
)
from linktothevast.ingestion.sources.pdb.entries import PROTEIN_SEQUENCES, SEQUENCE_SETS
from linktothevast.molecules.registration import SMILES

logger = logging.getLogger(__name__)

SOURCE = "pdbbind"
SOURCE_PREFIX = SOURCE + SOURCE_SEPARATOR
C, S, P = CORE_SCHEMA, PDB_STAGING_SCHEMA, PDBBIND_STAGING_SCHEMA

# Skip reasons added by the build (the parse reasons are in pdbbind/index.py).
NOT_IN_CCD = "not_in_ccd"
OBSOLETE_CODE = "obsolete_code"
NO_CCD_SMILES = "no_ccd_smiles"
ENTRY_NOT_IN_PDB = "entry_not_in_pdb"
NOT_STANDARDIZED = "not_standardized"
NO_LINKABLE_PART = "no_linkable_part"
NO_PROTEIN_SEQUENCE = "no_protein_sequence"


#: ChEMBL's target types for a PDBbind target (D17): all of its chains are present together.
SINGLE_PROTEIN, PROTEIN_COMPLEX = "SINGLE PROTEIN", "PROTEIN COMPLEX"


def target_type(n_sequences: int) -> str:
    """The target type of a PDBbind target with ``n_sequences`` distinct sequences."""
    return SINGLE_PROTEIN if n_sequences == 1 else PROTEIN_COMPLEX


def pdbbind_loaded(conn: Connection) -> bool:
    return conn.execute(text(f"SELECT to_regclass('{P}.affinities')")).scalar() is not None


#: The measurement in ChEMBL's ``activities`` fields, as loaded (``pdbbind/load.py``);
#: PDBbind's note becomes ``activity_comment``.
MEASUREMENT_COLUMNS = (
    "type", "relation", "value", "units", "standard_type", "standard_relation",
    "standard_value", "standard_units", "standard_flag", "pchembl_value", "uo_units",
    "qudt_units", "bao_endpoint", "note",
)  # fmt: skip
MEASUREMENT = ", ".join(f"a.{c}" for c in MEASUREMENT_COLUMNS)

#: Every data line, its ligand resolved in the CCD, and why it can't be used (if so).
AFFINITIES = f"""
CREATE TEMP TABLE tmp_pdbbind AS
WITH resolved AS (
    SELECT a.line_number, a.pdb_id, a.ligand_name, a.comp_id AS named_comp_id,
           a.skip_reason, {MEASUREMENT}, c.comp_id AS ccd_comp_id,
           CASE WHEN c.release_status = 'OBS' THEN r.comp_id ELSE c.comp_id END AS comp_id
    FROM {P}.affinities a
    LEFT JOIN {S}.ccd_components c ON c.comp_id = a.comp_id
    LEFT JOIN {S}.ccd_components r
           ON r.comp_id = c.replaced_by AND r.release_status IS DISTINCT FROM 'OBS'
)
SELECT x.line_number, x.pdb_id, x.ligand_name, x.named_comp_id, x.comp_id, k.smiles,
       {", ".join(f"x.{c}" for c in MEASUREMENT_COLUMNS)},
       CASE WHEN x.skip_reason IS NOT NULL THEN x.skip_reason
            WHEN x.ccd_comp_id IS NULL THEN '{NOT_IN_CCD}'
            WHEN x.comp_id IS NULL THEN '{OBSOLETE_CODE}'
            WHEN k.smiles IS NULL THEN '{NO_CCD_SMILES}'
            WHEN NOT EXISTS (SELECT 1 FROM {S}.entries e WHERE e.entry_id = x.pdb_id)
            THEN '{ENTRY_NOT_IN_PDB}'
       END AS skip_reason
FROM resolved x
LEFT JOIN {S}.ccd_components k ON k.comp_id = x.comp_id
/*SAMPLE*/
"""
SAMPLE_FILTER = """
WHERE (k.inchikey IS NOT NULL AND {condition}) OR x.pdb_id IN ({pdb_ids})
"""

SEQUENCES = "CREATE TEMP TABLE tmp_pdbbind_sequences AS " + PROTEIN_SEQUENCES.format(
    entries="SELECT pdb_id FROM tmp_pdbbind WHERE skip_reason IS NULL"
)
SETS = "CREATE TEMP TABLE tmp_pdbbind_sets AS " + SEQUENCE_SETS.format(
    sequences="tmp_pdbbind_sequences"
)
#: One target per sequence set, numbered after ChEMBL's targets.
TARGETS = f"""
CREATE TEMP TABLE tmp_pdbbind_targets AS
SELECT (SELECT COALESCE(max(activity_target_id), 0) FROM tmp_targets)
           + row_number() OVER (ORDER BY t.sequence_set_md5) AS activity_target_id,
       t.sequence_set_md5, t.n_sequences, t.entry_id, t.name
FROM (
    SELECT st.sequence_set_md5, min(st.n_sequences) AS n_sequences,
           min(st.entry_id) AS entry_id,
           mode() WITHIN GROUP (ORDER BY n.protein_name) AS name
    FROM tmp_pdbbind_sets st
    LEFT JOIN {P}.protein_names n ON n.pdb_id = st.entry_id
    GROUP BY st.sequence_set_md5
) t
"""
STAGE_TARGETS = [
    f"""
    INSERT INTO tmp_targets
        (activity_target_id, source, sequence_set_md5, target_type, n_sequences, name)
    SELECT activity_target_id, '{SOURCE}', sequence_set_md5,
           CASE WHEN n_sequences = 1 THEN '{SINGLE_PROTEIN}' ELSE '{PROTEIN_COMPLEX}' END,
           n_sequences, name
    FROM tmp_pdbbind_targets
    """,
    # One representative entry per target is enough to list its sequences.
    """
    INSERT INTO tmp_target_sequences
        (activity_target_id, sequence_md5, sequence, component_id, accession, is_variant)
    SELECT t.activity_target_id, s.sequence_md5, s.sequence, NULL, NULL, false
    FROM tmp_pdbbind_targets t JOIN tmp_pdbbind_sequences s ON s.entry_id = t.entry_id
    """,
    """
    CREATE TEMP TABLE tmp_pdbbind_entry_targets AS
    SELECT st.entry_id, t.activity_target_id
    FROM tmp_pdbbind_sets st JOIN tmp_pdbbind_targets t USING (sequence_set_md5)
    """,
]

KEPT_DDL = """
CREATE TEMP TABLE tmp_pdbbind_kept (
    line_number integer, pdb_id text, comp_id text, activity_molecule_id bigint,
    activity_target_id bigint
)
"""
#: Usable lines with a stored molecule and a target (after the molecules are inserted).
KEPT = f"""
INSERT INTO tmp_pdbbind_kept
SELECT p.line_number, p.pdb_id, p.comp_id, m.activity_molecule_id, et.activity_target_id
FROM tmp_pdbbind p
JOIN tmp_standardized std ON std.source_id = '{SOURCE_PREFIX}' || p.comp_id
JOIN {C}.activity_molecules m
  ON m.registration_hash = std.registration_hash AND m.source = '{SOURCE}'
JOIN tmp_pdbbind_entry_targets et ON et.entry_id = p.pdb_id
WHERE p.skip_reason IS NULL
"""

#: After ChEMBL's rows, numbered after them.
FILL = [
    f"""
    INSERT INTO {C}.activity_molecule_sources
        (activity_molecule_source_id, source, comp_id, activity_molecule_id)
    SELECT (SELECT COALESCE(max(activity_molecule_source_id), 0)
            FROM {C}.activity_molecule_sources)
               + row_number() OVER (ORDER BY t.source_id),
           '{SOURCE}', split_part(t.source_id, '{SOURCE_SEPARATOR}', 2), m.activity_molecule_id
    FROM tmp_standardized t
    JOIN {C}.activity_molecules m
      ON m.registration_hash = t.registration_hash AND m.source = t.source
    WHERE t.source = '{SOURCE}'
    """,
    f"""
    INSERT INTO {C}.activity_entries
        (activity_entry_id, source, pdbbind_pdb_id, activity_molecule_id, activity_target_id)
    SELECT (SELECT COALESCE(max(activity_entry_id), 0) FROM {C}.activity_entries)
               + row_number() OVER (ORDER BY k.pdb_id),
           '{SOURCE}', k.pdb_id, k.activity_molecule_id, k.activity_target_id
    FROM tmp_pdbbind_kept k
    """,
    f"""
    INSERT INTO {C}.activity_entry_details
        (activity_entry_id, comp_id, type, relation, value, units, standard_type,
         standard_relation, standard_value, standard_units, standard_flag, pchembl_value,
         uo_units, qudt_units, bao_endpoint, activity_comment)
    SELECT e.activity_entry_id, k.comp_id, {MEASUREMENT}
    FROM {C}.activity_entries e
    JOIN tmp_pdbbind_kept k ON k.pdb_id = e.pdbbind_pdb_id
    JOIN tmp_pdbbind a ON a.line_number = k.line_number
    """,
]

SKIPPED_QUERY = f"""
SELECT p.pdb_id, p.ligand_name, p.comp_id,
       COALESCE(p.skip_reason,
                CASE WHEN std.inchikey IS NULL THEN '{NOT_STANDARDIZED}'
                     WHEN std.n_linkable_parts = 0 THEN '{NO_LINKABLE_PART}'
                     WHEN et.entry_id IS NULL THEN '{NO_PROTEIN_SEQUENCE}'
                END) AS reason,
       p.line_number
FROM tmp_pdbbind p
LEFT JOIN tmp_standardized std ON std.source_id = '{SOURCE_PREFIX}' || p.comp_id
LEFT JOIN tmp_pdbbind_entry_targets et ON et.entry_id = p.pdb_id
WHERE NOT EXISTS (SELECT 1 FROM tmp_pdbbind_kept k WHERE k.line_number = p.line_number)
ORDER BY 4, 1
"""
NOT_IN_ENTRY_QUERY = f"""
SELECT k.pdb_id, k.comp_id,
       (SELECT string_agg(DISTINCT l.comp_id, ' ' ORDER BY l.comp_id)
        FROM {S}.ligand_instances l WHERE l.entry_id = k.pdb_id) AS entry_ligands
FROM tmp_pdbbind_kept k
WHERE NOT EXISTS (
    SELECT 1 FROM {S}.ligand_instances l WHERE l.entry_id = k.pdb_id AND l.comp_id = k.comp_id)
ORDER BY 1
"""


@dataclass
class PdbbindStage:
    """What :func:`stage` found: the release and the molecules to standardize."""

    release: str | None = None
    #: ``(source_id, label, kind, smiles)`` records for ``standardize_into_temp``.
    records: list[tuple[str, str, str, str]] = field(default_factory=list)
    n_lines: int = 0


def _sample_filter(sample: int | None, extras: SampleExtras) -> str:
    if not sample:
        return ""
    return SAMPLE_FILTER.format(
        condition=sample_condition("k.inchikey", sample),
        pdb_ids=SampleExtras.sql_list(extras.pdb_ids),
    )


def stage(conn: Connection, *, sample: int | None, extras: SampleExtras) -> PdbbindStage:
    """Stage the PDBbind rows and targets; call after ChEMBL's targets are in ``tmp_targets``.

    Adds PDBbind's targets to ``tmp_targets`` / ``tmp_target_sequences`` (numbered
    after ChEMBL's) and returns the molecules to standardize with ChEMBL's.
    """
    result = PdbbindStage()
    # The version of the data file (2020, 2020R1), else the release directory's name.
    result.release = conn.execute(
        text(
            f"SELECT value FROM {P}.load_info WHERE key IN ('version', 'release') "
            "AND value <> '' ORDER BY key = 'version' DESC LIMIT 1"
        )
    ).scalar()
    conn.execute(text(AFFINITIES.replace("/*SAMPLE*/", _sample_filter(sample, extras))))
    conn.execute(text("ANALYZE tmp_pdbbind"))
    for statement in (SEQUENCES, SETS, TARGETS):
        conn.execute(text(statement))
    for statement in STAGE_TARGETS:
        conn.execute(text(statement))
    result.n_lines = conn.execute(text("SELECT COUNT(*) FROM tmp_pdbbind")).scalar_one()
    rows = conn.execute(
        text(
            "SELECT DISTINCT comp_id, smiles FROM tmp_pdbbind "
            "WHERE skip_reason IS NULL ORDER BY comp_id"
        )
    ).all()
    result.records = [
        (SOURCE_PREFIX + comp_id, comp_id, SMILES, smiles) for comp_id, smiles in rows
    ]
    conn.execute(text(KEPT_DDL))
    conn.commit()
    logger.info(
        "Staged %d PDBbind lines (release %s), %d ligands",
        result.n_lines,
        result.release,
        len(result.records),
    )
    return result


EMPTY_DDL = [
    """
    CREATE TEMP TABLE tmp_pdbbind (
        line_number integer, pdb_id text, ligand_name text, named_comp_id text, comp_id text,
        smiles text, type text, relation text, value numeric, units text, standard_type text,
        standard_relation text, standard_value numeric, standard_units text,
        standard_flag smallint, pchembl_value numeric, uo_units text, qudt_units text,
        bao_endpoint text, note text, skip_reason text
    )
    """,
    "CREATE TEMP TABLE tmp_pdbbind_entry_targets (entry_id text, activity_target_id bigint)",
    KEPT_DDL,
]


def create_empty(conn: Connection) -> None:
    """Without PDBbind: the (empty) tables the activity build's SQL refers to."""
    for statement in EMPTY_DDL:
        conn.execute(text(statement))


def reports(conn: Connection, report_dir: Path) -> tuple[dict[str, int], dict[str, Path]]:
    """Write the skipped and not-in-entry reports; return (counts, report paths)."""
    skipped = conn.execute(text(SKIPPED_QUERY)).all()
    not_in_entry = conn.execute(text(NOT_IN_ENTRY_QUERY)).all()
    report_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "pdbbind_skipped": report_dir / "pdbbind_skipped.csv",
        "pdbbind_ligand_not_in_entry": report_dir / "pdbbind_ligand_not_in_entry.csv",
    }
    atomic_write_text(
        paths["pdbbind_skipped"],
        csv_text(
            ("pdb_id", "ligand_name", "comp_id", "reason", "line_number"),
            (tuple(r) for r in skipped),
        ),
    )
    atomic_write_text(
        paths["pdbbind_ligand_not_in_entry"],
        csv_text(("pdb_id", "comp_id", "entry_ligands"), (tuple(r) for r in not_in_entry)),
    )
    counts: dict[str, int] = {}
    for row in skipped:
        key = f"pdbbind_skipped_{row.reason or 'other'}"
        counts[key] = counts.get(key, 0) + 1
    counts["pdbbind_ligand_not_in_entry"] = len(not_in_entry)
    return counts, paths
