"""BindingDB activities in the activity build (decision D18).

Like PDBbind (D17), BindingDB is staged next to ChEMBL and filled in the same
transaction (:func:`linktothevast.ingestion.sources.chembl_entries.build_activity`),
numbered after ChEMBL's and PDBbind's rows. Everything here is SQL in the
``linker`` database over ``bindingdb_staging`` (:mod:`.load`); the fill
statements only read temporary tables, so they also run (on empty tables)
when BindingDB isn't loaded.

Rules (D18):

- **Rows:** every reactant set whose curation source is not ``ChEMBL``
  (BindingDB's copy of ChEMBL is ChEMBL's own data, already in the build). A
  paper curated by both ChEMBL and BindingDB stays in both, told apart by
  ``source``.
- **Ligand:** the monomer's SMILES (ChemAxon CXSMILES, stereo read as
  absolute, ``|r|`` ignored, D18), standardized like everything else. A monomer written with
  several SMILES (539 in 202612) takes its most frequent one. BindingDB
  molecules are their own molecules (source ``bindingdb``, source ID
  ``bindingdb:<monomer_id>``), never merged with another source's.
- **Target:** one per (target name, set of distinct chain sequences): the
  chains as BindingDB gives them, upper-cased. ``target_type`` is ``SINGLE
  PROTEIN`` for one distinct sequence, ``PROTEIN COMPLEX`` for several (all
  chains are present together). ``mutation`` records the point mutations the
  name lists; BindingDB's sequence often does not carry them, so linking uses
  the sequences as given.
- **Activity:** one entry per (reactant set, parsed measurement), the
  measurement standardized the ChEMBL way (:mod:`.tsv`). Documents are
  BindingDB's curation sets (``BindingDB Entry DOI``) with the article DOI,
  PubMed ID, patent number, authors, and publication year.
- **Left out, with a reason** (``DATA_DIR/builds/activity/bindingdb_skipped.csv``):
  the parse reasons of ``bindingdb_staging`` (no SMILES, invalid sequence, no
  measurement), molecules that don't standardize or have no linkable part
  (D12). ChEMBL's rows are only counted.
- **Sample (D14):** a reactant set is in the sample if BindingDB's InChIKey of
  its ligand is (the other sources' condition), or the PDB entries BindingDB
  lists for the complex include a sample extra.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from sqlalchemy import Connection, text

from linktothevast.db.engine import BINDINGDB_STAGING_SCHEMA, CORE_SCHEMA
from linktothevast.ingestion.base import atomic_write_text
from linktothevast.ingestion.entries import (
    SOURCE_SEPARATOR,
    SampleExtras,
    csv_text,
    sample_condition,
)
from linktothevast.ingestion.sources.bindingdb.tsv import CHEMBL_SOURCE
from linktothevast.molecules.registration import CXSMILES

logger = logging.getLogger(__name__)

SOURCE = "bindingdb"
SOURCE_PREFIX = SOURCE + SOURCE_SEPARATOR
C, B = CORE_SCHEMA, BINDINGDB_STAGING_SCHEMA

# Skip reasons added by the build (the parse reasons are in bindingdb/tsv.py).
NOT_STANDARDIZED = "not_standardized"
NO_LINKABLE_PART = "no_linkable_part"

SINGLE_PROTEIN, PROTEIN_COMPLEX = "SINGLE PROTEIN", "PROTEIN COMPLEX"


def bindingdb_loaded(conn: Connection) -> bool:
    return conn.execute(text(f"SELECT to_regclass('{B}.reactant_sets')")).scalar() is not None


#: The non-ChEMBL reactant sets (in the sample, if any) with what the build needs.
ROWS = f"""
CREATE TEMP TABLE tmp_bindingdb AS
SELECT r.reactant_set_id, r.monomer_id, r.smiles, r.ligand_name, r.target_name,
       COALESCE(r.target_name, '') AS target_key, r.organism, r.entry_doi,
       r.sequence_set_md5, r.n_sequences, r.named_mutations, r.data_source, r.skip_reason
FROM {B}.reactant_sets r
WHERE r.data_source IS DISTINCT FROM '{CHEMBL_SOURCE}'
/*SAMPLE*/
"""
SAMPLE_FILTER = """
  AND ((r.inchikey IS NOT NULL AND {condition})
       OR string_to_array(r.complex_pdb_ids, ',') && ARRAY[{pdb_ids}]::text[])
"""
#: Each monomer's most frequent SMILES among the usable rows.
MONOMERS = """
CREATE TEMP TABLE tmp_bindingdb_monomers AS
SELECT DISTINCT ON (monomer_id) monomer_id, smiles, n_smiles
FROM (
    SELECT monomer_id, smiles, COUNT(*) AS n,
           COUNT(*) OVER (PARTITION BY monomer_id) AS n_smiles
    FROM tmp_bindingdb WHERE skip_reason IS NULL
    GROUP BY monomer_id, smiles
) x
ORDER BY monomer_id, n DESC, smiles
"""
#: One target per (name, sequence set), numbered after the targets staged so far.
TARGETS = """
CREATE TEMP TABLE tmp_bindingdb_targets AS
SELECT (SELECT COALESCE(max(activity_target_id), 0) FROM tmp_targets)
           + row_number() OVER (ORDER BY t.sequence_set_md5, t.target_key) AS activity_target_id,
       t.*
FROM (
    SELECT sequence_set_md5, target_key, min(target_name) AS target_name,
           min(n_sequences) AS n_sequences,
           mode() WITHIN GROUP (ORDER BY organism) AS organism,
           min(named_mutations) AS named_mutations,
           min(reactant_set_id) AS reactant_set_id
    FROM tmp_bindingdb WHERE skip_reason IS NULL
    GROUP BY sequence_set_md5, target_key
) t
"""
STAGE_TARGETS = [
    f"""
    INSERT INTO tmp_targets
        (activity_target_id, source, sequence_set_md5, target_type, n_sequences, name,
         organism, mutation)
    SELECT activity_target_id, '{SOURCE}', sequence_set_md5,
           CASE WHEN n_sequences = 1 THEN '{SINGLE_PROTEIN}' ELSE '{PROTEIN_COMPLEX}' END,
           n_sequences, target_name, organism, named_mutations
    FROM tmp_bindingdb_targets
    """,
    # All rows of a target have the same sequences: one representative row lists them.
    f"""
    INSERT INTO tmp_target_sequences
        (activity_target_id, sequence_md5, sequence, component_id, accession, is_variant)
    SELECT t.activity_target_id, c.sequence_md5, s.sequence, NULL,
           min(COALESCE(c.swissprot_id, c.trembl_id)), false
    FROM tmp_bindingdb_targets t
    JOIN {B}.chains c ON c.reactant_set_id = t.reactant_set_id
    JOIN {B}.sequences s ON s.sequence_md5 = c.sequence_md5
    GROUP BY t.activity_target_id, c.sequence_md5, s.sequence
    """,
]
#: The parsed measurements of the usable rows.
MEASUREMENTS = f"""
CREATE TEMP TABLE tmp_bindingdb_measurements AS
SELECT m.reactant_set_id, m.type, m.relation, m.value, m.units, m.standard_type,
       m.standard_relation, m.standard_value, m.standard_units, m.pchembl_value, m.uo_units,
       m.qudt_units, m.bao_endpoint
FROM {B}.measurements m
JOIN tmp_bindingdb b ON b.reactant_set_id = m.reactant_set_id AND b.skip_reason IS NULL
WHERE m.skip_reason IS NULL
"""
#: One document per curation set of the usable rows.
DOCUMENTS = f"""
CREATE TEMP TABLE tmp_bindingdb_documents AS
SELECT r.entry_doi,
       mode() WITHIN GROUP (ORDER BY r.article_doi) AS doi,
       mode() WITHIN GROUP (ORDER BY r.pmid) AS pmid,
       mode() WITHIN GROUP (ORDER BY r.patent_number) AS patent_number,
       mode() WITHIN GROUP (ORDER BY r.authors) AS authors,
       min(extract(year FROM r.publication_date))::integer AS year,
       mode() WITHIN GROUP (ORDER BY r.data_source) AS data_source
FROM {B}.reactant_sets r
JOIN tmp_bindingdb b ON b.reactant_set_id = r.reactant_set_id AND b.skip_reason IS NULL
WHERE r.entry_doi IS NOT NULL
GROUP BY r.entry_doi
"""

KEPT_DDL = """
CREATE TEMP TABLE tmp_bindingdb_kept (
    reactant_set_id bigint, monomer_id bigint, entry_doi text, activity_molecule_id bigint,
    activity_target_id bigint
)
"""
#: Usable rows with a stored molecule and a target (after the molecules are inserted).
KEPT = f"""
INSERT INTO tmp_bindingdb_kept
SELECT b.reactant_set_id, b.monomer_id, b.entry_doi, m.activity_molecule_id,
       t.activity_target_id
FROM tmp_bindingdb b
JOIN tmp_standardized std ON std.source_id = '{SOURCE_PREFIX}' || b.monomer_id
JOIN {C}.activity_molecules m
  ON m.registration_hash = std.registration_hash AND m.source = '{SOURCE}'
JOIN tmp_bindingdb_targets t
  ON t.sequence_set_md5 = b.sequence_set_md5 AND t.target_key = b.target_key
WHERE b.skip_reason IS NULL
"""

#: After ChEMBL's and PDBbind's rows, numbered after them.
FILL = [
    f"""
    INSERT INTO {C}.activity_molecule_sources
        (activity_molecule_source_id, source, bindingdb_monomer_id, activity_molecule_id)
    SELECT (SELECT COALESCE(max(activity_molecule_source_id), 0)
            FROM {C}.activity_molecule_sources)
               + row_number() OVER (ORDER BY t.source_id),
           '{SOURCE}', split_part(t.source_id, '{SOURCE_SEPARATOR}', 2)::bigint,
           m.activity_molecule_id
    FROM tmp_standardized t
    JOIN {C}.activity_molecules m
      ON m.registration_hash = t.registration_hash AND m.source = t.source
    WHERE t.source = '{SOURCE}'
    """,
    f"""
    INSERT INTO {C}.activity_documents
        (activity_document_id, source, bindingdb_entry_doi, doc_type, year, authors, doi,
         pubmed_id, patent_id, src_short_name)
    SELECT (SELECT COALESCE(max(activity_document_id), 0) FROM {C}.activity_documents)
               + row_number() OVER (ORDER BY d.entry_doi),
           '{SOURCE}', d.entry_doi,
           CASE WHEN d.doi IS NOT NULL OR d.pmid IS NOT NULL THEN 'PUBLICATION'
                WHEN d.patent_number IS NOT NULL THEN 'PATENT' ELSE 'DATASET' END,
           d.year, d.authors, d.doi,
           CASE WHEN d.pmid ~ '^[0-9]{{1,18}}$' THEN d.pmid::bigint END,
           d.patent_number, d.data_source
    FROM tmp_bindingdb_documents d
    WHERE d.entry_doi IN (SELECT entry_doi FROM tmp_bindingdb_kept)
    """,
    # One entry per (reactant set, measurement); the numbering is fixed here once.
    f"""
    CREATE TEMP TABLE tmp_bindingdb_entries AS
    SELECT (SELECT COALESCE(max(activity_entry_id), 0) FROM {C}.activity_entries)
               + row_number() OVER (ORDER BY k.reactant_set_id, mm.type) AS activity_entry_id,
           k.reactant_set_id, mm.type, k.monomer_id, k.entry_doi, k.activity_molecule_id,
           k.activity_target_id
    FROM tmp_bindingdb_kept k
    JOIN tmp_bindingdb_measurements mm ON mm.reactant_set_id = k.reactant_set_id
    """,
    f"""
    INSERT INTO {C}.activity_entries
        (activity_entry_id, source, bindingdb_reactant_set_id, activity_molecule_id,
         activity_target_id)
    SELECT activity_entry_id, '{SOURCE}', reactant_set_id, activity_molecule_id,
           activity_target_id
    FROM tmp_bindingdb_entries
    """,
    f"""
    INSERT INTO {C}.activity_entry_details
        (activity_entry_id, activity_document_id, bindingdb_monomer_id, type, relation, value,
         units, standard_type, standard_relation, standard_value, standard_units,
         standard_flag, pchembl_value, uo_units, qudt_units, bao_endpoint)
    SELECT e.activity_entry_id, d.activity_document_id, e.monomer_id, mm.type, mm.relation,
           mm.value, mm.units, mm.standard_type, mm.standard_relation, mm.standard_value,
           mm.standard_units, 1, mm.pchembl_value, mm.uo_units, mm.qudt_units, mm.bao_endpoint
    FROM tmp_bindingdb_entries e
    JOIN tmp_bindingdb_measurements mm
      ON mm.reactant_set_id = e.reactant_set_id AND mm.type = e.type
    LEFT JOIN {C}.activity_documents d ON d.bindingdb_entry_doi = e.entry_doi
    """,
]

SKIPPED_QUERY = f"""
SELECT b.reactant_set_id, b.monomer_id, b.ligand_name, b.target_name, b.data_source,
       COALESCE(b.skip_reason,
                CASE WHEN std.inchikey IS NULL THEN '{NOT_STANDARDIZED}'
                     WHEN std.n_linkable_parts = 0 THEN '{NO_LINKABLE_PART}'
                END) AS reason,
       std.error
FROM tmp_bindingdb b
LEFT JOIN tmp_standardized std ON std.source_id = '{SOURCE_PREFIX}' || b.monomer_id
WHERE NOT EXISTS (
    SELECT 1 FROM tmp_bindingdb_kept k WHERE k.reactant_set_id = b.reactant_set_id)
ORDER BY 6, 1
"""


@dataclass
class BindingdbStage:
    """What :func:`stage` found: the release and the molecules to standardize."""

    release: str | None = None
    #: ``(source_id, label, kind, smiles)`` records for ``standardize_into_temp``.
    records: list[tuple[str, str, str, str]] = field(default_factory=list)
    counts: dict[str, int] = field(default_factory=dict)


def _sample_filter(sample: int | None, extras: SampleExtras) -> str:
    if not sample:
        return ""
    pdb_ids = ", ".join(f"'{p}'" for p in extras.pdb_ids)
    return SAMPLE_FILTER.format(condition=sample_condition("r.inchikey", sample), pdb_ids=pdb_ids)


def stage(conn: Connection, *, sample: int | None, extras: SampleExtras) -> BindingdbStage:
    """Stage the BindingDB rows and targets; call after the other sources' targets.

    Adds BindingDB's targets to ``tmp_targets`` / ``tmp_target_sequences``
    (numbered after those already there) and returns the molecules to
    standardize with the others.
    """
    result = BindingdbStage()
    result.release = conn.execute(
        text(f"SELECT value FROM {B}.load_info WHERE key = 'release'")
    ).scalar()
    conn.execute(text(ROWS.replace("/*SAMPLE*/", _sample_filter(sample, extras))))
    conn.execute(text("CREATE INDEX ON tmp_bindingdb (reactant_set_id)"))
    conn.execute(text("ANALYZE tmp_bindingdb"))
    for statement in (MONOMERS, TARGETS, *STAGE_TARGETS, MEASUREMENTS, DOCUMENTS, KEPT_DDL):
        conn.execute(text(statement))
    for table in ("tmp_bindingdb_targets", "tmp_bindingdb_measurements"):
        conn.execute(text(f"ANALYZE {table}"))
    result.counts = {
        "bindingdb_lines": conn.execute(text("SELECT COUNT(*) FROM tmp_bindingdb")).scalar_one(),
        "bindingdb_monomers_with_several_smiles": conn.execute(
            text("SELECT COUNT(*) FROM tmp_bindingdb_monomers WHERE n_smiles > 1")
        ).scalar_one(),
        "bindingdb_chembl_lines_left_out": conn.execute(
            text(f"SELECT COUNT(*) FROM {B}.reactant_sets WHERE data_source = '{CHEMBL_SOURCE}'")
        ).scalar_one(),
    }
    rows = conn.execute(
        text("SELECT monomer_id, smiles FROM tmp_bindingdb_monomers ORDER BY monomer_id")
    ).all()
    result.records = [
        (f"{SOURCE_PREFIX}{monomer_id}", str(monomer_id), CXSMILES, smiles)
        for monomer_id, smiles in rows
    ]
    conn.commit()
    logger.info(
        "Staged %d BindingDB lines (release %s), %d monomers",
        result.counts["bindingdb_lines"],
        result.release,
        len(result.records),
    )
    return result


EMPTY_DDL = [
    """
    CREATE TEMP TABLE tmp_bindingdb (
        reactant_set_id bigint, monomer_id bigint, smiles text, ligand_name text,
        target_name text, target_key text, organism text, entry_doi text,
        sequence_set_md5 text, n_sequences smallint, named_mutations text, data_source text,
        skip_reason text
    )
    """,
    """
    CREATE TEMP TABLE tmp_bindingdb_targets (
        activity_target_id bigint, sequence_set_md5 text, target_key text, target_name text,
        n_sequences smallint, organism text, named_mutations text, reactant_set_id bigint
    )
    """,
    """
    CREATE TEMP TABLE tmp_bindingdb_measurements (
        reactant_set_id bigint, type text, relation text, value numeric, units text,
        standard_type text, standard_relation text, standard_value numeric,
        standard_units text, pchembl_value numeric, uo_units text, qudt_units text,
        bao_endpoint text
    )
    """,
    """
    CREATE TEMP TABLE tmp_bindingdb_documents (
        entry_doi text, doi text, pmid text, patent_number text, authors text, year integer,
        data_source text
    )
    """,
    KEPT_DDL,
]


def create_empty(conn: Connection) -> None:
    """Without BindingDB: the (empty) tables the activity build's SQL refers to."""
    for statement in EMPTY_DDL:
        conn.execute(text(statement))


def reports(conn: Connection, report_dir: Path) -> tuple[dict[str, int], dict[str, Path]]:
    """Write the skipped report; return (counts, report paths)."""
    skipped = conn.execute(text(SKIPPED_QUERY)).all()
    report_dir.mkdir(parents=True, exist_ok=True)
    paths = {"bindingdb_skipped": report_dir / "bindingdb_skipped.csv"}
    atomic_write_text(
        paths["bindingdb_skipped"],
        csv_text(
            (
                "reactant_set_id", "monomer_id", "ligand_name", "target_name", "data_source",
                "reason", "error",
            ),
            (tuple(r) for r in skipped),
        ),
    )  # fmt: skip
    counts: dict[str, int] = {}
    for row in skipped:
        key = f"bindingdb_skipped_{row.reason or 'other'}"
        counts[key] = counts.get(key, 0) + 1
    return counts, paths
