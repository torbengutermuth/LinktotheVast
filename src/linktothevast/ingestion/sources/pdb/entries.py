"""Build the structure side of ``core`` from ``pdb_staging``.

Tables: ``structure_molecules`` (+ ``structure_molecule_sources``),
``structure_sequences``, ``structure_chains``, ``structure_targets``
(+ ``structure_target_sequences``), ``structure_pdb_entries``, and ``structure_entries``.

Rules (decisions D1 and D5 in ``docs/decisions.md``):

- **Ligands:** every non-polymer ligand instance, except CCD codes with status
  ``exclude`` on the unwanted-ligand list. ``review`` codes are kept (Q10).
  All experimental methods are kept (Q11).
- **Molecules:** the CCD component's stereo SMILES (absolute), registered without
  splitting mixtures (:mod:`linktothevast.molecules.registration`, D19), one
  row per registration hash. Components that cannot be registered are reported and
  produce no entries.
- **Targets:** all protein chains of the PDB entry. A target is the set of
  their distinct SEQRES sequences; entries with the same set share a target.
  Entries without a protein chain have no target and produce no entries.
- **PDB entries (D23):** every entry with a protein chain is kept with its chains,
  sequences and target (``structure_pdb_entries``), also when none of its ligands is
  usable (apo structures, only excluded ligands, ligands that cannot be registered), so
  that it gets target links. Such an entry has no ``structure_entries`` and so no entry
  links. With ``--sample`` the kept entries are those of the sampled ligands plus the
  entries whose PDB ID falls into the sample bucket (:func:`entry_sample_condition`) and
  the extra entries.
- **Entries:** one per (PDB entry, molecule). Copies of the ligand are counted
  (``n_instances``), and the RCSB "ligand of interest" and covalent flags are
  true if any copy has them. Which chains are close to each copy stays in
  ``pdb_staging.ligand_chain_contacts``.
- **Chains:** every polymer chain of a kept PDB entry, with the sequence it
  carries (``structure_chains``). The contact tables name a chain by its label
  ID and a residue by its position in that chain's sequence, so this is the
  join that turns a ligand contact into a position in a ``structure_sequences``
  row; without it, binding-site comparison would have to go back to
  ``pdb_staging``.

Everything except standardization runs as SQL inside the ``linker`` database.
"""

from __future__ import annotations

import logging
from pathlib import Path

from sqlalchemy import text

from linktothevast.db.engine import CORE_SCHEMA, PDB_STAGING_SCHEMA, make_engine
from linktothevast.ingestion import public_ids
from linktothevast.ingestion.entries import (
    BuildResult,
    SampleExtras,
    analyze,
    default_data_release,
    default_workers,
    entry_sample_condition,
    insert_molecules,
    molecule_reports,
    record_build_info,
    require_core_tables,
    sample_label,
    standardize_into_temp,
    table_counts,
)
from linktothevast.molecules.registration import SMILES
from linktothevast.molecules.representations import DEFAULT_MAX_TAUTOMERS

logger = logging.getLogger(__name__)

SIDE = "structure"
#: In dependency order (referenced tables first).
TABLES = (
    "structure_molecules",
    "structure_molecule_parts",
    "structure_molecule_part_stereoisomers",
    "structure_molecule_sources",
    "structure_sequences",
    "structure_chains",
    "structure_targets",
    "structure_target_sequences",
    "structure_pdb_entries",
    "structure_entries",
    "structure_ligand_instances",
)

S = PDB_STAGING_SCHEMA
C = CORE_SCHEMA

#: Ligand instances that can form entries: not excluded, in an entry with a protein chain.
INSTANCES = f"""
CREATE TEMP TABLE tmp_instances AS
SELECT l.entry_id, l.comp_id, l.is_subject_of_investigation, l.is_covalent_to_polymer,
       l.asym_id, l.auth_asym_id, l.auth_seq_id, l.n_neighbor_residues
FROM {S}.ligand_instances l
LEFT JOIN {S}.unwanted_ligands u ON u.het_code = l.comp_id
WHERE (u.status IS NULL OR u.status <> 'exclude')
  AND EXISTS (
      SELECT 1 FROM {S}.polymer_chains p
      JOIN {S}.seqres s ON s.entry_id = p.entry_id AND s.auth_asym_id = p.auth_asym_id
      WHERE p.entry_id = l.entry_id AND p.polymer_type = 'Protein' AND s.sequence <> ''
  )
  /*SAMPLE*/
"""

#: With ``--sample``: only CCD components whose InChIKey falls into the sample bucket,
#: plus every ligand of the extra PDB entries (``resources/sample_extras.toml``).
SAMPLE_FILTER = f"""
  AND (l.comp_id IN (
          SELECT comp_id FROM {S}.ccd_components WHERE inchikey IS NOT NULL AND {{condition}})
       OR l.entry_id IN ({{pdb_ids}}))
"""

#: Components missing from the CCD get no SMILES and show up as standardization failures.
COMPONENTS = f"""
SELECT i.comp_id, c.smiles
FROM (SELECT DISTINCT comp_id FROM tmp_instances) i
LEFT JOIN {S}.ccd_components c ON c.comp_id = i.comp_id
ORDER BY i.comp_id
"""

#: The target rule (D1), shared with PDBbind's targets (D17): the distinct protein
#: SEQRES sequences of the entries in ``{entries}`` (a subquery of entry IDs) ...
PROTEIN_SEQUENCES = f"""
SELECT DISTINCT p.entry_id, md5(s.sequence) AS sequence_md5, s.sequence
FROM {S}.polymer_chains p
JOIN {S}.seqres s ON s.entry_id = p.entry_id AND s.auth_asym_id = p.auth_asym_id
WHERE p.polymer_type = 'Protein' AND s.sequence <> ''
  AND p.entry_id IN ({{entries}})
"""
#: ... and each entry's set of them, identified by the MD5 of its sorted sequence MD5s.
SEQUENCE_SETS = """
SELECT entry_id,
       md5(string_agg(sequence_md5, ',' ORDER BY sequence_md5)) AS sequence_set_md5,
       COUNT(*) AS n_sequences
FROM {sequences}
GROUP BY entry_id
"""

#: Distinct protein sequences of each kept PDB entry (D23): every entry with a protein
#: chain, also those without a usable ligand; with ``--sample`` the entries of the sampled
#: ligands plus those of :data:`SAMPLE_ENTRIES`.
ENTRY_SEQUENCES = "CREATE TEMP TABLE tmp_entry_sequences AS " + PROTEIN_SEQUENCES.format(
    entries=f"""
      SELECT i.entry_id FROM tmp_instances i
      JOIN tmp_standardized t ON t.source_id = i.comp_id
      WHERE t.inchikey IS NOT NULL AND t.n_linkable_parts > 0
      UNION
      SELECT entry_id FROM {S}.entries /*SAMPLE_ENTRIES*/
  """
)

#: With ``--sample``: the PDB entries besides those of the sampled ligands (D23).
SAMPLE_ENTRIES = "WHERE {condition} OR entry_id IN ({pdb_ids})"

ENTRY_TARGETS = "CREATE TEMP TABLE tmp_entry_targets AS " + SEQUENCE_SETS.format(
    sequences="tmp_entry_sequences"
)

FILL = [
    f"""
    INSERT INTO {C}.structure_molecule_sources (comp_id, structure_molecule_id)
    SELECT t.source_id, m.structure_molecule_id
    FROM tmp_standardized t
    JOIN {C}.structure_molecules m ON m.registration_hash = t.registration_hash
    """,
    f"""
    INSERT INTO {C}.structure_sequences (structure_sequence_id, sequence, length, sequence_md5)
    SELECT row_number() OVER (ORDER BY sequence_md5), min(sequence), length(min(sequence)),
           sequence_md5
    FROM tmp_entry_sequences
    GROUP BY sequence_md5
    """,
    # Every polymer chain of a kept entry, with the sequence it carries (NULL for
    # chains that are not protein, which a ligand can still be close to).
    f"""
    INSERT INTO {C}.structure_chains
        (pdb_id, asym_id, auth_asym_id, entity_id, polymer_type, structure_sequence_id,
         organisms, taxonomy_ids)
    SELECT p.entry_id, p.asym_id, p.auth_asym_id, p.entity_id, p.polymer_type,
           s.structure_sequence_id, p.organisms, p.taxonomy_ids
    FROM {S}.polymer_chains p
    JOIN tmp_entry_targets et ON et.entry_id = p.entry_id
    LEFT JOIN {S}.seqres q
           ON q.entry_id = p.entry_id AND q.auth_asym_id = p.auth_asym_id AND q.sequence <> ''
    LEFT JOIN {C}.structure_sequences s ON s.sequence_md5 = md5(q.sequence)
    """,
    f"""
    INSERT INTO {C}.structure_targets (structure_target_id, sequence_set_md5, n_sequences)
    SELECT row_number() OVER (ORDER BY sequence_set_md5), sequence_set_md5, min(n_sequences)
    FROM tmp_entry_targets
    GROUP BY sequence_set_md5
    """,
    # One representative entry per target is enough to list its sequences.
    f"""
    INSERT INTO {C}.structure_target_sequences (structure_target_id, structure_sequence_id)
    SELECT t.structure_target_id, s.structure_sequence_id
    FROM (
        SELECT DISTINCT ON (sequence_set_md5) sequence_set_md5, entry_id
        FROM tmp_entry_targets ORDER BY sequence_set_md5, entry_id
    ) r
    JOIN {C}.structure_targets t ON t.sequence_set_md5 = r.sequence_set_md5
    JOIN tmp_entry_sequences es ON es.entry_id = r.entry_id
    JOIN {C}.structure_sequences s ON s.sequence_md5 = es.sequence_md5
    """,
    f"""
    INSERT INTO {C}.structure_entries
        (structure_entry_id, pdb_id, structure_molecule_id, structure_target_id, n_instances,
         is_subject_of_investigation, is_covalent)
    SELECT row_number() OVER (ORDER BY i.entry_id, src.structure_molecule_id),
           i.entry_id, src.structure_molecule_id, t.structure_target_id, COUNT(*),
           bool_or(i.is_subject_of_investigation),
           COALESCE(bool_or(i.is_covalent_to_polymer), false)
    FROM tmp_instances i
    JOIN {C}.structure_molecule_sources src ON src.comp_id = i.comp_id
    JOIN tmp_entry_targets et ON et.entry_id = i.entry_id
    JOIN {C}.structure_targets t ON t.sequence_set_md5 = et.sequence_set_md5
    GROUP BY i.entry_id, src.structure_molecule_id, t.structure_target_id
    """,
    # Every kept PDB entry with its target, also those without a usable ligand (D23).
    f"""
    INSERT INTO {C}.structure_pdb_entries (pdb_id, structure_target_id, n_structure_entries)
    SELECT et.entry_id, t.structure_target_id, coalesce(e.n, 0)
    FROM tmp_entry_targets et
    JOIN {C}.structure_targets t ON t.sequence_set_md5 = et.sequence_set_md5
    LEFT JOIN (SELECT pdb_id, count(*) AS n FROM {C}.structure_entries GROUP BY pdb_id) e
           ON e.pdb_id = et.entry_id
    """,
    # Every copy of the ligand, for entry links per instance (D4).
    f"""
    INSERT INTO {C}.structure_ligand_instances
        (structure_ligand_instance_id, structure_entry_id, pdb_id, asym_id, auth_asym_id,
         auth_seq_id, comp_id, is_subject_of_investigation, is_covalent, n_neighbor_residues)
    SELECT row_number() OVER (ORDER BY i.entry_id, i.asym_id), e.structure_entry_id,
           i.entry_id, i.asym_id, i.auth_asym_id, i.auth_seq_id, i.comp_id,
           i.is_subject_of_investigation, i.is_covalent_to_polymer, i.n_neighbor_residues
    FROM tmp_instances i
    JOIN {C}.structure_molecule_sources src ON src.comp_id = i.comp_id
    JOIN {C}.structure_entries e
      ON e.pdb_id = i.entry_id AND e.structure_molecule_id = src.structure_molecule_id
    """,
]


def build_structure(
    database_url: str,
    data_dir: Path,
    *,
    workers: int | None = None,
    sample: int | None = None,
    max_tautomers: int | None = None,
    extras: SampleExtras | None = None,
    data_release: str | None = None,
) -> BuildResult:
    """Rebuild the structure tables of ``core`` from ``pdb_staging``; see the module docstring.

    With ``sample``, the PDB entries of ``extras`` (default: the packaged
    ``sample_extras.toml``) are included as well.

    ``sample`` keeps only the ligands in one of ``sample`` buckets (decision D14);
    ``max_tautomers`` limits the canonical-tautomer search (D13; default
    ``DEFAULT_MAX_TAUTOMERS``).
    """
    workers = workers or default_workers()
    max_tautomers = max_tautomers or DEFAULT_MAX_TAUTOMERS
    if sample and extras is None:
        extras = SampleExtras.load()
    extras = extras or SampleExtras()
    result = BuildResult(SIDE)
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            require_core_tables(conn, (*TABLES, "build_info"))
            release = conn.execute(
                text(f"SELECT value FROM {S}.load_info WHERE key = 'release'")
            ).scalar()

            sample_filter = (
                SAMPLE_FILTER.format(
                    condition=extras.condition("inchikey", sample),
                    pdb_ids=SampleExtras.sql_list(extras.pdb_ids),
                )
                if sample
                else ""
            )
            conn.execute(text(INSTANCES.replace("/*SAMPLE*/", sample_filter)))
            conn.execute(text("ANALYZE tmp_instances"))
            components = conn.execute(text(COMPONENTS)).all()
            conn.commit()
            logger.info("Standardizing %d CCD components", len(components))
            standardize_into_temp(
                conn,
                [(comp_id, comp_id, SMILES, smiles) for comp_id, smiles in components],
                workers=workers,
                max_tautomers=max_tautomers,
            )
            sample_entries = (
                SAMPLE_ENTRIES.format(
                    condition=entry_sample_condition("entry_id", sample),
                    pdb_ids=SampleExtras.sql_list(extras.pdb_ids),
                )
                if sample
                else ""
            )
            entry_sequences = ENTRY_SEQUENCES.replace("/*SAMPLE_ENTRIES*/", sample_entries)
            for statement in (entry_sequences, ENTRY_TARGETS):
                conn.execute(text(statement))
            conn.execute(text("ANALYZE tmp_entry_sequences"))
            conn.execute(text("ANALYZE tmp_entry_targets"))
            conn.commit()

            # The rebuild proper: one transaction.
            # CASCADE also empties derived.molecule_links, whose keys are now stale.
            conn.execute(text(f"TRUNCATE {', '.join(f'{C}.{t}' for t in TABLES)} CASCADE"))
            insert_molecules(conn, SIDE)
            for statement in FILL:
                conn.execute(text(statement))
            molecule_reports(conn, SIDE, data_dir / "builds" / SIDE, result)
            public = public_ids.allocate(conn, SIDE)
            result.counts = table_counts(conn, TABLES)
            record_build_info(
                conn,
                SIDE,
                {
                    "pdb_release": release,
                    "sample": sample_label(sample),
                    "data_release": data_release or default_data_release(),
                    "max_tautomers": max_tautomers,
                    # D23: all PDB entries with a protein chain, not only those with a ligand.
                    "pdb_entries": "all_with_protein",
                    **({"sample_extras": extras.label()} if sample else {}),
                    **{f"n_{t}": n for t, n in result.counts.items()},
                    "duplicate_molecules": result.duplicate_molecules,
                    "merged_different_inchikeys": result.merged_different_inchikeys,
                    "merged_molecules": result.merged_molecules,
                    "standardization_failures": result.standardization_failures,
                    "representation_failures": result.representation_failures,
                    "excluded_molecules": result.excluded_molecules,
                    "counterion_parts": result.counterion_parts,
                    "unwanted_parts": result.unwanted_parts,
                    **public.info(),
                },
            )
            conn.commit()
            analyze(conn, TABLES)
    finally:
        engine.dispose()
    logger.info("Structure tables built from PDB release %s", release)
    return result
