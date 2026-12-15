"""Which resource has ActivityFinder's (and BioChemGraph's) triplets, and why LinktotheVast misses some.

Usage: uv run python paper/analysis/compare_triplets.py [database]   (default linker)
Reads data/activityfinder/2025-04-25/af_quadruplets.tsv (activityfinder_triplets.sql) and
BioChemGraph's reports (data/biochemgraph/2026-11-29/), writes
data/builds/paper_2026-12-15/compare_triplets_<database>.json. Read-only except for session
temp tables.

A reference triplet is (PDB entry, ChEMBL target ID, ChEMBL molecule ID), as in the
ActivityFinder paper; it carries the PDB ligand codes (HET/CCD) the reference resource gave
it. For every reference triplet the script asks each resource whether it has it:

- LinktotheVast, ChEMBL links: an entry link from a ChEMBL activity whose molecule carries
  the ChEMBL ID (molecules are deduplicated by registration hash, so every ChEMBL ID of the
  registered molecule counts) and whose target carries the ChEMBL target ID (variant targets
  keep it), in the PDB entry; at any molecule level, at levels 1-4, at high quality.
- LinktotheVast, any source: a link of the (PDB entry, ligand) pair, any target (PDBbind and
  BindingDB rows have no ChEMBL IDs).
- BioChemGraph: the same triplet in its simple report; or the (PDB entry, ligand) pair.
- ActivityFinder: the same triplet (ActivityDB of 2025-04-25, ChEMBL 35); or the pair.
- BindingDB as published: a reactant set (any curation, ChEMBL imports included) whose list
  "PDB ID(s) for Ligand-Target Complex" names the PDB entry, with the molecule (ChEMBL ID or
  standard InChIKey) and, for the triplet, a chain whose UniProt accession is one of the
  ChEMBL target's.
- PDBbind v2020: an index line for the PDB entry and the ligand code.

Reference triplets LinktotheVast's ChEMBL links miss are assigned the first pipeline step
that loses them (as in section 5.2 of the status report of 2026-12-03, now in git history).
"""

from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

from sqlalchemy import create_engine, text
from sqlalchemy.engine import make_url

from linktothevast.config import get_settings

AF = Path("data/activityfinder/2025-04-25/af_quadruplets.tsv")
BCG = Path("data/biochemgraph/2026-11-29")
OUT = Path("data/builds/paper_2026-12-15")

HQ = """lvl <= 3 AND identity >= 95 AND NOT has_site_mutation AND site_coverage = 1
        AND pchembl_value IS NOT NULL
        AND (src <> 'chembl' OR (confidence_score >= 8 AND data_validity_comment IS NULL))"""

SETUP = [
    "SET work_mem = '1GB'",
    # One row per entry link.
    """CREATE TEMP TABLE r AS
    SELECT d.pdb_id, d.comp_id, d.structure_ligand_instance_id AS copy,
           d.molecule_link_type_id AS lvl, d.identity, d.has_site_mutation, d.site_coverage,
           d.site_mutations, d.is_best_link AS best, d.activity_source AS src,
           d.activity_molecule_id, d.activity_target_id, d.activity_entry_id AS act,
           x.pchembl_value, x.data_validity_comment, a.confidence_score
    FROM derived.entry_link_details d
    JOIN core.activity_entry_details x USING (activity_entry_id)
    LEFT JOIN core.activity_assays a ON a.activity_assay_id = x.activity_assay_id""",
    "ALTER TABLE r ADD COLUMN hq boolean",
    f"UPDATE r SET hq = COALESCE({HQ}, false)",
    "ANALYZE r",
    # LinktotheVast's ChEMBL triplets in ChEMBL IDs.
    """CREATE TEMP TABLE ours AS
    SELECT r.pdb_id, t.chembl_id AS target, m.chembl_id AS mol, min(r.lvl) AS lvl,
           max(r.identity) AS identity, bool_or(r.hq) AS hq, bool_or(r.best) AS best,
           bool_and(r.has_site_mutation) AS always_mutated,
           bool_or(r.lvl <= 3 AND r.identity >= 95 AND NOT r.has_site_mutation) AS clean,
           count(DISTINCT r.act) AS activities,
           count(DISTINCT r.act) FILTER (WHERE r.lvl <= 4) AS activities_specific,
           count(DISTINCT r.act) FILTER (WHERE r.hq) AS activities_hq,
           array_agg(DISTINCT r.comp_id) AS comps
    FROM r JOIN core.activity_targets t USING (activity_target_id)
    JOIN core.activity_molecule_sources m ON m.activity_molecule_id = r.activity_molecule_id
    WHERE r.src = 'chembl' AND m.chembl_id IS NOT NULL
    GROUP BY 1, 2, 3""",
    "CREATE INDEX ON ours (pdb_id, target, mol)",
    "ANALYZE ours",
    # (PDB entry, ligand) pairs: most specific level and high quality, per source.
    """CREATE TEMP TABLE pairs AS
    SELECT pdb_id, comp_id, min(lvl) AS lvl_all,
           min(lvl) FILTER (WHERE src = 'chembl') AS lvl_chembl,
           min(lvl) FILTER (WHERE src = 'bindingdb') AS lvl_bindingdb,
           min(lvl) FILTER (WHERE src = 'pdbbind') AS lvl_pdbbind,
           bool_or(hq) AS hq_all, bool_or(hq AND src <> 'pdbbind') AS hq_cb,
           bool_or(hq AND src = 'chembl') AS hq_chembl
    FROM r GROUP BY 1, 2""",
    "CREATE INDEX ON pairs (pdb_id, comp_id)",
    "ANALYZE pairs",
    # ChEMBL IDs -> activity molecules and targets (core has no index on chembl_id).
    """CREATE TEMP TABLE ams AS SELECT DISTINCT chembl_id, activity_molecule_id
    FROM core.activity_molecule_sources WHERE chembl_id IS NOT NULL""",
    "CREATE INDEX ON ams (chembl_id)",
    """CREATE TEMP TABLE ats AS SELECT DISTINCT chembl_id, activity_target_id
    FROM core.activity_targets WHERE chembl_id IS NOT NULL""",
    "CREATE INDEX ON ats (chembl_id)",
    "ANALYZE ams",
    "ANALYZE ats",
    # ChEMBL target ID -> UniProt accessions (all components, variants included).
    """CREATE TEMP TABLE target_acc AS
    SELECT DISTINCT t.chembl_id AS target, s.accession
    FROM core.activity_targets t JOIN core.activity_target_sequences s USING (activity_target_id)
    WHERE t.chembl_id IS NOT NULL AND s.accession IS NOT NULL""",
    "CREATE INDEX ON target_acc (target)",
    # BindingDB's own complex lists: (PDB entry, molecule, chain accessions).
    """CREATE TEMP TABLE bdb_complex AS
    SELECT DISTINCT upper(trim(p)) AS pdb_id, rs.chembl_id, rs.inchikey, rs.reactant_set_id,
           rs.data_source
    FROM bindingdb_staging.reactant_sets rs,
         unnest(string_to_array(rs.complex_pdb_ids, ',')) p
    WHERE rs.complex_pdb_ids IS NOT NULL AND trim(p) <> ''""",
    "CREATE INDEX ON bdb_complex (pdb_id)",
    """CREATE TEMP TABLE bdb_acc AS
    SELECT DISTINCT c.reactant_set_id, trim(a) AS accession
    FROM bindingdb_staging.chains c,
         unnest(string_to_array(concat_ws(',', c.swissprot_id, c.trembl_id), ',')) a
    WHERE trim(a) <> ''""",
    "CREATE INDEX ON bdb_acc (reactant_set_id)",
    "ANALYZE bdb_complex",
    "ANALYZE bdb_acc",
    # PDBbind's complexes.
    """CREATE TEMP TABLE pb AS
    SELECT DISTINCT upper(pdb_id) AS pdb_id, comp_id FROM pdbbind_staging.affinities
    WHERE comp_id IS NOT NULL""",
    "CREATE INDEX ON pb (pdb_id, comp_id)",
]

LOAD = [
    """CREATE TEMP TABLE af_raw (pdb_id text, het_code text, pdb_inchikey text,
        molecule_chembl_id text, chembl_inchikey text, target_chembl_id text,
        confidence_level int, level_name text, best_identity numeric,
        via_component boolean, via_variant boolean)""",
    """CREATE TEMP TABLE bcg_raw (pdb text, chain text, uniprot text, lig text, bmid text,
        inchikey text, chembl_id_mol text, chembl_id_tar text)""",
    """CREATE TEMP TABLE bcg_full (pdb text, lig text, chembl_id_mol text, chembl_id_tar text,
        pchembl_value text, assay_id text, standard_type text, standard_value text)""",
]

REFERENCE = [
    # Reference triplets: ActivityFinder and BioChemGraph in one table.
    """CREATE TEMP TABLE ref AS
    SELECT 'af'::text AS ref, pdb_id, target_chembl_id AS target, molecule_chembl_id AS mol,
           array_agg(DISTINCT het_code) AS ligs, max(chembl_inchikey) AS mol_inchikey,
           max(confidence_level) AS af_level, max(best_identity) AS af_identity,
           bool_or(via_variant) AS af_variant, max(pdb_inchikey) AS af_ligand_inchikey
    FROM af_raw GROUP BY 1, 2, 3, 4
    UNION ALL
    SELECT 'bcg', upper(pdb), chembl_id_tar, chembl_id_mol, array_agg(DISTINCT lig),
           max(inchikey), NULL, NULL, NULL, NULL
    FROM bcg_raw GROUP BY 1, 2, 3, 4""",
    "CREATE INDEX ON ref (pdb_id, target, mol)",
    "ANALYZE ref",
    """CREATE TEMP TABLE ref_cov AS
    SELECT f.*, o.lvl, o.identity, o.hq, o.best, o.always_mutated, o.clean, o.activities,
           o.activities_specific, o.activities_hq,
           (SELECT min(p.lvl_all) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)) AS pair_lvl_all,
           (SELECT min(p.lvl_chembl) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)) AS pair_lvl_chembl,
           (SELECT min(least(p.lvl_chembl, p.lvl_bindingdb)) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)) AS pair_lvl_cb,
           (SELECT min(p.lvl_pdbbind) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)) AS pair_lvl_pdbbind,
           (SELECT min(p.lvl_bindingdb) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)) AS pair_lvl_bindingdb,
           COALESCE((SELECT bool_or(p.hq_all) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)), false) AS pair_hq_all,
           COALESCE((SELECT bool_or(p.hq_cb) FROM pairs p WHERE p.pdb_id = f.pdb_id AND p.comp_id = ANY (f.ligs)), false) AS pair_hq_cb,
           EXISTS (SELECT 1 FROM ref b WHERE b.ref = 'bcg' AND b.pdb_id = f.pdb_id AND b.target = f.target AND b.mol = f.mol) AS in_bcg,
           EXISTS (SELECT 1 FROM ref b WHERE b.ref = 'bcg' AND b.pdb_id = f.pdb_id AND b.ligs && f.ligs) AS in_bcg_pair,
           EXISTS (SELECT 1 FROM ref b WHERE b.ref = 'af' AND b.pdb_id = f.pdb_id AND b.target = f.target AND b.mol = f.mol) AS in_af,
           EXISTS (SELECT 1 FROM ref b WHERE b.ref = 'af' AND b.pdb_id = f.pdb_id AND b.ligs && f.ligs) AS in_af_pair,
           EXISTS (SELECT 1 FROM bdb_complex c WHERE c.pdb_id = f.pdb_id
                   AND (c.chembl_id = f.mol OR c.inchikey = f.mol_inchikey)) AS bdb_pair,
           EXISTS (SELECT 1 FROM bdb_complex c JOIN bdb_acc a USING (reactant_set_id)
                   JOIN target_acc ta ON ta.accession = a.accession AND ta.target = f.target
                   WHERE c.pdb_id = f.pdb_id AND (c.chembl_id = f.mol OR c.inchikey = f.mol_inchikey)) AS bdb_triplet,
           EXISTS (SELECT 1 FROM bdb_complex c JOIN bdb_acc a USING (reactant_set_id)
                   JOIN target_acc ta ON ta.accession = a.accession AND ta.target = f.target
                   WHERE c.pdb_id = f.pdb_id AND (c.chembl_id = f.mol OR c.inchikey = f.mol_inchikey)
                     AND c.data_source NOT ILIKE '%chembl%') AS bdb_triplet_own,
           EXISTS (SELECT 1 FROM pb WHERE pb.pdb_id = f.pdb_id AND pb.comp_id = ANY (f.ligs)) AS pdbbind
    FROM ref f LEFT JOIN ours o USING (pdb_id, target, mol)""",
    "ANALYZE ref_cov",
    # First pipeline step that loses a reference triplet LinktotheVast's ChEMBL links miss.
    """CREATE TEMP TABLE ref_class AS
    SELECT c.*,
      CASE
        WHEN c.lvl IS NOT NULL THEN 'found'
        WHEN NOT EXISTS (SELECT 1 FROM pdb_staging.entries e WHERE e.entry_id = c.pdb_id) THEN 'pdb_not_in_release'
        WHEN EXISTS (SELECT 1 FROM unnest(c.ligs) l WHERE l LIKE 'PRD\\_%' OR l LIKE 'CLC\\_%')
             AND NOT EXISTS (SELECT 1 FROM unnest(c.ligs) l WHERE l NOT LIKE 'PRD\\_%' AND l NOT LIKE 'CLC\\_%') THEN 'bird_or_cluster_ligand'
        WHEN NOT EXISTS (SELECT 1 FROM pdb_staging.ligand_instances li WHERE li.entry_id = c.pdb_id AND li.comp_id = ANY (c.ligs))
          THEN 'not_a_nonpolymer_instance'
        WHEN NOT EXISTS (SELECT 1 FROM core.structure_molecule_sources s JOIN core.structure_entries se USING (structure_molecule_id)
                         WHERE s.comp_id = ANY (c.ligs) AND se.pdb_id = c.pdb_id) THEN 'ligand_excluded'
        WHEN NOT EXISTS (SELECT 1 FROM ams m WHERE m.chembl_id = c.mol) THEN 'molecule_not_on_activity_side'
        WHEN NOT EXISTS (SELECT 1 FROM ats t WHERE t.chembl_id = c.target) THEN 'target_not_on_activity_side'
        WHEN NOT EXISTS (SELECT 1 FROM core.activity_entries ae
                         JOIN ams m USING (activity_molecule_id)
                         JOIN ats t USING (activity_target_id)
                         WHERE m.chembl_id = c.mol AND t.chembl_id = c.target) THEN 'no_activity_for_pair'
        WHEN NOT EXISTS (SELECT 1 FROM core.structure_molecule_sources s
                         JOIN derived.molecule_links ml USING (structure_molecule_id)
                         JOIN ams m USING (activity_molecule_id)
                         WHERE s.comp_id = ANY (c.ligs) AND m.chembl_id = c.mol) THEN 'molecule_not_linked'
        WHEN NOT EXISTS (SELECT 1 FROM core.structure_entries se
                         JOIN derived.target_links tl USING (structure_target_id)
                         JOIN ats t USING (activity_target_id)
                         WHERE se.pdb_id = c.pdb_id AND t.chembl_id = c.target) THEN 'target_not_linked'
        ELSE 'ligand_not_touching_linked_chain'
      END AS class
    FROM ref_cov c""",
    "ANALYZE ref_class",
    # Detail for target_not_linked: the best stored alignment between the entry's sequences
    # and the target's.
    """CREATE TEMP TABLE tnl AS
    SELECT c.ref, c.pdb_id, c.target, c.mol,
           (SELECT max(sm.identity) FROM core.structure_entries se
              JOIN core.structure_target_sequences sts USING (structure_target_id)
              JOIN derived.sequence_matches sm ON sm.structure_sequence_id = sts.structure_sequence_id
              JOIN core.activity_target_sequences ats_ ON ats_.activity_sequence_id = sm.activity_sequence_id
              JOIN ats t ON t.activity_target_id = ats_.activity_target_id
             WHERE se.pdb_id = c.pdb_id AND t.chembl_id = c.target) AS best_identity,
           (SELECT max(sm.shorter_coverage) FROM core.structure_entries se
              JOIN core.structure_target_sequences sts USING (structure_target_id)
              JOIN derived.sequence_matches sm ON sm.structure_sequence_id = sts.structure_sequence_id
              JOIN core.activity_target_sequences ats_ ON ats_.activity_sequence_id = sm.activity_sequence_id
              JOIN ats t ON t.activity_target_id = ats_.activity_target_id
             WHERE se.pdb_id = c.pdb_id AND t.chembl_id = c.target AND sm.identity >= 90) AS coverage_at_90
    FROM ref_class c WHERE c.class = 'target_not_linked'""",
]

COV = """count(*) AS triplets,
  count(*) FILTER (WHERE lvl IS NOT NULL) AS ltv_chembl_any,
  count(*) FILTER (WHERE lvl <= 4) AS ltv_chembl_specific,
  count(*) FILTER (WHERE hq) AS ltv_chembl_hq,
  count(*) FILTER (WHERE pair_lvl_all IS NOT NULL) AS ltv_pair_any,
  count(*) FILTER (WHERE pair_lvl_all <= 4) AS ltv_pair_specific,
  count(*) FILTER (WHERE pair_lvl_cb <= 4) AS ltv_pair_specific_cb,
  count(*) FILTER (WHERE pair_hq_all) AS ltv_pair_hq,
  count(*) FILTER (WHERE pair_hq_cb) AS ltv_pair_hq_cb,
  count(*) FILTER (WHERE lvl <= 4 OR pair_lvl_all <= 4) AS ltv_triplet_or_pair_specific,
  count(*) FILTER (WHERE in_af) AS af_triplet,
  count(*) FILTER (WHERE in_af_pair) AS af_pair,
  count(*) FILTER (WHERE in_bcg) AS bcg_triplet,
  count(*) FILTER (WHERE in_bcg_pair) AS bcg_pair,
  count(*) FILTER (WHERE bdb_pair) AS bindingdb_pair,
  count(*) FILTER (WHERE bdb_triplet) AS bindingdb_triplet,
  count(*) FILTER (WHERE bdb_triplet_own) AS bindingdb_triplet_own_curation,
  count(*) FILTER (WHERE pdbbind) AS pdbbind_pair,
  count(*) FILTER (WHERE NOT (lvl IS NOT NULL OR pair_lvl_all IS NOT NULL OR in_bcg OR bdb_pair OR pdbbind)
                   AND ref = 'af') AS af_only,
  count(DISTINCT pdb_id) AS pdb,
  count(DISTINCT pdb_id) FILTER (WHERE lvl <= 4 OR pair_lvl_all <= 4) AS pdb_ltv_specific,
  count(DISTINCT pdb_id) FILTER (WHERE in_bcg_pair) AS pdb_bcg,
  count(DISTINCT pdb_id) FILTER (WHERE bdb_pair) AS pdb_bindingdb,
  count(DISTINCT pdb_id) FILTER (WHERE pdbbind) AS pdb_pdbbind"""

AF_LEVEL = """CASE af_level WHEN 5 THEN 'a identical (InChIKey)' WHEN 4 THEN 'b identical (canonical SMILES)'
  WHEN 3 THEN 'c stereo-free SMILES' WHEN 2 THEN 'd InChI connection + H layer'
  WHEN 1 THEN 'e InChI connection layer' ELSE af_level::text END"""
AF_ID = """CASE WHEN af_identity >= 100 THEN 'a 100' WHEN af_identity >= 95 THEN 'b 95-100'
  WHEN af_identity >= 90 THEN 'c 90-95' ELSE 'd 80-90' END"""
LTV_LEVEL = """CASE lvl WHEN 1 THEN 'identical' WHEN 2 THEN 'processed_identical' WHEN 3 THEN 'stereo_subset'
  WHEN 4 THEN 'stereo_different' WHEN 5 THEN 'scaffold' WHEN 6 THEN 'similar' ELSE 'none' END"""

QUERIES = {
    "ref_totals": """SELECT ref, count(DISTINCT (pdb_id, target, mol)) AS triplets,
        count(DISTINCT pdb_id) AS pdb,
        count(DISTINCT target) AS targets, count(DISTINCT mol) AS molecules,
        count(DISTINCT (pdb_id, l)) AS pdb_ligand_pairs, count(DISTINCT l) AS ligands
        FROM ref, unnest(ligs) l GROUP BY 1 ORDER BY 1""",
    "coverage": f"SELECT ref, {COV} FROM ref_cov GROUP BY 1 ORDER BY 1",
    # ActivityFinder triplets: coverage by AF's molecule level and identity bin.
    "af_by_level": f"SELECT {AF_LEVEL} AS af_level, {COV} FROM ref_cov WHERE ref = 'af' GROUP BY 1 ORDER BY 1",
    "af_by_identity": f"SELECT {AF_ID} AS af_identity, {COV} FROM ref_cov WHERE ref = 'af' GROUP BY 1 ORDER BY 1",
    "af_by_route": f"""SELECT CASE WHEN af_variant THEN 'variant' ELSE 'component only' END AS route, {COV}
        FROM ref_cov WHERE ref = 'af' GROUP BY 1 ORDER BY 1""",
    # Our level for AF triplets, by AF level (the cross table).
    "af_level_vs_ltv_level": f"""SELECT {AF_LEVEL} AS af_level, {LTV_LEVEL} AS ltv_level, count(*)
        FROM ref_cov WHERE ref = 'af' GROUP BY 1, 2, lvl ORDER BY 1, lvl NULLS LAST""",
    "found_quality": """SELECT ref, count(*) AS found, count(*) FILTER (WHERE clean) AS clean,
        count(*) FILTER (WHERE always_mutated) AS always_mutated,
        count(*) FILTER (WHERE identity < 95) AS identity_below_95,
        count(*) FILTER (WHERE lvl = 1) AS identical, count(*) FILTER (WHERE lvl > 1 AND lvl <= 4) AS other_specific,
        count(*) FILTER (WHERE lvl = 5) AS scaffold_only, count(*) FILTER (WHERE lvl = 6) AS similar_only,
        count(*) FILTER (WHERE hq) AS hq,
        sum(activities) AS activities, sum(activities_specific) AS activities_specific,
        sum(activities_hq) AS activities_hq
        FROM ref_cov WHERE lvl IS NOT NULL GROUP BY 1 ORDER BY 1""",
    "found_by_level": f"""SELECT ref, {LTV_LEVEL} AS ltv_level, count(*) AS triplets,
        count(*) FILTER (WHERE hq) AS hq FROM ref_cov WHERE lvl IS NOT NULL
        GROUP BY 1, 2, lvl ORDER BY 1, lvl""",
    # Identical InChIKey in BioChemGraph, but not the same registration hash here: why?
    "bcg_found_not_identical_examples": f"""SELECT ltv_level, string_agg(pdb_id || ' ' ||
          array_to_string(ligs, '/') || ' ' || mol, '; ') AS examples
        FROM (SELECT c.*, {LTV_LEVEL} AS ltv_level,
                     row_number() OVER (PARTITION BY lvl ORDER BY md5(pdb_id || mol)) rn
              FROM ref_cov c WHERE ref = 'bcg' AND lvl > 1) x
        WHERE rn <= 12 GROUP BY 1 ORDER BY 1""",
    "classes": """SELECT ref, class, count(*) AS triplets, count(DISTINCT pdb_id) AS pdb,
        count(*) FILTER (WHERE pair_lvl_all <= 4) AS pair_linked_specific_other_way
        FROM ref_class GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    "af_classes_by_level": f"""SELECT class, {AF_LEVEL} AS af_level, count(*) FROM ref_class
        WHERE ref = 'af' AND class <> 'found' GROUP BY 1, 2 ORDER BY 1, 2""",
    "af_classes_by_identity": f"""SELECT class, {AF_ID} AS af_identity, count(*) FROM ref_class
        WHERE ref = 'af' AND class <> 'found' GROUP BY 1, 2 ORDER BY 1, 2""",
    "classes_by_method": """SELECT ref, class, coalesce(e.experimental_method, '(not in release)') AS method, count(*)
        FROM ref_class c LEFT JOIN pdb_staging.entries e ON e.entry_id = c.pdb_id
        WHERE class <> 'found' GROUP BY 1, 2, 3 ORDER BY 1, 4 DESC""",
    "target_not_linked_detail": """SELECT ref,
        CASE WHEN best_identity IS NULL THEN 'no stored alignment (<70 % identity or <50 % coverage)'
             WHEN best_identity >= 90 THEN 'identity >= 90, coverage < 70 (or E-value)'
             WHEN best_identity >= 80 THEN 'identity 80-90'
             ELSE 'identity 70-80' END AS why, count(*), count(DISTINCT target) AS targets
        FROM tnl GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    "target_not_linked_top_targets": """SELECT n.ref, n.target, t.pref_name, count(*) AS triplets,
        round(max(n.best_identity), 1) AS best_identity, round(max(n.coverage_at_90), 1) AS coverage_at_90
        FROM tnl n LEFT JOIN (SELECT DISTINCT chembl_id, pref_name FROM core.activity_targets
                              WHERE variant_number IS NULL) t ON t.chembl_id = n.target
        GROUP BY 1, 2, 3 ORDER BY 1, 4 DESC""",
    "molecule_not_linked_detail": """SELECT c.ref,
        CASE WHEN sm.inchikey = am.inchikey THEN 'same InChIKey'
             WHEN split_part(sm.inchikey, '-', 1) = split_part(am.inchikey, '-', 1) THEN 'same InChIKey skeleton, other stereo/protonation layer'
             ELSE 'different skeleton' END AS why, count(DISTINCT (c.pdb_id, c.target, c.mol)) AS triplets
        FROM ref_class c
        JOIN core.structure_molecule_sources s ON s.comp_id = ANY (c.ligs)
        JOIN core.structure_molecules sm USING (structure_molecule_id)
        JOIN ams m ON m.chembl_id = c.mol
        JOIN core.activity_molecules am ON am.activity_molecule_id = m.activity_molecule_id
        WHERE c.class = 'molecule_not_linked' GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    # ActivityFinder builds its ligand from the coordinates: is it the CCD component?
    "af_molecule_not_linked_vs_ccd": f"""SELECT {AF_LEVEL} AS af_level,
        CASE WHEN sm.inchikey IS NULL THEN 'CCD code not registered'
             WHEN sm.inchikey = c.af_ligand_inchikey THEN 'AF ligand is the CCD component'
             WHEN left(sm.inchikey, 14) = left(c.af_ligand_inchikey, 14)
               THEN 'AF ligand: same skeleton, other stereo or protonation'
             ELSE 'AF ligand is another molecule (several residues, adduct)' END AS why,
        count(*) AS triplets, string_agg(DISTINCT c.pdb_id || ':' || c.ligs[1], ' ') AS examples
        FROM ref_class c
        LEFT JOIN core.structure_molecule_sources s ON s.comp_id = c.ligs[1]
        LEFT JOIN core.structure_molecules sm USING (structure_molecule_id)
        WHERE c.ref = 'af' AND c.class = 'molecule_not_linked' GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    # Same standard InChIKey on both sides, but no molecule link at levels 1-4 (any source).
    "same_inchikey_not_specific": """WITH p AS (
          SELECT sm.structure_molecule_id, am.activity_molecule_id, am.source,
                 (SELECT min(ml.molecule_link_type_id) FROM derived.molecule_links ml
                   WHERE ml.structure_molecule_id = sm.structure_molecule_id
                     AND ml.activity_molecule_id = am.activity_molecule_id) AS lvl
          FROM core.structure_molecules sm JOIN core.activity_molecules am USING (inchikey))
        SELECT p.source, count(DISTINCT (p.structure_molecule_id, p.activity_molecule_id)) AS pairs,
               count(DISTINCT (p.structure_molecule_id, p.activity_molecule_id)) FILTER (WHERE lvl = 1) AS identical,
               count(DISTINCT (p.structure_molecule_id, p.activity_molecule_id)) FILTER (WHERE lvl BETWEEN 2 AND 4) AS other_specific,
               count(DISTINCT (p.structure_molecule_id, p.activity_molecule_id)) FILTER (WHERE lvl >= 5) AS scaffold_only,
               count(DISTINCT (p.structure_molecule_id, p.activity_molecule_id)) FILTER (WHERE lvl IS NULL) AS not_linked,
               string_agg(DISTINCT s.comp_id, ' ') FILTER (WHERE lvl IS NULL OR lvl >= 5) AS ccd
        FROM p JOIN core.structure_molecule_sources s USING (structure_molecule_id)
        GROUP BY 1 ORDER BY 1""",
    "molecule_not_linked_examples": """SELECT ref, pdb_id, ligs, mol, target FROM (
        SELECT c.*, row_number() OVER (PARTITION BY ref ORDER BY md5(pdb_id || mol)) rn
        FROM ref_class c WHERE class = 'molecule_not_linked') x WHERE rn <= 15""",
    "ligand_excluded_detail": """SELECT c.ref,
        CASE WHEN u.status IS NOT NULL THEN 'unwanted list: ' || u.status
             WHEN NOT EXISTS (SELECT 1 FROM core.structure_molecule_sources s WHERE s.comp_id = ANY (c.ligs))
               THEN 'no linkable part (counter-ion, unwanted part) or not registered'
             ELSE 'molecule present, no entry in this PDB entry' END AS why,
        count(*), string_agg(DISTINCT c.ligs[1], ' ') AS ligands
        FROM ref_class c LEFT JOIN pdb_staging.unwanted_ligands u ON u.het_code = c.ligs[1]
        WHERE c.class = 'ligand_excluded' GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    "not_instance_top": """SELECT ref, ligs[1] AS lig, count(*) FROM ref_class
        WHERE class = 'not_a_nonpolymer_instance' GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    "contact_examples": """SELECT ref, pdb_id, ligs, mol, target FROM (
        SELECT c.*, row_number() OVER (PARTITION BY ref ORDER BY md5(pdb_id || mol)) rn
        FROM ref_class c WHERE class = 'ligand_not_touching_linked_chain') x WHERE rn <= 15""",
    "no_activity_examples": """SELECT ref, pdb_id, ligs, mol, target FROM (
        SELECT c.*, row_number() OVER (PARTITION BY ref ORDER BY md5(pdb_id || mol)) rn
        FROM ref_class c WHERE class IN ('no_activity_for_pair', 'molecule_not_on_activity_side',
                                         'target_not_on_activity_side')) x WHERE rn <= 15""",
    "examples_by_class": """SELECT ref, class, string_agg(pdb_id || ' ' || array_to_string(ligs, '/') || ' ' || mol || ' ' || target, '; ')
        FROM (SELECT c.*, row_number() OVER (PARTITION BY ref, class ORDER BY md5(pdb_id || mol)) rn
              FROM ref_class c WHERE class <> 'found') x WHERE rn <= 8 GROUP BY 1, 2 ORDER BY 1, 2""",
    # Missed triplets whose (PDB entry, ligand) pair another source links.
    "missed_pair_linked": """SELECT ref,
        count(*) FILTER (WHERE class <> 'found') AS missed,
        count(*) FILTER (WHERE class <> 'found' AND pair_lvl_all <= 4) AS pair_specific_any_source,
        count(*) FILTER (WHERE class <> 'found' AND pair_lvl_pdbbind <= 4) AS pair_specific_pdbbind,
        count(*) FILTER (WHERE class <> 'found' AND pair_lvl_bindingdb <= 4) AS pair_specific_bindingdb,
        count(*) FILTER (WHERE class <> 'found' AND pair_lvl_chembl <= 4) AS pair_specific_chembl_other_target,
        count(*) FILTER (WHERE class <> 'found' AND pair_hq_all) AS pair_hq_any_source
        FROM ref_class GROUP BY 1 ORDER BY 1""",
    # Found by both resources, but with a binding-site mutation in every link.
    "found_mutated_top_targets": """SELECT c.ref, c.target, t.pref_name, count(*) FROM ref_class c
        JOIN (SELECT DISTINCT chembl_id, pref_name FROM core.activity_targets WHERE variant_number IS NULL) t
          ON t.chembl_id = c.target
        WHERE class = 'found' AND always_mutated GROUP BY 1, 2, 3 ORDER BY 1, 4 DESC""",
    # Shared triplets of ActivityFinder and BioChemGraph.
    "af_bcg_overlap": """SELECT
        (SELECT count(*) FROM ref WHERE ref = 'af') AS af,
        (SELECT count(*) FROM ref WHERE ref = 'bcg') AS bcg,
        (SELECT count(*) FROM ref_cov WHERE ref = 'af' AND in_bcg) AS both_,
        (SELECT count(*) FROM ref_cov WHERE ref = 'bcg' AND in_af) AS both_check,
        (SELECT count(*) FROM ref_cov WHERE ref = 'af' AND in_bcg AND lvl IS NOT NULL) AS all_three,
        (SELECT count(*) FROM ref_cov WHERE ref = 'af' AND in_bcg AND lvl <= 4) AS all_three_specific""",
    # LinktotheVast's ChEMBL triplets over X-ray structures that ActivityFinder lacks.
    "ltv_beyond_af": """WITH o AS (SELECT o.* FROM ours o JOIN pdb_staging.entries e ON e.entry_id = o.pdb_id
                                   WHERE e.experimental_method = 'X-ray')
        SELECT count(*) FILTER (WHERE lvl <= 4) AS ltv_xray_specific,
               count(*) FILTER (WHERE lvl <= 4 AND NOT EXISTS (SELECT 1 FROM ref f WHERE f.ref = 'af'
                    AND f.pdb_id = o.pdb_id AND f.target = o.target AND f.mol = o.mol)) AS not_in_af,
               count(*) FILTER (WHERE hq) AS ltv_xray_hq,
               count(*) FILTER (WHERE hq AND NOT EXISTS (SELECT 1 FROM ref f WHERE f.ref = 'af'
                    AND f.pdb_id = o.pdb_id AND f.target = o.target AND f.mol = o.mol)) AS hq_not_in_af,
               count(*) FILTER (WHERE lvl <= 4 AND NOT EXISTS (SELECT 1 FROM ref f WHERE f.ref = 'af'
                    AND f.pdb_id = o.pdb_id)) AS specific_pdb_not_in_af,
               count(DISTINCT pdb_id) FILTER (WHERE lvl <= 4 AND pdb_id NOT IN (SELECT pdb_id FROM ref WHERE ref = 'af')) AS pdb_entries_not_in_af,
               count(DISTINCT pdb_id) FILTER (WHERE lvl <= 4 AND pdb_id NOT IN (SELECT pdb_id FROM ref WHERE ref = 'af')
                    AND pdb_id IN (SELECT entry_id FROM pdb_staging.entries WHERE initial_release_date > '2025-04-25')) AS pdb_released_after_af
        FROM o""",
    # How many activities stand behind a reference triplet, per resource.
    "bcg_full_activities": """SELECT count(*) AS rows, count(DISTINCT (upper(pdb), chembl_id_tar, chembl_id_mol)) AS triplets,
        count(*) FILTER (WHERE pchembl_value IS NOT NULL) AS with_pchembl FROM bcg_full""",
}


def copy_tsv(conn, table: str, path: Path, columns: list[str], mapper=None) -> None:
    raw = conn.connection.dbapi_connection
    with raw.cursor() as cur, path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        with cur.copy(f"COPY {table} ({', '.join(columns)}) FROM STDIN") as copy:
            for row in reader:
                copy.write_row(mapper(row) if mapper else [row[c] or None for c in columns])


def rows(result) -> list[dict]:
    return [
        {k: (float(v) if hasattr(v, "is_finite") else v) for k, v in row._mapping.items()}
        for row in result
    ]


def main() -> None:
    database = sys.argv[1] if len(sys.argv) > 1 else "linker"
    url = make_url(str(get_settings().database_url)).set(database=database)
    out: dict = {}
    with create_engine(url).connect() as conn:
        for sql in SETUP + LOAD:
            t0 = time.time()
            conn.execute(text(sql))
            print(f"setup {time.time() - t0:.0f} s: {' '.join(sql.split()[:4])}", file=sys.stderr)
        af_cols = [
            "pdb_id",
            "het_code",
            "pdb_inchikey",
            "molecule_chembl_id",
            "chembl_inchikey",
            "target_chembl_id",
            "confidence_level",
            "level_name",
            "best_identity",
            "via_component",
            "via_variant",
        ]
        copy_tsv(conn, "af_raw", AF, af_cols)
        copy_tsv(
            conn,
            "bcg_raw",
            BCG / "bioactivity_report_simple.tsv",
            [
                "pdb",
                "chain",
                "uniprot",
                "lig",
                "bmid",
                "inchikey",
                "chembl_id_mol",
                "chembl_id_tar",
            ],
            lambda r: [
                r[c] or None
                for c in [
                    "PDB",
                    "CHAIN",
                    "UNIPROT",
                    "LIG",
                    "BMID",
                    "INCHIKEY",
                    "CHEMBL_ID_MOL",
                    "CHEMBL_ID_TAR",
                ]
            ],
        )
        copy_tsv(
            conn,
            "bcg_full",
            BCG / "bioactivity_report_full.tsv",
            [
                "pdb",
                "lig",
                "chembl_id_mol",
                "chembl_id_tar",
                "pchembl_value",
                "assay_id",
                "standard_type",
                "standard_value",
            ],
            lambda r: [
                r[c] or None
                for c in [
                    "PDB",
                    "LIG",
                    "CHEMBL_ID_MOL",
                    "CHEMBL_ID_TAR",
                    "PCHEMBL_VALUE",
                    "ASSAY_ID",
                    "STANDARD_TYPE",
                    "STANDARD_VALUE",
                ]
            ],
        )
        for sql in REFERENCE:
            t0 = time.time()
            conn.execute(text(sql))
            print(
                f"reference {time.time() - t0:.0f} s: {' '.join(sql.split()[:4])}", file=sys.stderr
            )
        for name, sql in QUERIES.items():
            t0 = time.time()
            out[name] = rows(conn.execute(text(sql)))
            print(f"{name} {time.time() - t0:.0f} s", file=sys.stderr)
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"compare_triplets_{database}.json"
    path.write_text(json.dumps(out, indent=1, default=str))
    for name, value in out.items():
        print("==", name)
        for row in value:
            print("  ", row)


if __name__ == "__main__":
    main()
