"""PDBbind vs ChEMBL on PDBbind's own complexes: where values disagree, and where they agree
although ChEMBL's link is weak.

Follow-up to docs/reports/pdbbind-integration-report-2026-12-03.md §4.3 (2026-12-07).

Same document: PDBbind's reference is "<pdb>.pdf", i.e. the primary citation of that PDB
entry; its DOI / PubMed ID (pdb_staging.entries) is matched to core.activity_documents.

Values are compared on the standardized nM value (|log10 ratio| < 0.002 = exact, < 0.05 = same
number up to reported precision), not on pChEMBL: ChEMBL's stored pChEMBL is off by 0.01 from
round(-log10(M), 2) for 2.7 % of its values, so a pChEMBL comparison misses identical numbers.

Run from the repo root: uv run python paper/analysis/pdbbind_chembl_values.py (copy of the 2026-12-07
analysis with session temp tables instead of public.pc_* and D19 link-type names)
Writes values_disagree.csv, values_agree_weak_link.csv and summary.json next to this file.
Working tables pc_* are dropped at the end.
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sqlalchemy import text

from linktothevast.config import get_settings
from linktothevast.db import make_engine, require_url

HERE = Path("data/builds/paper_2026-12-15/pdbbind_chembl_values")
EXACT = 0.002  # |log10(chembl / pdbbind)|
PRECISION = 0.05
LEVEL = {
    1: "identical",
    2: "processed_identical",
    3: "stereo_subset",
    4: "stereo_different",
    5: "scaffold",
    6: "similar",
}
WEAK_SEQ = """(c.identity < 95 OR c.has_site_mutation OR coalesce(c.site_coverage, 0) < 1
               OR c.n_matched_activity_sequences < c.n_activity_sequences)"""

SETUP = [
    "DROP TABLE IF EXISTS pc_pb, pc_docs, pc_refdoc, pc_cl, pc_cv, pc_docact",
    # PDBbind activities, the entry its reference PDF names, and that entry's citation.
    r"""CREATE TEMP TABLE pc_pb AS
    SELECT e.activity_entry_id AS pb_entry, e.pdbbind_pdb_id, x.comp_id, x.standard_type AS pb_type,
           x.standard_relation AS pb_relation, x.standard_value AS pb_value_nm,
           x.pchembl_value AS pb_p, a.affinity AS pb_affinity, a.note AS pb_note,
           a.reference AS pb_reference, upper(regexp_replace(a.reference, '\.pdf$', '')) AS ref_pdb,
           en.doi AS ref_doi, en.pubmed_id AS ref_pubmed_id
    FROM core.activity_entries e
    JOIN core.activity_entry_details x USING (activity_entry_id)
    JOIN pdbbind_staging.affinities a ON a.pdb_id = e.pdbbind_pdb_id AND a.skip_reason IS NULL
    LEFT JOIN pdb_staging.entries en
      ON en.entry_id = upper(regexp_replace(a.reference, '\.pdf$', ''))
    WHERE e.source = 'pdbbind'""",
    """CREATE TEMP TABLE pc_docs AS
    SELECT activity_document_id, lower(doi) AS ldoi, pubmed_id, chembl_id AS doc_chembl_id,
           year AS doc_year
    FROM core.activity_documents""",
    "CREATE INDEX ON pc_docs (ldoi)",
    "CREATE INDEX ON pc_docs (pubmed_id)",
    """CREATE TEMP TABLE pc_refdoc AS
    SELECT p.pb_entry, d.activity_document_id
    FROM pc_pb p JOIN pc_docs d ON d.ldoi = lower(p.ref_doi)
    UNION
    SELECT p.pb_entry, d.activity_document_id
    FROM pc_pb p JOIN pc_docs d ON d.pubmed_id = p.ref_pubmed_id""",
    "CREATE INDEX ON pc_refdoc (pb_entry, activity_document_id)",
    # ChEMBL links on the copies PDBbind links to in its own entry: one row per (PDBbind
    # activity, ChEMBL activity), from the copy with the strongest link.
    """CREATE TEMP TABLE pc_cl AS
    WITH self AS (
      SELECT copy, pb_entry, pb_lvl, structure_molecule_id, structure_target_id FROM (
        SELECT structure_ligand_instance_id AS copy, activity_entry_id AS pb_entry,
               molecule_link_type_id AS pb_lvl, structure_molecule_id, structure_target_id,
               min(molecule_link_type_id) OVER (PARTITION BY activity_entry_id) AS best_lvl
        FROM derived.entry_link_details
        WHERE activity_source = 'pdbbind' AND pdb_id = pdbbind_pdb_id) x
      WHERE pb_lvl = best_lvl)
    SELECT DISTINCT ON (s.pb_entry, d.activity_entry_id)
           s.pb_entry, s.pb_lvl, d.activity_entry_id, d.chembl_activity_id,
           d.ligand_auth_asym_id, d.ligand_auth_seq_id, d.structure_molecule_id,
           d.structure_ligand_instance_id AS copy, d.structure_sequence_id, d.is_covalent,
           d.structure_target_id, d.molecule_link_type_id AS lvl, d.subset_direction,
           d.activity_molecule_id, d.activity_target_id, d.target_type, d.identity,
           d.shorter_coverage, d.best_pair_identity, d.compared_pairs,
           d.n_matched_structure_sequences, d.n_structure_sequences,
           d.n_matched_activity_sequences, d.n_activity_sequences, d.n_site_residues,
           d.n_site_identical, d.n_site_substituted, d.n_site_gaps, d.n_site_unaligned,
           d.site_coverage, d.has_site_mutation, d.site_mutations, d.target_rank, d.is_best_link
    FROM self s
    JOIN derived.entry_link_details d
      ON d.structure_ligand_instance_id = s.copy AND d.activity_source = 'chembl'
     -- levels 1-5 as before level 6 (2026-12-15): a similar molecule is another compound
     AND d.molecule_link_type_id <= 5
    ORDER BY s.pb_entry, d.activity_entry_id, d.molecule_link_type_id, d.has_site_mutation,
             d.site_coverage DESC NULLS LAST, d.identity DESC, d.entry_link_id""",
    "CREATE INDEX ON pc_cl (pb_entry, activity_entry_id)",
    """CREATE TEMP TABLE pc_cv AS
    SELECT c.*, x.standard_type AS c_type, x.standard_relation AS c_relation,
           x.standard_value AS c_value_nm, x.standard_units AS c_units, x.pchembl_value AS c_p,
           x.type || x.relation || x.value::float || coalesce(' ' || x.units, '') AS c_published,
           x.data_validity_comment AS c_validity_comment, x.activity_document_id,
           d.doc_chembl_id, d.doc_year, s.chembl_id AS assay_chembl_id,
           s.confidence_score, s.description AS assay_description,
           t.name AS chembl_target_name, t.organism AS chembl_target_organism,
           (r.activity_document_id IS NOT NULL) AS same_doc
    FROM pc_cl c
    JOIN core.activity_entry_details x USING (activity_entry_id)
    LEFT JOIN pc_docs d USING (activity_document_id)
    LEFT JOIN core.activity_assays s USING (activity_assay_id)
    JOIN core.activity_targets t ON t.activity_target_id = c.activity_target_id
    LEFT JOIN pc_refdoc r
      ON r.pb_entry = c.pb_entry AND r.activity_document_id = x.activity_document_id""",
    "CREATE INDEX ON pc_cv (pb_entry)",
    # Every ChEMBL activity of the reference paper, whether or not it links to the complex.
    """CREATE TEMP TABLE pc_docact AS
    WITH selfm AS (
      -- The ligand PDBbind measured: its self-links at their best molecule level.
      SELECT DISTINCT ON (activity_entry_id) activity_entry_id AS pb_entry,
             structure_molecule_id, structure_target_id
      FROM derived.entry_link_details
      WHERE activity_source = 'pdbbind' AND pdb_id = pdbbind_pdb_id
      ORDER BY activity_entry_id, molecule_link_type_id, structure_molecule_id)
    SELECT r.pb_entry, e.activity_entry_id, e.chembl_activity_id, x.standard_type AS c_type,
           x.standard_relation AS c_relation, x.standard_value AS c_value_nm,
           x.standard_units AS c_units,
           x.type || x.relation || x.value::float || coalesce(' ' || x.units, '') AS c_published,
           e.activity_molecule_id, e.activity_target_id, s.structure_molecule_id,
           s.structure_target_id, ml.molecule_link_type_id AS mol_lvl,
           (tl.structure_target_id IS NOT NULL) AS target_linked,
           tl.best_identity AS target_link_identity,
           (c.activity_entry_id IS NOT NULL) AS entry_linked,
           t.name AS chembl_target_name, t.organism AS chembl_target_organism,
           a.chembl_id AS assay_chembl_id, a.confidence_score, a.description AS assay_description,
           d.doc_chembl_id, d.doc_year
    FROM pc_refdoc r
    JOIN core.activity_entry_details x ON x.activity_document_id = r.activity_document_id
    JOIN core.activity_entries e ON e.activity_entry_id = x.activity_entry_id
    JOIN core.activity_targets t ON t.activity_target_id = e.activity_target_id
    LEFT JOIN core.activity_assays a ON a.activity_assay_id = x.activity_assay_id
    LEFT JOIN pc_docs d ON d.activity_document_id = x.activity_document_id
    LEFT JOIN selfm s ON s.pb_entry = r.pb_entry
    LEFT JOIN derived.molecule_links ml
      ON ml.structure_molecule_id = s.structure_molecule_id
     AND ml.activity_molecule_id = e.activity_molecule_id
    LEFT JOIN derived.target_links tl
      ON tl.structure_target_id = s.structure_target_id
     AND tl.activity_target_id = e.activity_target_id
    LEFT JOIN pc_cl c
      ON c.pb_entry = r.pb_entry AND c.activity_entry_id = e.activity_entry_id""",
    "CREATE INDEX ON pc_docact (pb_entry)",
    "ANALYZE pc_pb",
    "ANALYZE pc_refdoc",
    "ANALYZE pc_cv",
    "ANALYZE pc_docact",
]

DL = "abs(log({c} / p.pb_value_nm))"  # |log10 ratio|; log() is base 10 in PostgreSQL

# --- Question 1 ------------------------------------------------------------------------------
# One row per PDBbind complex that either is in the §4.3 universe (ChEMBL has a pChEMBL value of
# the same endpoint at `identical`) without an exact value match, or has linked `identical`
# ChEMBL activities from its own paper none of which is the same measurement.
Q1 = f"""
WITH lvl1 AS (
  SELECT c.*, {DL.format(c="c.c_value_nm")} AS dl
  FROM pc_pb p JOIN pc_cv c USING (pb_entry)
  WHERE c.lvl = 1 AND c.c_units = 'nM' AND c.c_value_nm > 0 AND p.pb_value_nm > 0),
per AS (
  SELECT p.pb_entry,
    bool_or(l.c_type = p.pb_type AND l.c_p IS NOT NULL) AND p.pb_p IS NOT NULL AS in_universe,
    bool_or(l.c_type = p.pb_type AND l.c_p IS NOT NULL AND l.dl < {EXACT}) AS exact_p,
    bool_or(l.c_type = p.pb_type AND l.c_relation = p.pb_relation AND l.dl < {EXACT}) AS exact_any,
    bool_or(l.same_doc) AS doc_linked_lvl1,
    bool_or(l.same_doc AND l.c_type = p.pb_type) AS doc_same_type,
    bool_or(l.same_doc AND l.c_type = p.pb_type AND l.c_relation = p.pb_relation
            AND l.dl < {EXACT}) AS doc_exact,
    count(DISTINCT l.activity_entry_id) FILTER (WHERE l.c_type = p.pb_type AND l.c_p IS NOT NULL)
      AS n_chembl_same_type,
    count(DISTINCT l.activity_document_id) FILTER (WHERE l.c_type = p.pb_type
      AND l.c_p IS NOT NULL) AS n_chembl_docs_same_type,
    count(DISTINCT l.activity_entry_id) FILTER (WHERE l.same_doc) AS n_doc_linked_lvl1
  FROM pc_pb p JOIN lvl1 l USING (pb_entry)
  WHERE l.pb_lvl = 1
  GROUP BY p.pb_entry, p.pb_p),
sel AS (
  SELECT * FROM per
  WHERE (in_universe AND NOT exact_p) OR (doc_linked_lvl1 AND NOT coalesce(doc_exact, false))),
closest AS (
  SELECT DISTINCT ON (l.pb_entry) l.pb_entry, l.chembl_activity_id, l.c_published, l.c_value_nm,
         l.dl, l.doc_chembl_id, l.chembl_target_name, l.identity
  FROM lvl1 l JOIN pc_pb p USING (pb_entry)
  WHERE l.c_type = p.pb_type AND l.c_p IS NOT NULL
  ORDER BY l.pb_entry, l.dl, l.chembl_activity_id),
closest_doc AS (
  SELECT DISTINCT ON (l.pb_entry) l.pb_entry, l.chembl_activity_id, l.c_relation, l.c_published,
         l.c_value_nm, log(l.c_value_nm / p.pb_value_nm) AS signed_dl, l.dl, l.assay_chembl_id,
         l.c_p, l.c_validity_comment,
         l.assay_description, l.confidence_score, l.chembl_target_name, l.identity,
         l.has_site_mutation, l.site_mutations
  FROM lvl1 l JOIN pc_pb p USING (pb_entry)
  WHERE l.same_doc AND l.c_type = p.pb_type
  ORDER BY l.pb_entry, l.dl, l.chembl_activity_id),
doc_vals AS (
  SELECT l.pb_entry,
    count(DISTINCT round(l.c_value_nm::numeric, 6)) FILTER (WHERE l.c_type = p.pb_type)
      AS n_doc_distinct_values_same_type,
    string_agg(l.chembl_activity_id || ' ' || l.c_type || l.c_relation
               || round(l.c_value_nm::numeric, 3)::float || 'nM [' || l.chembl_target_name || ', '
               || round(l.identity::numeric, 1) || '%]', '; '
               ORDER BY l.c_type <> p.pb_type, l.dl, l.chembl_activity_id) AS doc_values
  FROM lvl1 l JOIN pc_pb p USING (pb_entry)
  WHERE l.same_doc GROUP BY l.pb_entry),
-- Where else does PDBbind's number appear in the paper (ChEMBL, any link state)?
elsewhere AS (
  SELECT da.pb_entry,
    string_agg(DISTINCT da.chembl_activity_id || ' ' || da.c_type, '; ')
      FILTER (WHERE da.c_type <> p.pb_type AND coalesce(da.mol_lvl, 9) = 1) AS as_other_type,
    string_agg(DISTINCT da.chembl_activity_id || ' ' || coalesce(
      CASE da.mol_lvl WHEN 2 THEN 'parent' WHEN 3 THEN 'set_subset' WHEN 4 THEN 'stereo_different'
                      WHEN 5 THEN 'scaffold' END, 'not linked'), '; ')
      FILTER (WHERE da.c_type = p.pb_type AND coalesce(da.mol_lvl, 9) <> 1) AS for_other_molecule,
    string_agg(DISTINCT da.chembl_activity_id || ' ' || da.chembl_target_name, '; ')
      FILTER (WHERE da.c_type = p.pb_type AND da.mol_lvl = 1 AND NOT da.entry_linked)
      AS for_unlinked_target
  FROM pc_docact da JOIN pc_pb p USING (pb_entry)
  WHERE da.c_units = 'nM' AND da.c_value_nm > 0 AND p.pb_value_nm > 0
    AND {DL.format(c="da.c_value_nm")} < {EXACT}
  GROUP BY da.pb_entry),
paper AS (SELECT pb_entry, count(*) AS n_doc_activities,
                 count(*) FILTER (WHERE mol_lvl = 1) AS n_doc_activities_same_molecule
          FROM pc_docact GROUP BY pb_entry)
SELECT p.pdbbind_pdb_id, p.comp_id, p.pb_affinity, p.pb_type, p.pb_relation,
       p.pb_value_nm::float AS pb_value_nm, p.pb_p::float AS pb_pchembl, p.pb_note,
       p.pb_reference, p.ref_doi, p.ref_pubmed_id,
       (SELECT string_agg(DISTINCT d.doc_chembl_id, ' ') FROM pc_refdoc r
          JOIN pc_docs d USING (activity_document_id) WHERE r.pb_entry = p.pb_entry)
         AS ref_chembl_doc,
       s.in_universe AS in_77pct_comparison, s.exact_p AS agrees_with_other_chembl_value,
       s.n_chembl_same_type, s.n_chembl_docs_same_type,
       cl.chembl_activity_id AS closest_chembl_activity_id, cl.c_published AS closest_published,
       cl.c_value_nm::float AS closest_value_nm,
       round(cl.dl::numeric, 3)::float AS closest_abs_dlog,
       cl.doc_chembl_id AS closest_doc, cl.chembl_target_name AS closest_target,
       s.doc_linked_lvl1 AS paper_has_linked_identical_activities, s.n_doc_linked_lvl1,
       dv.n_doc_distinct_values_same_type,
       cd.chembl_activity_id AS doc_closest_chembl_activity_id,
       cd.c_relation AS doc_closest_relation, cd.c_published AS doc_closest_published,
       cd.c_p::float AS doc_closest_pchembl, cd.c_validity_comment AS doc_closest_validity_comment,
       cd.c_value_nm::float AS doc_closest_value_nm,
       round(cd.signed_dl::numeric, 4)::float AS doc_closest_dlog,
       cd.assay_chembl_id AS doc_closest_assay, cd.confidence_score AS doc_closest_confidence,
       cd.assay_description AS doc_closest_assay_description,
       cd.chembl_target_name AS doc_closest_target, cd.identity::float AS doc_closest_identity,
       cd.site_mutations AS doc_closest_site_mutations, dv.doc_values,
       e.as_other_type AS pb_value_in_paper_as_other_endpoint,
       e.for_other_molecule AS pb_value_in_paper_for_other_molecule,
       e.for_unlinked_target AS pb_value_in_paper_for_unlinked_target,
       pa.n_doc_activities, pa.n_doc_activities_same_molecule,
       (p.ref_doi IS NOT NULL OR p.ref_pubmed_id IS NOT NULL) AS has_citation,
       EXISTS (SELECT 1 FROM pc_refdoc r WHERE r.pb_entry = p.pb_entry) AS paper_in_chembl,
       s.doc_same_type, s.exact_any
FROM sel s
JOIN pc_pb p USING (pb_entry)
LEFT JOIN closest cl USING (pb_entry)
LEFT JOIN closest_doc cd USING (pb_entry)
LEFT JOIN doc_vals dv USING (pb_entry)
LEFT JOIN elsewhere e USING (pb_entry)
LEFT JOIN paper pa USING (pb_entry)
ORDER BY p.pdbbind_pdb_id"""


def q1_category(r: dict) -> str:
    if r["doc_same_type"]:
        d = abs(r["doc_closest_dlog"])
        if r["doc_closest_relation"] != r["pb_relation"]:
            if d < EXACT:
                return "same paper: same number, different qualifier (=, <, >, ~)"
            return "same paper: different number and qualifier"
        if d < EXACT:
            return "same paper: same number, ChEMBL without pChEMBL (validity comment)"
        if d < PRECISION:
            return "same paper: same number, other precision"
        if abs(d - 3) < PRECISION or abs(d - 6) < PRECISION:
            return "same paper: off by 1000x (unit)"
        if r["n_doc_distinct_values_same_type"] > 1:
            return "same paper: several ChEMBL values, none PDBbind's"
        return "same paper: one ChEMBL value, a different one"
    if r["paper_has_linked_identical_activities"]:
        if r["pb_value_in_paper_as_other_endpoint"]:
            return "same paper: same number, other endpoint (e.g. Ki vs Kd)"
        return "same paper: ChEMBL has only other endpoints, other numbers"
    if r["paper_in_chembl"]:
        return "paper in ChEMBL, no identical-molecule activity linked to the complex"
    if r["has_citation"]:
        return "paper not in ChEMBL (values from other papers)"
    return "no citation for the reference entry"


def q1_bin(d: float | None) -> str:
    if d is None:
        return ""
    if d < EXACT:
        return "exact"
    if d < PRECISION:
        return "precision (<0.05)"
    if d < 0.3:
        return "<0.3"
    if d < 1:
        return "0.3-1"
    if abs(d - 3) < PRECISION or abs(d - 6) < PRECISION:
        return "1000x"
    return ">=1"


# --- Question 2 ------------------------------------------------------------------------------
# Agreeing ChEMBL activities (same endpoint, '=', value within reported precision) for PDBbind
# complexes that have no agreeing link that is strong (identical molecule and a clean target
# match). Linked pairs from any paper, plus same-paper activities that don't link at all.
Q2 = f"""
WITH ag AS (
  SELECT c.pb_entry, c.activity_entry_id, c.chembl_activity_id, true AS entry_linked,
         c.lvl, c.subset_direction, c.identity, c.shorter_coverage, c.best_pair_identity,
         c.compared_pairs, c.target_type, c.n_matched_structure_sequences, c.n_structure_sequences,
         c.n_matched_activity_sequences, c.n_activity_sequences, c.n_site_residues,
         c.n_site_identical, c.n_site_substituted, c.n_site_gaps, c.n_site_unaligned,
         c.site_coverage, c.has_site_mutation, c.site_mutations, c.target_rank, c.is_best_link,
         NULL::float AS target_link_identity, NULL::float AS best_hit_identity,
         NULL::float AS best_hit_coverage, c.c_published, c.c_value_nm,
         {DL.format(c="c.c_value_nm")} AS dl, c.same_doc, c.doc_chembl_id, c.doc_year,
         c.assay_chembl_id, c.confidence_score, c.assay_description, c.chembl_target_name,
         c.chembl_target_organism, c.c_validity_comment, c.activity_molecule_id,
         c.structure_molecule_id, c.lvl > 1 AS weak_ligand, {WEAK_SEQ} AS weak_sequence
  FROM pc_cv c JOIN pc_pb p USING (pb_entry)
  WHERE c.c_type = p.pb_type AND c.c_relation = '=' AND p.pb_relation = '='
    AND c.c_units = 'nM' AND c.c_value_nm > 0 AND p.pb_value_nm > 0
    AND {DL.format(c="c.c_value_nm")} < {PRECISION}
  UNION ALL
  SELECT da.pb_entry, da.activity_entry_id, da.chembl_activity_id, false, da.mol_lvl, NULL,
         NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
         NULL, NULL, NULL, NULL, NULL, da.target_link_identity, h.identity, h.shorter_coverage,
         da.c_published, da.c_value_nm,
         {DL.format(c="da.c_value_nm")}, true, da.doc_chembl_id, da.doc_year,
         da.assay_chembl_id, da.confidence_score, da.assay_description, da.chembl_target_name,
         da.chembl_target_organism, NULL, da.activity_molecule_id, da.structure_molecule_id,
         coalesce(da.mol_lvl, 9) > 1, true
  FROM pc_docact da JOIN pc_pb p USING (pb_entry)
  -- Best stored BLAST hit between the two targets, to say why they don't link.
  LEFT JOIN LATERAL (
    SELECT m.identity, m.shorter_coverage FROM derived.sequence_matches m
    JOIN core.structure_target_sequences sts USING (structure_sequence_id)
    JOIN core.activity_target_sequences ats USING (activity_sequence_id)
    WHERE sts.structure_target_id = da.structure_target_id
      AND ats.activity_target_id = da.activity_target_id
    ORDER BY m.bit_score DESC, m.structure_sequence_id, m.activity_sequence_id LIMIT 1) h ON true
  WHERE NOT da.entry_linked AND da.c_type = p.pb_type AND da.c_relation = '='
    AND p.pb_relation = '=' AND da.c_units = 'nM' AND da.c_value_nm > 0 AND p.pb_value_nm > 0
    AND {DL.format(c="da.c_value_nm")} < {PRECISION}),
strong AS (SELECT DISTINCT pb_entry FROM ag
           WHERE entry_linked AND NOT weak_ligand AND NOT weak_sequence)
SELECT p.pdbbind_pdb_id, p.comp_id, p.pb_affinity, p.pb_type, p.pb_value_nm::float AS pb_value_nm,
       p.pb_note, p.pb_reference, a.*, sm.smiles AS structure_smiles, am.smiles AS chembl_smiles,
       am.inchikey AS chembl_inchikey, sm.inchikey AS structure_inchikey,
       (SELECT count(DISTINCT x.activity_molecule_id) FROM pc_docact x
         WHERE x.pb_entry = a.pb_entry AND x.c_type = p.pb_type AND x.c_relation = '='
           AND x.c_units = 'nM' AND x.c_value_nm > 0
           AND abs(log(x.c_value_nm / p.pb_value_nm)) < {PRECISION}) AS n_paper_molecules_with_value
FROM ag a
JOIN pc_pb p USING (pb_entry)
LEFT JOIN core.activity_molecules am ON am.activity_molecule_id = a.activity_molecule_id
LEFT JOIN core.structure_molecules sm ON sm.structure_molecule_id = a.structure_molecule_id
WHERE a.pb_entry NOT IN (SELECT pb_entry FROM strong)
ORDER BY p.pdbbind_pdb_id, a.entry_linked DESC, a.lvl, a.weak_sequence,
         a.identity DESC NULLS LAST, NOT a.same_doc, a.chembl_activity_id"""

_FPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def tanimoto(a: str | None, b: str | None, cache: dict[str, object]) -> float | None:
    fps = []
    for s in (a, b):
        if not s:
            return None
        if s not in cache:
            m = Chem.MolFromSmiles(s.split(" |")[0])
            cache[s] = _FPGEN.GetFingerprint(m) if m is not None else None
        if cache[s] is None:
            return None
        fps.append(cache[s])
    return round(DataStructs.TanimotoSimilarity(*fps), 3)


def weak_reasons(r: dict) -> str:
    out = []
    if not r["entry_linked"]:
        if r["lvl"] is None:
            out.append("molecule not linked")
        if r["target_link_identity"] is None:
            if r["best_hit_identity"] is None:
                out.append("target not linked (no hit with >=70% identity and >=50% coverage)")
            else:
                out.append(
                    f"target not linked (best hit {r['best_hit_identity']:.0f}% identity, "
                    f"{r['best_hit_coverage']:.0f}% coverage)"
                )
        elif r["lvl"] is not None:
            out.append("no linked chain touches the ligand")
        return "; ".join(out)
    if r["lvl"] > 1:
        out.append(f"ligand {LEVEL[r['lvl']]}")
    if r["identity"] < 95:
        out.append(f"identity {r['identity']:.1f}")
    if r["has_site_mutation"]:
        out.append(f"site mutation {r['site_mutations']}")
    if (r["site_coverage"] or 0) < 1:
        out.append(f"site coverage {r['site_coverage']}")
    if r["n_matched_activity_sequences"] < r["n_activity_sequences"]:
        out.append(
            f"target partly matched {r['n_matched_activity_sequences']}/{r['n_activity_sequences']}"
        )
    return "; ".join(out)


def reason_token(t: str) -> str:
    for prefix in ("identity", "site mutation", "site coverage", "target partly matched"):
        if t.startswith("target not linked (best hit"):
            ident = float(t.split("best hit ")[1].split("%")[0])
            cov = float(t.split("identity, ")[1].split("%")[0])
            if ident >= 90:
                return "target not linked: >=90% identity, coverage too low"
            return "target not linked: identity <90%" + (" (and coverage <70%)" if cov < 70 else "")
        if t.startswith(prefix):
            return prefix
    return t


def rows(conn, sql: str) -> list[dict]:
    res = conn.execute(text(sql))
    return [dict(zip(res.keys(), row, strict=True)) for row in res]


def write_csv(path: Path, data: list[dict], columns: list[str]) -> None:
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        for r in data:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in columns})


def tally(data: list[dict], key) -> dict:
    out: dict = {}
    for r in data:
        k = key(r)
        out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def main() -> None:
    HERE.mkdir(parents=True, exist_ok=True)
    RDLogger.DisableLog("rdApp.*")
    t0 = time.time()
    engine = make_engine(require_url(get_settings().database_url))
    summary: dict = {}
    with engine.connect() as conn:
        conn.execute(text("SET work_mem = '1GB'"))
        for stmt in SETUP:
            conn.execute(text(stmt))
        conn.commit()
        print(f"setup {time.time() - t0:.0f}s", flush=True)

        summary["pdbbind_activities"] = conn.execute(text("SELECT count(*) FROM pc_pb")).scalar()
        summary["with_citation"] = conn.execute(
            text(
                "SELECT count(*) FROM pc_pb WHERE ref_doi IS NOT NULL OR ref_pubmed_id IS NOT NULL"
            )
        ).scalar()
        summary["reference_entry_is_other_entry"] = conn.execute(
            text("SELECT count(*) FROM pc_pb WHERE ref_pdb <> pdbbind_pdb_id")
        ).scalar()
        summary["paper_in_chembl"] = conn.execute(
            text("SELECT count(DISTINCT pb_entry) FROM pc_refdoc")
        ).scalar()
        # §4.3 universe at complex level, both comparisons.
        summary["universe_complex_level"] = dict(
            conn.execute(
                text(f"""
            WITH j AS (
              SELECT p.pb_entry,
                bool_or(abs(c.c_p - p.pb_p) < 0.005) AS same_p,
                bool_or({DL.format(c="c.c_value_nm")} < {EXACT}) AS exact,
                bool_or({DL.format(c="c.c_value_nm")} < {PRECISION}) AS precision,
                bool_or(c.same_doc AND {DL.format(c="c.c_value_nm")} < {EXACT}) AS exact_same_doc
              FROM pc_pb p JOIN pc_cv c ON c.pb_entry = p.pb_entry AND c.c_type = p.pb_type
              WHERE c.lvl = 1 AND c.pb_lvl = 1 AND c.c_p IS NOT NULL AND p.pb_p IS NOT NULL
                AND c.c_units = 'nM' GROUP BY 1)
            SELECT count(*) AS complexes, count(*) FILTER (WHERE same_p) AS same_pchembl,
                   count(*) FILTER (WHERE exact) AS exact_nm,
                   count(*) FILTER (WHERE precision) AS within_precision,
                   count(*) FILTER (WHERE exact_same_doc) AS exact_from_same_paper
            FROM j""")
            )
            .mappings()
            .one()
        )
        summary["chembl_pchembl_rounding"] = dict(
            conn.execute(
                text("""
            SELECT count(*) AS n, count(*) FILTER (WHERE abs(pchembl_value
                     - round((9 - log(standard_value))::numeric, 2)) >= 0.005) AS off_by_001
            FROM core.activity_entry_details x
            JOIN core.activity_entries e USING (activity_entry_id)
            WHERE e.source = 'chembl' AND pchembl_value IS NOT NULL AND standard_units = 'nM'
              AND standard_value > 0""")
            )
            .mappings()
            .one()
        )

        q1 = rows(conn, Q1)
        print(f"q1 {len(q1)} rows {time.time() - t0:.0f}s", flush=True)
        q2 = rows(conn, Q2)
        print(f"q2 {len(q2)} rows {time.time() - t0:.0f}s", flush=True)

        for stmt in ["DROP TABLE IF EXISTS pc_pb, pc_docs, pc_refdoc, pc_cl, pc_cv, pc_docact"]:
            conn.execute(text(stmt))
        conn.commit()

    # Question 1
    for r in q1:
        r["category"] = q1_category(r)
        r["closest_bin"] = q1_bin(r["closest_abs_dlog"])
        r["doc_closest_bin"] = (
            q1_bin(abs(r["doc_closest_dlog"])) if r["doc_closest_dlog"] is not None else ""
        )
    q1.sort(
        key=lambda r: (
            not r["category"].startswith("same paper"),
            r["category"],
            r["pdbbind_pdb_id"],
        )
    )
    q1_cols = [
        "pdbbind_pdb_id",
        "comp_id",
        "category",
        "in_77pct_comparison",
        "agrees_with_other_chembl_value",
        "pb_affinity",
        "pb_type",
        "pb_relation",
        "pb_value_nm",
        "pb_pchembl",
        "pb_note",
        "pb_reference",
        "ref_doi",
        "ref_pubmed_id",
        "ref_chembl_doc",
        "doc_closest_chembl_activity_id",
        "doc_closest_published",
        "doc_closest_value_nm",
        "doc_closest_pchembl",
        "doc_closest_validity_comment",
        "doc_closest_dlog",
        "doc_closest_bin",
        "n_doc_distinct_values_same_type",
        "doc_closest_assay",
        "doc_closest_confidence",
        "doc_closest_assay_description",
        "doc_closest_target",
        "doc_closest_identity",
        "doc_closest_site_mutations",
        "doc_values",
        "pb_value_in_paper_as_other_endpoint",
        "pb_value_in_paper_for_other_molecule",
        "pb_value_in_paper_for_unlinked_target",
        "n_doc_activities",
        "n_doc_activities_same_molecule",
        "n_chembl_same_type",
        "n_chembl_docs_same_type",
        "closest_chembl_activity_id",
        "closest_published",
        "closest_value_nm",
        "closest_abs_dlog",
        "closest_bin",
        "closest_doc",
        "closest_target",
    ]
    write_csv(HERE / "values_disagree.csv", q1, q1_cols)
    same_paper_diff = [
        r
        for r in q1
        if r["category"].startswith("same paper:") and "other endpoint" not in r["category"]
    ]
    summary["q1"] = {
        "rows": len(q1),
        "in_universe": sum(bool(r["in_77pct_comparison"]) for r in q1),
        "by_category": tally(q1, lambda r: r["category"]),
        "disagreeing_in_universe": sum(
            bool(r["in_77pct_comparison"] and not r["agrees_with_other_chembl_value"]) for r in q1
        ),
        "by_category_disagreeing_in_universe": tally(
            [r for r in q1 if r["in_77pct_comparison"] and not r["agrees_with_other_chembl_value"]],
            lambda r: r["category"],
        ),
        "by_category_agreeing_elsewhere": tally(
            [r for r in q1 if r["agrees_with_other_chembl_value"]], lambda r: r["category"]
        ),
        "same_paper_doc_closest_bin": tally(same_paper_diff, lambda r: r["doc_closest_bin"]),
        "same_paper_pb_value_elsewhere": {
            "as_other_endpoint": sum(
                bool(r["pb_value_in_paper_as_other_endpoint"]) for r in same_paper_diff
            ),
            "for_other_molecule": sum(
                bool(r["pb_value_in_paper_for_other_molecule"]) for r in same_paper_diff
            ),
            "for_unlinked_target": sum(
                bool(r["pb_value_in_paper_for_unlinked_target"]) for r in same_paper_diff
            ),
        },
        "same_paper_doc_closest_confidence": tally(
            same_paper_diff, lambda r: r["doc_closest_confidence"]
        ),
        "paper_not_in_chembl_closest_bin": tally(
            [r for r in q1 if r["category"].startswith("paper not in")],
            lambda r: r["closest_bin"],
        ),
    }

    # Question 2
    cache: dict[str, object] = {}
    for r in q2:
        r["tanimoto"] = tanimoto(r["structure_smiles"], r["chembl_smiles"], cache)
        r["molecule_link"] = LEVEL.get(r["lvl"], "not linked") if r["lvl"] else "not linked"
        r["weak_reasons"] = weak_reasons(r)
        r["value_match"] = "exact" if r["dl"] < EXACT else "precision"
        # The structural part of the status report's high-quality definition (§3.6).
        r["passes_hq_structure"] = bool(
            r["entry_linked"]
            and r["lvl"] <= 3
            and r["identity"] >= 95
            and not r["has_site_mutation"]
            and r["site_coverage"] == 1
        )
        r["dl"] = round(r["dl"], 4)
    # Unlinked molecules from the same paper are mostly sibling compounds that share the value:
    # keep them only if they look like the same compound.
    q2 = [r for r in q2 if r["lvl"] is not None or (r["tanimoto"] or 0) >= 0.6]
    # Per complex: rank the agreeing activities, 1 = strongest link.
    seen: dict[str, int] = {}
    for r in q2:
        seen[r["pdbbind_pdb_id"]] = seen.get(r["pdbbind_pdb_id"], 0) + 1
        r["rank_in_complex"] = seen[r["pdbbind_pdb_id"]]
    q2_cols = [
        "pdbbind_pdb_id",
        "comp_id",
        "rank_in_complex",
        "pb_affinity",
        "pb_type",
        "pb_value_nm",
        "pb_note",
        "pb_reference",
        "chembl_activity_id",
        "c_published",
        "c_value_nm",
        "value_match",
        "dl",
        "same_doc",
        "doc_chembl_id",
        "doc_year",
        "entry_linked",
        "weak_reasons",
        "passes_hq_structure",
        "molecule_link",
        "subset_direction",
        "tanimoto",
        "structure_inchikey",
        "chembl_inchikey",
        "structure_smiles",
        "chembl_smiles",
        "n_paper_molecules_with_value",
        "chembl_target_name",
        "chembl_target_organism",
        "target_type",
        "identity",
        "best_pair_identity",
        "shorter_coverage",
        "compared_pairs",
        "target_link_identity",
        "best_hit_identity",
        "best_hit_coverage",
        "n_matched_activity_sequences",
        "n_activity_sequences",
        "n_matched_structure_sequences",
        "n_structure_sequences",
        "n_site_residues",
        "n_site_identical",
        "n_site_substituted",
        "n_site_gaps",
        "n_site_unaligned",
        "site_coverage",
        "has_site_mutation",
        "site_mutations",
        "target_rank",
        "is_best_link",
        "assay_chembl_id",
        "confidence_score",
        "assay_description",
        "c_validity_comment",
    ]
    write_csv(HERE / "values_agree_weak_link.csv", q2, q2_cols)
    best = [r for r in q2 if r["rank_in_complex"] == 1]
    hq_ok = {r["pdbbind_pdb_id"] for r in q2 if r["passes_hq_structure"]}
    best_not_hq = [r for r in best if r["pdbbind_pdb_id"] not in hq_ok]
    summary["q2"] = {
        "rows": len(q2),
        "complexes": len(best),
        "complexes_best_same_doc": sum(bool(r["same_doc"]) for r in best),
        "best_by_kind": tally(
            best,
            lambda r: (
                ("linked" if r["entry_linked"] else "not linked")
                + (", same paper" if r["same_doc"] else ", other paper")
                + f", {r['molecule_link']}"
                + (", weak sequence" if r["weak_sequence"] else "")
            ),
        ),
        "complexes_without_hq_structure_link": len(best_not_hq),
        "complexes_without_hq_structure_link_same_doc": sum(
            bool(r["same_doc"]) for r in best_not_hq
        ),
        "best_by_kind_without_hq_structure_link": tally(
            best_not_hq,
            lambda r: (
                ("linked" if r["entry_linked"] else "not linked")
                + (", same paper" if r["same_doc"] else ", other paper")
                + f", {r['molecule_link']}"
                + (", weak sequence" if r["weak_sequence"] else "")
            ),
        ),
        "best_weak_reason_tokens": tally(
            [reason_token(t) for r in best for t in r["weak_reasons"].split("; ") if t],
            lambda x: x,
        ),
        "best_tanimoto_scaffold_same_doc": tally(
            [r for r in best if r["molecule_link"] == "scaffold" and r["same_doc"]],
            lambda r: (
                "<0.4"
                if (r["tanimoto"] or 0) < 0.4
                else "0.4-0.7"
                if r["tanimoto"] < 0.7
                else ">=0.7"
            ),
        ),
        "best_n_paper_molecules_with_value": tally(
            [r for r in best if r["same_doc"] and r["molecule_link"] != "identical"],
            lambda r: min(r["n_paper_molecules_with_value"], 3),
        ),
    }
    summary["runtime_s"] = round(time.time() - t0)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
