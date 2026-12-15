"""Counts of the current build and links, for the manuscript's methods and results.

Usage: uv run python paper/analysis/run_numbers.py [database]   (default linker)
Writes data/builds/paper_2026-12-15/run_numbers_<database>.json. Read-only.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from sqlalchemy import create_engine, text
from sqlalchemy.engine import make_url

from linktothevast.config import get_settings

OUT = Path("data/builds/paper_2026-12-15")

SCALARS = {
    "pdb_entries": "SELECT count(*) FROM pdb_staging.entries",
    "pdb_entries_with_ligand": """SELECT count(DISTINCT entry_id) FROM pdb_staging.ligand_instances""",
    "structure_entries": "SELECT count(*) FROM core.structure_entries",
    "structure_pdb_entries": "SELECT count(DISTINCT pdb_id) FROM core.structure_entries",
    "structure_ccd_codes": "SELECT count(DISTINCT comp_id) FROM core.structure_molecule_sources",
    "chembl_entries": "SELECT count(*) FROM core.activity_entries WHERE source = 'chembl'",
    "chembl_molecules": "SELECT count(DISTINCT activity_molecule_id) FROM core.activity_entries WHERE source = 'chembl'",
    "chembl_targets": "SELECT count(*) FROM core.activity_targets WHERE source = 'chembl'",
    "chembl_variant_targets": "SELECT count(*) FROM core.activity_targets WHERE source = 'chembl' AND variant_number IS NOT NULL",
    "chembl_racemic_sources": """SELECT count(*) FROM core.activity_molecule_sources s
        JOIN core.activity_molecules m USING (activity_molecule_id)
        WHERE s.source = 'chembl' AND m.smiles LIKE '%&1:%'""",
    "bindingdb_molecules": "SELECT count(*) FROM core.activity_molecules WHERE source = 'bindingdb'",
    "pdbbind_molecules": "SELECT count(*) FROM core.activity_molecules WHERE source = 'pdbbind'",
    "molecule_links": "SELECT count(*) FROM derived.molecule_links",
    # Level 6 (2026-12-15): similar links and entry links per Tanimoto band.
    "similar_part_pairs": """SELECT value::bigint FROM derived.run_info
        WHERE component = 'molecule_links' AND key = 'n_similar_part_pairs'""",
    "copies_best_similar": """SELECT count(DISTINCT structure_ligand_instance_id)
        FROM derived.entry_link_details WHERE is_best_link AND molecule_link_type_id = 6""",
    "copies_only_similar": """SELECT count(*) FROM (SELECT structure_ligand_instance_id
        FROM derived.entry_link_details GROUP BY 1 HAVING min(molecule_link_type_id) = 6) x""",
    "pdb_only_similar": """SELECT count(*) FROM (SELECT pdb_id FROM derived.entry_link_details
        GROUP BY 1 HAVING min(molecule_link_type_id) = 6) x""",
    "tautomeric_stereo_only": "SELECT count(*) FROM derived.molecule_links WHERE tautomeric_stereo_only",
    "copies_with_molecule_link": """SELECT count(*) FROM core.structure_ligand_instances i
        WHERE EXISTS (SELECT 1 FROM core.structure_entries e JOIN derived.molecule_links ml USING (structure_molecule_id)
                      WHERE e.structure_entry_id = i.structure_entry_id)""",
    "entry_links": "SELECT count(*) FROM derived.entry_links",
    "entry_links_mutation": "SELECT count(*) FROM derived.entry_link_details WHERE has_site_mutation",
    # D3 amendment (2026-12-11): pairs whose match is a chain of HSPs, and those that pass
    # the rule of D3 (90 %, 70 %) only as a chain, not with their best HSP alone.
    "linked_pairs_chained": """SELECT count(*) FROM derived.sequence_matches
        WHERE is_linked AND n_chained_hsps > 1""",
    "linked_pairs_only_chained": """SELECT count(*) FROM derived.sequence_matches
        WHERE is_linked AND NOT (best_hsp_identity >= 90 AND best_hsp_shorter_coverage >= 70)""",
    "site_outside_match_links": """SELECT count(*) FROM derived.entry_link_details
        WHERE site_outside_match""",
    "site_outside_match_best": """SELECT count(*) FROM derived.entry_link_details
        WHERE site_outside_match AND is_best_link""",
    "best_links": "SELECT count(*) FROM derived.entry_link_details WHERE is_best_link",
    "best_link_copies": "SELECT count(DISTINCT structure_ligand_instance_id) FROM derived.entry_link_details WHERE is_best_link",
    "tied_copies": """SELECT count(*) FROM (SELECT structure_ligand_instance_id FROM derived.entry_link_details
        WHERE is_best_link GROUP BY 1, activity_source HAVING count(DISTINCT activity_target_id) > 1) x""",
    "shared_scaffolds": """SELECT count(*) FROM (SELECT DISTINCT scaffold_smiles FROM core.structure_molecule_parts
        WHERE scaffold_smiles IS NOT NULL INTERSECT SELECT DISTINCT scaffold_smiles FROM core.activity_molecule_parts
        WHERE scaffold_smiles IS NOT NULL) x""",
    "public_molecules": "SELECT count(*) FROM ids.public_molecules",
    "public_targets": "SELECT count(*) FROM ids.public_targets",
    "public_activities": "SELECT count(*) FROM ids.public_activities",
    "uniprot_accessions_loaded": "SELECT count(*) FROM uniprot_staging.sequences",
    "covalent_copies": """SELECT count(DISTINCT structure_ligand_instance_id) FROM derived.entry_link_details
        WHERE is_covalent AND molecule_link_type_id <= 4""",
    "covalent_pdb": """SELECT count(DISTINCT pdb_id) FROM derived.entry_link_details
        WHERE is_covalent AND molecule_link_type_id <= 4""",
}

# Best targets with several sequences (complexes, complex groups, families): one row per
# ligand copy, activity source and candidate target, i.e. the targets ranked in step 2 of the
# best-link selection (target_rank is set only for them).
CANDIDATES = """WITH t AS (SELECT DISTINCT structure_ligand_instance_id AS copy, activity_source AS src,
    activity_target_id AS tgt, target_type, n_activity_sequences AS nseq,
    n_matched_activity_sequences AS nmatched, molecule_link_type_id AS lvl, is_best_link AS best,
    site_coverage, has_site_mutation, bit_score, identity, floor(tanimoto * 10) AS band
  FROM derived.entry_link_details WHERE target_rank IS NOT NULL)"""
# Ranking B (2026-12-15): the Tanimoto band comes before the target at levels 5 and 6.
CANDIDATE_ORDER = (
    "band DESC NULLS LAST, site_coverage DESC NULLS LAST, has_site_mutation, nmatched DESC, "
    "bit_score DESC"
)

TABLES = {
    "molecule_links_by_type": """SELECT t.name, count(*) AS pairs,
        count(*) FILTER (WHERE am.source = 'chembl') AS chembl,
        count(*) FILTER (WHERE am.source = 'bindingdb') AS bindingdb,
        count(*) FILTER (WHERE am.source = 'pdbbind') AS pdbbind
        FROM derived.molecule_links ml JOIN derived.molecule_link_types t USING (molecule_link_type_id)
        JOIN core.activity_molecules am USING (activity_molecule_id)
        GROUP BY t.name, t.molecule_link_type_id ORDER BY t.molecule_link_type_id""",
    "entry_links_by_type": """SELECT t.name, count(*) AS links, count(*) FILTER (WHERE d.is_best_link) AS best
        FROM derived.entry_link_details d JOIN derived.molecule_link_types t USING (molecule_link_type_id)
        GROUP BY t.name, t.molecule_link_type_id ORDER BY t.molecule_link_type_id""",
    "similar_by_band": """SELECT floor(tanimoto * 10) / 10 AS band,
        count(*) FILTER (WHERE molecule_link_type_id = 5) AS scaffold_links,
        count(*) FILTER (WHERE molecule_link_type_id = 6) AS similar_links
        FROM derived.entry_link_details WHERE molecule_link_type_id >= 5 GROUP BY 1 ORDER BY 1""",
    "molecule_links_by_band": """SELECT floor(tanimoto * 10) / 10 AS band,
        count(*) FILTER (WHERE molecule_link_type_id = 5) AS scaffold,
        count(*) FILTER (WHERE molecule_link_type_id = 6) AS similar
        FROM derived.molecule_links WHERE molecule_link_type_id >= 5 GROUP BY 1 ORDER BY 1""",
    "best_by_source": """SELECT activity_source, count(*) AS links,
        count(DISTINCT structure_ligand_instance_id) AS copies
        FROM derived.entry_link_details WHERE is_best_link GROUP BY 1 ORDER BY 1""",
    # Per source: copies with a best link; those whose best target has several sequences
    # (multi), whose contact chains match several of them (several: the site spans
    # subunits); at levels 1-4; and copies where a several-sequence target beat a
    # single-sequence candidate (and the reverse).
    "best_multi_sequence": CANDIDATES
    + """, c AS (SELECT src, copy, min(lvl) AS lvl, bool_or(best AND nseq > 1) AS multi,
        bool_or(best AND nmatched > 1) AS several, bool_or(best AND nseq = 1) AS single_best,
        bool_or(NOT best AND nseq = 1) AS single_alt, bool_or(NOT best AND nseq > 1) AS multi_alt
      FROM t GROUP BY 1, 2 HAVING bool_or(best))
    SELECT src AS activity_source, count(*) AS copies, count(*) FILTER (WHERE multi) AS multi,
      count(*) FILTER (WHERE several) AS several,
      count(*) FILTER (WHERE lvl <= 4) AS copies_l14,
      count(*) FILTER (WHERE lvl <= 4 AND multi) AS multi_l14,
      count(*) FILTER (WHERE lvl <= 4 AND several) AS several_l14,
      count(*) FILTER (WHERE multi AND single_alt) AS multi_over_single,
      count(*) FILTER (WHERE single_best AND NOT multi AND multi_alt) AS single_over_multi
    FROM c GROUP BY 1 ORDER BY 1""",
    "best_multi_by_type": CANDIDATES
    + """ SELECT src AS activity_source, target_type, count(DISTINCT copy) AS copies,
      count(DISTINCT copy) FILTER (WHERE nmatched > 1) AS several
    FROM t WHERE best AND nseq > 1 GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    # Where a several-sequence best target beat a single-sequence candidate: the first
    # ranking criterion in which the best of each kind differ.
    "best_multi_over_single_reason": CANDIDATES
    + f""", b AS (SELECT DISTINCT ON (src, copy) * FROM t WHERE best AND nseq > 1
        ORDER BY src, copy, {CANDIDATE_ORDER}),
      a AS (SELECT DISTINCT ON (src, copy) * FROM t WHERE NOT best AND nseq = 1
        ORDER BY src, copy, {CANDIDATE_ORDER})
    SELECT b.src AS activity_source, CASE
        WHEN b.band IS DISTINCT FROM a.band THEN 'tanimoto_band'
        WHEN b.site_coverage IS DISTINCT FROM a.site_coverage THEN 'site_coverage'
        WHEN b.has_site_mutation IS DISTINCT FROM a.has_site_mutation THEN 'no_mutation'
        WHEN b.nmatched <> a.nmatched THEN 'matched_sequences'
        WHEN b.bit_score <> a.bit_score THEN 'bit_score'
        WHEN b.identity <> a.identity THEN 'identity' ELSE 'type' END AS reason,
      count(*) AS copies
    FROM b JOIN a USING (src, copy) GROUP BY 1, 2 ORDER BY 1, 3 DESC""",
    "best_multi_several_targets": """SELECT d.activity_source, tt.name, tt.target_type,
        count(DISTINCT d.structure_ligand_instance_id) AS copies, count(DISTINCT d.pdb_id) AS pdb
      FROM derived.entry_link_details d JOIN core.activity_targets tt USING (activity_target_id)
      WHERE d.is_best_link AND d.n_activity_sequences > 1 AND d.n_matched_activity_sequences > 1
      GROUP BY 1, 2, 3 ORDER BY 4 DESC LIMIT 25""",
    "methods": """SELECT experimental_method, count(*) FROM pdb_staging.entries GROUP BY 1 ORDER BY 2 DESC""",
    "build_info": "SELECT side, key, value FROM core.build_info ORDER BY 1, 2",
    "run_info": "SELECT component, key, value FROM derived.run_info ORDER BY 1, 2",
}


def main() -> None:
    database = sys.argv[1] if len(sys.argv) > 1 else "linker"
    url = make_url(str(get_settings().database_url)).set(database=database)
    out: dict = {}
    with create_engine(url).connect() as conn:
        conn.execute(text("SET work_mem = '512MB'"))
        for name, sql in SCALARS.items():
            out[name] = conn.execute(text(sql)).scalar()
            print(name, out[name], file=sys.stderr)
        for name, sql in TABLES.items():
            out[name] = [dict(r._mapping) for r in conn.execute(text(sql))]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"run_numbers_{database}.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
