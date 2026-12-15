"""PDBbind and BindingDB as validation sets (D9) on the current build, for the paper.

Usage: uv run python paper/analysis/validation.py <database>   (linker)
Writes data/builds/paper_2026-12-15/validation_<database>.json. Read-only except for session
temp tables.

Consolidates the queries of data/builds/pdbbind_report_2026-12-03/{pdbbind_report,followup}.py
and data/builds/bindingdb_integration_2026-12-08/{report.py,misses.sql,unlinked.sql} for the
D19 build (registration hash, new link-type names):

- PDBbind: does each PDBbind activity link to its own complex (self link), and why not; how
  many PDBbind complexes ChEMBL links at levels 1-4 and at high quality, and why the others
  are missed (ligand not in ChEMBL / in ChEMBL but not measured on a linked target / only
  another stereo, charge or isotope form in ChEMBL).
- BindingDB: its complexes (PDB entries in both the ligand's and the target chains' lists)
  linked to the reactant set; activities by link status.

High quality as in the paper: levels 1-3, identity >= 95, no site mutation, site coverage 1,
pChEMBL value; for ChEMBL also confidence >= 8 and no data-validity comment.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

from sqlalchemy import create_engine, text
from sqlalchemy.engine import make_url

from linktothevast.config import get_settings

OUT = Path("data/builds/paper_2026-12-15")

HQ = """lvl <= 3 AND identity >= 95 AND NOT has_site_mutation AND site_coverage = 1
        AND pchembl_value IS NOT NULL
        AND (src <> 'chembl' OR (confidence_score >= 8 AND data_validity_comment IS NULL))"""

SETUP = [
    "SET work_mem = '1GB'",
    """CREATE TEMP TABLE a AS
    SELECT d.structure_ligand_instance_id AS copy, d.pdb_id, d.comp_id, d.activity_source AS src,
           d.activity_entry_id, d.pdbbind_pdb_id, d.bindingdb_reactant_set_id,
           d.activity_molecule_id, d.activity_target_id, d.molecule_link_type_id AS lvl,
           d.identity, d.site_coverage, d.has_site_mutation, d.is_best_link AS best,
           x.pchembl_value, x.standard_type, s.confidence_score, x.data_validity_comment
    FROM derived.entry_link_details d
    JOIN core.activity_entry_details x USING (activity_entry_id)
    LEFT JOIN core.activity_assays s USING (activity_assay_id)""",
    "ALTER TABLE a ADD COLUMN hq boolean",
    f"UPDATE a SET hq = COALESCE({HQ}, false)",
    "CREATE INDEX ON a (activity_entry_id)",
    "CREATE INDEX ON a (pdb_id, comp_id)",
    "CREATE INDEX ON a (bindingdb_reactant_set_id, pdb_id)",
    "ANALYZE a",
    # PDBbind complexes (PDB entry, CCD code) and their activity molecule.
    """CREATE TEMP TABLE p AS
    SELECT e.activity_entry_id, e.pdbbind_pdb_id AS pdb_id, x.comp_id, e.activity_molecule_id,
           e.activity_target_id, m.inchikey
    FROM core.activity_entries e JOIN core.activity_entry_details x USING (activity_entry_id)
    JOIN core.activity_molecules m USING (activity_molecule_id)
    WHERE e.source = 'pdbbind'""",
    """CREATE TEMP TABLE pc AS
    SELECT DISTINCT p.pdb_id, p.comp_id, p.inchikey FROM p
    WHERE EXISTS (SELECT 1 FROM core.structure_ligand_instances i
                  WHERE i.pdb_id = p.pdb_id AND i.comp_id = p.comp_id)""",
    """CREATE TEMP TABLE chembl_pair AS
    SELECT pdb_id, comp_id, min(lvl) AS lvl, bool_or(hq) AS hq
    FROM a WHERE src = 'chembl' GROUP BY 1, 2""",
    # BindingDB complexes: PDB entries in the ligand's list and in a target chain's list.
    """CREATE TEMP TABLE rs AS
    SELECT r.reactant_set_id AS id, r.ligand_het_id,
           ARRAY(SELECT unnest(string_to_array(r.complex_pdb_ids, ','))
                 INTERSECT
                 SELECT unnest(string_to_array(c.pdb_ids, ','))
                 FROM bindingdb_staging.chains c WHERE c.reactant_set_id = r.reactant_set_id) AS pdbs
    FROM bindingdb_staging.reactant_sets r
    WHERE r.complex_pdb_ids IS NOT NULL
      AND r.reactant_set_id IN (SELECT bindingdb_reactant_set_id FROM core.activity_entries
                                WHERE source = 'bindingdb')""",
    "ANALYZE p",
    "ANALYZE pc",
    "ANALYZE chembl_pair",
    "ANALYZE rs",
    # Best molecule link level of each BindingDB complex that is linked (one join, not an
    # EXISTS per reactant set, which the planner ran as a nested loop over a).
    """CREATE TEMP TABLE rs_hit AS
    SELECT rs.id, min(a.lvl) AS lvl
    FROM rs CROSS JOIN LATERAL unnest(rs.pdbs) AS u(pdb_id)
    JOIN a ON a.bindingdb_reactant_set_id = rs.id AND a.pdb_id = u.pdb_id
    GROUP BY rs.id""",
    "ANALYZE rs_hit",
]

QUERIES = {
    # ------------------------------------------------------------------ PDBbind
    "pb_self": """
    WITH s AS (SELECT p.activity_entry_id, min(a.lvl) AS lvl, bool_or(a.best) AS best,
                      max(a.identity) AS identity, bool_and(a.has_site_mutation) AS mutation
               FROM p JOIN a ON a.activity_entry_id = p.activity_entry_id AND a.pdb_id = p.pdb_id
               GROUP BY 1)
    SELECT (SELECT count(*) FROM p) AS pdbbind_entries, count(*) AS self_linked,
           count(*) FILTER (WHERE lvl = 1) AS identical, count(*) FILTER (WHERE lvl <= 4) AS specific,
           count(*) FILTER (WHERE best) AS best, count(*) FILTER (WHERE identity = 100) AS identity_100,
           count(*) FILTER (WHERE mutation) AS with_site_mutation
    FROM s""",
    "pb_self_levels": """
    SELECT lvl, count(*) FROM (
        SELECT p.activity_entry_id, min(a.lvl) AS lvl FROM p
        JOIN a ON a.activity_entry_id = p.activity_entry_id AND a.pdb_id = p.pdb_id GROUP BY 1) x
    GROUP BY 1 ORDER BY 1""",
    "pb_self_misses": """
    WITH m AS (SELECT p.* FROM p WHERE NOT EXISTS (
                 SELECT 1 FROM a WHERE a.activity_entry_id = p.activity_entry_id AND a.pdb_id = p.pdb_id))
    SELECT CASE
      WHEN NOT EXISTS (SELECT 1 FROM pdb_staging.ligand_instances l
                       WHERE l.entry_id = m.pdb_id AND l.comp_id = m.comp_id)
        THEN 'ligand code not in the entry'
      WHEN NOT EXISTS (SELECT 1 FROM core.structure_ligand_instances i
                       WHERE i.pdb_id = m.pdb_id AND i.comp_id = m.comp_id)
        THEN 'no structure entry (excluded or not registered)'
      WHEN NOT EXISTS (SELECT 1 FROM core.structure_ligand_instances i
             JOIN core.structure_entries se USING (structure_entry_id)
             JOIN derived.molecule_links ml ON ml.structure_molecule_id = se.structure_molecule_id
             WHERE i.pdb_id = m.pdb_id AND i.comp_id = m.comp_id
               AND ml.activity_molecule_id = m.activity_molecule_id)
        THEN 'molecules not linked'
      WHEN NOT EXISTS (SELECT 1 FROM core.structure_entries se
             JOIN derived.target_links tl USING (structure_target_id)
             WHERE se.pdb_id = m.pdb_id AND tl.activity_target_id = m.activity_target_id)
        THEN 'targets not linked'
      ELSE 'ligand touches no linked chain' END AS reason,
      count(*), string_agg(m.pdb_id || ':' || m.comp_id, ' ' ORDER BY m.pdb_id) AS examples
    FROM m GROUP BY 1 ORDER BY 2 DESC""",
    "pb_chembl_recovers": """
    SELECT (SELECT count(DISTINCT (pdb_id, comp_id)) FROM p) AS pdbbind_complexes,
           count(*) AS with_structure_entry,
           count(c.pdb_id) AS chembl_any,
           count(*) FILTER (WHERE c.lvl <= 4) AS chembl_levels_1_4,
           count(*) FILTER (WHERE c.hq) AS chembl_hq
    FROM (SELECT DISTINCT pdb_id, comp_id FROM pc) x LEFT JOIN chembl_pair c USING (pdb_id, comp_id)""",
    "pb_chembl_by_level": """
    SELECT c.lvl, count(*) FROM (SELECT DISTINCT pdb_id, comp_id FROM pc) x
    JOIN chembl_pair c USING (pdb_id, comp_id) GROUP BY 1 ORDER BY 1""",
    # Complexes ChEMBL does not link at levels 1-4: does ChEMBL have the ligand at all?
    "pb_not_recovered": """
    WITH n AS (SELECT pc.* FROM pc LEFT JOIN chembl_pair c USING (pdb_id, comp_id)
               WHERE c.lvl IS NULL OR c.lvl > 4),
    k AS (SELECT DISTINCT inchikey FROM core.activity_molecules WHERE source = 'chembl'),
    k14 AS (SELECT DISTINCT left(inchikey, 14) AS block FROM core.activity_molecules
            WHERE source = 'chembl')
    SELECT CASE WHEN k.inchikey IS NOT NULL THEN 'same InChIKey in ChEMBL, no linked target'
                WHEN k14.block IS NOT NULL THEN 'other stereo, charge or isotope form in ChEMBL'
                ELSE 'ligand not in ChEMBL' END AS reason,
           count(DISTINCT (n.pdb_id, n.comp_id))
    FROM n LEFT JOIN k USING (inchikey) LEFT JOIN k14 ON k14.block = left(n.inchikey, 14)
    GROUP BY 1 ORDER BY 2 DESC""",
    # PDBbind activities linked to PDB entries other than their own complex.
    "pb_other_overview": """
    SELECT count(DISTINCT activity_entry_id) AS activities_linked,
           count(*) FILTER (WHERE pdb_id = pdbbind_pdb_id) AS links_own,
           count(DISTINCT activity_entry_id) FILTER (WHERE pdb_id <> pdbbind_pdb_id) AS act_other,
           count(*) FILTER (WHERE pdb_id <> pdbbind_pdb_id) AS links_other,
           count(DISTINCT pdb_id) FILTER (WHERE pdb_id <> pdbbind_pdb_id) AS pdb_other,
           count(DISTINCT activity_entry_id) FILTER (WHERE pdb_id <> pdbbind_pdb_id AND molecule_link_type_id <= 4)
               AS act_other_specific,
           count(*) FILTER (WHERE pdb_id <> pdbbind_pdb_id AND molecule_link_type_id <= 4) AS links_other_specific,
           count(DISTINCT pdb_id) FILTER (WHERE pdb_id <> pdbbind_pdb_id AND molecule_link_type_id <= 4)
               AS pdb_other_specific,
           count(*) FILTER (WHERE pdb_id <> pdbbind_pdb_id AND molecule_link_type_id <= 4 AND is_best_link)
               AS links_other_specific_best
    FROM derived.entry_link_details WHERE activity_source = 'pdbbind'""",
    "pb_other_by_level": """
    SELECT molecule_link_type_id AS lvl, count(*) AS links, count(DISTINCT activity_entry_id) AS activities,
           count(DISTINCT pdb_id) AS pdb
    FROM derived.entry_link_details WHERE activity_source = 'pdbbind' AND pdb_id <> pdbbind_pdb_id
    GROUP BY 1 ORDER BY 1""",
    "pb_other_quality": """
    SELECT count(*) AS links,
           count(*) FILTER (WHERE identity >= 100) AS identity_100,
           count(*) FILTER (WHERE has_site_mutation) AS site_mutation,
           count(*) FILTER (WHERE molecule_link_type_id <= 3 AND identity >= 95 AND NOT has_site_mutation
                            AND site_coverage = 1) AS clean
    FROM derived.entry_link_details
    WHERE activity_source = 'pdbbind' AND pdb_id <> pdbbind_pdb_id AND molecule_link_type_id <= 4""",
    "pb_other_per_activity": """
    WITH n AS (SELECT e.activity_entry_id,
                      count(DISTINCT d.pdb_id) FILTER (WHERE d.pdb_id <> e.pdbbind_pdb_id
                                                         AND d.molecule_link_type_id <= 4) AS k
               FROM core.activity_entries e LEFT JOIN derived.entry_link_details d USING (activity_entry_id)
               WHERE e.source = 'pdbbind' GROUP BY 1)
    SELECT CASE WHEN k = 0 THEN 'a 0' WHEN k = 1 THEN 'b 1' WHEN k <= 5 THEN 'c 2-5'
                WHEN k <= 20 THEN 'd 6-20' WHEN k <= 100 THEN 'e 21-100' ELSE 'f >100' END AS other_entries,
           count(*) AS activities, max(k) AS max
    FROM n GROUP BY 1 ORDER BY 1""",
    # The other complexes (PDB entry, ligand) at levels 1-4: do they have their own PDBbind value,
    # and are they linked by ChEMBL or BindingDB too?
    "pb_other_complexes": """
    WITH o AS (SELECT DISTINCT pdb_id, comp_id FROM derived.entry_link_details
               WHERE activity_source = 'pdbbind' AND pdb_id <> pdbbind_pdb_id AND molecule_link_type_id <= 4),
         pb AS (SELECT DISTINCT e.pdbbind_pdb_id AS pdb_id, x.comp_id FROM core.activity_entries e
                JOIN core.activity_entry_details x USING (activity_entry_id) WHERE e.source = 'pdbbind'),
         oth AS (SELECT DISTINCT pdb_id, comp_id FROM derived.entry_link_details
                 WHERE activity_source <> 'pdbbind' AND molecule_link_type_id <= 4)
    SELECT pb.pdb_id IS NOT NULL AS own_value, oth.pdb_id IS NOT NULL AS other_source,
           count(*) AS complexes, count(DISTINCT o.pdb_id) AS pdb
    FROM o LEFT JOIN pb USING (pdb_id, comp_id) LEFT JOIN oth USING (pdb_id, comp_id)
    GROUP BY 1, 2 ORDER BY 1, 2""",
    # PDB entries whose only link at levels 1-4 is a PDBbind value of another complex.
    "pb_other_only_pdb": """
    WITH s AS (SELECT pdb_id, bool_or(activity_source <> 'pdbbind') AS other_source,
                      bool_or(activity_source = 'pdbbind' AND pdbbind_pdb_id = pdb_id) AS own_pdbbind,
                      bool_or(activity_source = 'pdbbind' AND pdbbind_pdb_id <> pdb_id) AS transferred
               FROM derived.entry_link_details WHERE molecule_link_type_id <= 4 GROUP BY 1)
    SELECT count(*) FILTER (WHERE transferred AND NOT other_source AND NOT own_pdbbind) AS pdb_only_transferred
    FROM s""",
    # ------------------------------------------------------------------ BindingDB
    "bdb_validation": """
    SELECT count(*) AS with_ligand_pdb_ids,
           count(*) FILTER (WHERE cardinality(pdbs) > 0) AS with_complex,
           count(h.id) AS linked,
           count(*) FILTER (WHERE h.lvl = 1) AS identical,
           count(*) FILTER (WHERE h.lvl <= 4) AS specific
    FROM rs LEFT JOIN rs_hit h USING (id)""",
    "bdb_misses": """
    WITH m AS (SELECT rs.* FROM rs WHERE cardinality(pdbs) > 0
                 AND rs.id NOT IN (SELECT id FROM rs_hit))
    SELECT EXISTS (SELECT 1 FROM core.activity_entries e JOIN derived.molecule_links l USING (activity_molecule_id)
                   JOIN core.structure_entries se ON se.structure_molecule_id = l.structure_molecule_id
                   WHERE e.bindingdb_reactant_set_id = m.id AND se.pdb_id = ANY(m.pdbs)) AS molecule_linked,
           EXISTS (SELECT 1 FROM core.activity_entries e JOIN derived.target_links t USING (activity_target_id)
                   JOIN core.structure_entries se ON se.structure_target_id = t.structure_target_id
                   WHERE e.bindingdb_reactant_set_id = m.id AND se.pdb_id = ANY(m.pdbs)) AS target_linked,
           count(*)
    FROM m GROUP BY 1, 2 ORDER BY 3 DESC""",
    "bdb_curation": """
    SELECT r.data_source, count(*) AS activities
    FROM core.activity_entries e
    JOIN bindingdb_staging.reactant_sets r ON r.reactant_set_id = e.bindingdb_reactant_set_id
    WHERE e.source = 'bindingdb' GROUP BY 1 ORDER BY 2 DESC""",
    "linked_activities_by_source": """
    SELECT e.source, count(*) AS activities, count(l.activity_entry_id) AS linked
    FROM core.activity_entries e
    LEFT JOIN (SELECT DISTINCT activity_entry_id FROM a) l USING (activity_entry_id)
    GROUP BY 1 ORDER BY 1""",
}

UNLINKED = [
    """CREATE TEMP TABLE be AS
    SELECT e.activity_entry_id, e.activity_molecule_id, e.activity_target_id
    FROM core.activity_entries e WHERE e.source = 'bindingdb'""",
    """CREATE TEMP TABLE bml AS
    SELECT activity_molecule_id, bool_or(molecule_link_type_id < 5) AS specific
    FROM derived.molecule_links WHERE activity_molecule_id IN (SELECT activity_molecule_id FROM be)
    GROUP BY 1""",
    "CREATE TEMP TABLE btl AS SELECT DISTINCT activity_target_id FROM derived.target_links",
    """CREATE TEMP TABLE bel AS
    SELECT activity_entry_id, bool_or(lvl < 5) AS specific FROM a WHERE src = 'bindingdb' GROUP BY 1""",
    "ANALYZE be",
    "ANALYZE bml",
    "ANALYZE btl",
    "ANALYZE bel",
]
UNLINKED_QUERIES = {
    "bdb_unlinked": """
    SELECT CASE WHEN bel.activity_entry_id IS NOT NULL AND bel.specific THEN '5 linked, levels 1-4'
                WHEN bel.activity_entry_id IS NOT NULL THEN '4 linked, scaffold or similar only'
                WHEN bml.activity_molecule_id IS NULL AND btl.activity_target_id IS NULL
                    THEN '0 neither molecule nor target linked'
                WHEN bml.activity_molecule_id IS NULL THEN '1 molecule not linked (target linked)'
                WHEN btl.activity_target_id IS NULL THEN '2 target not linked (molecule linked)'
                ELSE '3 both linked, never together in contact' END AS status,
           count(*) AS activities, count(DISTINCT be.activity_molecule_id) AS molecules
    FROM be LEFT JOIN bml USING (activity_molecule_id) LEFT JOIN btl USING (activity_target_id)
    LEFT JOIN bel USING (activity_entry_id)
    GROUP BY 1 ORDER BY 1""",
    "bdb_molecules": """
    SELECT count(DISTINCT be.activity_molecule_id) AS molecules,
           count(DISTINCT be.activity_molecule_id) FILTER (WHERE bml.activity_molecule_id IS NOT NULL)
               AS any_link,
           count(DISTINCT be.activity_molecule_id) FILTER (WHERE bml.specific) AS specific_link
    FROM be LEFT JOIN bml USING (activity_molecule_id)""",
}


def _plain(value):
    return float(value) if hasattr(value, "is_finite") else value


def run(conn, queries: dict[str, str], out: dict) -> None:
    for name, query in queries.items():
        t0 = time.time()
        result = conn.execute(text(query))
        out[name] = [dict(zip(result.keys(), map(_plain, row), strict=True)) for row in result]
        print(f"== {name} ({time.time() - t0:.0f} s)", flush=True)
        for row in out[name]:
            print("  ", row, flush=True)


def main() -> None:
    database = sys.argv[1]
    url = make_url(str(get_settings().database_url)).set(database=database)
    engine = create_engine(url)
    out: dict = {}
    with engine.connect() as conn:
        for statement in SETUP + UNLINKED:
            t0 = time.time()
            conn.execute(text(statement))
            print(f"setup {time.time() - t0:.0f} s: {' '.join(statement.split()[:4])}", flush=True)
        run(conn, QUERIES, out)
        run(conn, UNLINKED_QUERIES, out)
    engine.dispose()
    path = OUT / f"validation_{database}.json"
    path.write_text(json.dumps(out, indent=1))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
