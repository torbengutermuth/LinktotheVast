"""ActivityFinder and BioChemGraph comparison with all three activity sources (2026-12-08).

Usage: uv run python compare.py <database>   (linker; BioChemGraph report of 2026-11-29)
Writes compare_<database>.json next to this file. Read-only except for session temp tables.

The comparison of 2026-12-03 (the status report of that day, now in git history) counted
ChEMBL IDs.
PDBbind and BindingDB rows have no ChEMBL molecule or target, so here the units are
source-independent:
- molecule = standard InChIKey of the activity molecule;
- target = the PDB-side target (core.structure_targets) the link goes through;
- triplet = (PDB entry, structure target, InChIKey);
- quadruplet = (PDB entry, CCD code, InChIKey, structure target).
The ChEMBL-only column is recomputed with the same units. ChEMBL target IDs and UniProt
accessions (ChEMBL and BindingDB targets; PDBbind has none) are reported besides.

High quality as in status report §3.6; for PDBbind and BindingDB (no assay confidence or
validity comment) only the structural criteria and a pChEMBL value apply.
"dup" marks BindingDB activities that ChEMBL also has through its import of BindingDB's
patent data (ChEMBL source 37; Q12).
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

BCG = Path("data/biochemgraph/2026-11-29/bioactivity_report_simple.tsv")

SETUP = [
    "SET work_mem = '1GB'",
    # Q12 duplicates: BindingDB patent measurements also in ChEMBL source 37.
    """CREATE TEMP TABLE dup AS
    WITH pb AS (SELECT activity_document_id, upper(regexp_replace(patent_id, '[^A-Za-z0-9]', '', 'g')) AS p
                FROM core.activity_documents WHERE source = 'bindingdb' AND patent_id IS NOT NULL),
         pc AS (SELECT activity_document_id, upper(regexp_replace(patent_id, '[^A-Za-z0-9]', '', 'g')) AS p
                FROM core.activity_documents WHERE source = 'chembl' AND src_id = 37),
         eb AS (SELECT e.activity_entry_id, pb.p, m.inchikey, x.standard_type, x.standard_relation, x.standard_value
                FROM pb JOIN core.activity_entry_details x USING (activity_document_id)
                JOIN core.activity_entries e USING (activity_entry_id)
                JOIN core.activity_molecules m USING (activity_molecule_id)),
         ec AS (SELECT pc.p, m.inchikey, x.standard_type, x.standard_relation, x.standard_value
                FROM pc JOIN core.activity_entry_details x USING (activity_document_id)
                JOIN core.activity_entries e USING (activity_entry_id)
                JOIN core.activity_molecules m USING (activity_molecule_id))
    SELECT DISTINCT eb.activity_entry_id FROM eb JOIN ec
      ON ec.p = eb.p AND ec.inchikey = eb.inchikey AND ec.standard_type = eb.standard_type
     AND ec.standard_relation IS NOT DISTINCT FROM eb.standard_relation
     AND ec.standard_value = eb.standard_value""",
    "CREATE UNIQUE INDEX ON dup (activity_entry_id)",
    # One row per entry link.
    """CREATE TEMP TABLE r AS
    SELECT d.pdb_id, d.comp_id, d.structure_ligand_instance_id AS copy,
           d.structure_target_id AS starget, d.molecule_link_type_id AS lvl, d.identity,
           d.has_site_mutation, d.site_coverage, d.is_best_link AS best, d.activity_source AS src,
           am.inchikey AS mkey, d.activity_molecule_id, d.activity_target_id, d.activity_sequence_id,
           d.activity_entry_id AS act, x.pchembl_value, x.data_validity_comment,
           a.confidence_score, pe.experimental_method AS method,
           d.activity_entry_id IN (SELECT activity_entry_id FROM dup) AS dup
    FROM derived.entry_link_details d
    JOIN core.activity_molecules am USING (activity_molecule_id)
    JOIN core.activity_entry_details x USING (activity_entry_id)
    LEFT JOIN core.activity_assays a ON a.activity_assay_id = x.activity_assay_id
    LEFT JOIN pdb_staging.entries pe ON pe.entry_id = d.pdb_id""",
    "ALTER TABLE r ADD COLUMN hq boolean",
    """UPDATE r SET hq = COALESCE(lvl <= 3 AND identity >= 95 AND NOT has_site_mutation
        AND site_coverage = 1 AND pchembl_value IS NOT NULL
        AND (src <> 'chembl' OR (confidence_score >= 8 AND data_validity_comment IS NULL)), false)""",
    "ANALYZE r",
    # ChEMBL IDs and UniProt accessions per link (for the ChEMBL-ID columns).
    """CREATE TEMP TABLE ids AS
    SELECT DISTINCT r.activity_molecule_id, r.activity_target_id, r.activity_sequence_id,
           t.chembl_id AS chembl_target, ts.accession
    FROM (SELECT DISTINCT activity_molecule_id, activity_target_id, activity_sequence_id FROM r) r
    JOIN core.activity_targets t USING (activity_target_id)
    LEFT JOIN core.activity_target_sequences ts
      ON ts.activity_target_id = r.activity_target_id AND ts.activity_sequence_id = r.activity_sequence_id""",
    "ANALYZE ids",
]

SOURCE_SETS = {
    "chembl": "src = 'chembl'",
    "chembl+pdbbind": "src IN ('chembl', 'pdbbind')",
    "chembl+bindingdb": "src IN ('chembl', 'bindingdb')",
    "all": "true",
}
SUBSETS = {
    "xray_levels_1_4": "lvl <= 4 AND method = 'X-ray'",
    "levels_1_4": "lvl <= 4",
    "best_levels_1_4": "best AND lvl <= 4",
    "high_quality": "hq",
    "all_levels": "true",
}
COUNTS = """count(DISTINCT pdb_id) AS pdb, count(DISTINCT comp_id) AS ccd,
    count(DISTINCT mkey) AS molecules, count(DISTINCT starget) AS structure_targets,
    count(DISTINCT (pdb_id, comp_id, mkey, starget)) AS quadruplets,
    count(DISTINCT (pdb_id, starget, mkey)) AS triplets,
    count(DISTINCT act) AS activities,
    count(DISTINCT act) FILTER (WHERE pchembl_value IS NOT NULL) AS pchembl_activities,
    count(DISTINCT act) FILTER (WHERE NOT dup) AS activities_without_q12_duplicates"""
ID_COUNTS = """count(DISTINCT m.chembl_id) FILTER (WHERE r.src = 'chembl') AS chembl_molecules,
    count(DISTINCT i.chembl_target) FILTER (WHERE r.src = 'chembl') AS chembl_targets,
    count(DISTINCT i.accession) AS uniprot_accessions"""

QUERIES = {
    "by_method_levels_1_4": f"""SELECT method, {COUNTS} FROM r WHERE lvl <= 4
        GROUP BY 1 ORDER BY 2 DESC""",
    "by_source_levels_1_4": f"SELECT src, {COUNTS} FROM r WHERE lvl <= 4 GROUP BY 1 ORDER BY 1",
    "by_source_xray_levels_1_4": f"""SELECT src, {COUNTS} FROM r WHERE lvl <= 4 AND method = 'X-ray'
        GROUP BY 1 ORDER BY 1""",
    # Reached only through PDBbind or BindingDB (levels 1-4, all methods / X-ray).
    "only_new_sources_levels_1_4": """WITH x AS (SELECT * FROM r WHERE lvl <= 4),
        c AS (SELECT * FROM x WHERE src = 'chembl')
      SELECT (SELECT count(DISTINCT pdb_id) FROM x WHERE pdb_id NOT IN (SELECT pdb_id FROM c)) AS pdb,
             (SELECT count(DISTINCT comp_id) FROM x WHERE comp_id NOT IN (SELECT comp_id FROM c)) AS ccd,
             (SELECT count(DISTINCT mkey) FROM x WHERE mkey NOT IN (SELECT mkey FROM c)) AS molecules,
             (SELECT count(DISTINCT starget) FROM x WHERE starget NOT IN (SELECT starget FROM c)) AS structure_targets,
             (SELECT count(*) FROM (SELECT DISTINCT pdb_id, starget, mkey FROM x
                                    EXCEPT SELECT DISTINCT pdb_id, starget, mkey FROM c) y) AS triplets""",
    "only_new_sources_by_source_levels_1_4": """WITH x AS (SELECT * FROM r WHERE lvl <= 4)
      SELECT s, count(*) AS pdb FROM (
        SELECT pdb_id, string_agg(DISTINCT src, '+' ORDER BY src) AS s FROM x GROUP BY 1) y
      WHERE s NOT LIKE '%chembl%' GROUP BY 1 ORDER BY 2 DESC""",
}

BCG_SETUP = [
    """CREATE TEMP TABLE bcg AS
    SELECT DISTINCT upper(pdb) AS pdb_id, lig, chembl_id_mol AS mol, chembl_id_tar AS target
    FROM bcg_raw""",
    "ANALYZE bcg",
    # Our ChEMBL triplets in ChEMBL IDs (as on 2026-12-03).
    """CREATE TEMP TABLE ours_chembl AS
    SELECT DISTINCT r.pdb_id, i.chembl_target AS target, m.chembl_id AS mol
    FROM r JOIN ids i USING (activity_molecule_id, activity_target_id, activity_sequence_id)
    JOIN core.activity_molecule_sources m ON m.activity_molecule_id = r.activity_molecule_id
    WHERE r.src = 'chembl'""",
    "CREATE INDEX ON ours_chembl (pdb_id, target, mol)",
    # Our (PDB entry, CCD code) pairs with the best level per source set.
    """CREATE TEMP TABLE pairs AS
    SELECT pdb_id, comp_id,
           min(lvl) FILTER (WHERE src = 'chembl') AS lvl_chembl,
           min(lvl) FILTER (WHERE src = 'pdbbind') AS lvl_pdbbind,
           min(lvl) FILTER (WHERE src = 'bindingdb') AS lvl_bindingdb,
           min(lvl) AS lvl_all,
           bool_or(hq AND src = 'chembl') AS hq_chembl,
           bool_or(hq AND src IN ('chembl', 'pdbbind')) AS hq_chembl_pdbbind,
           bool_or(hq AND src IN ('chembl', 'bindingdb')) AS hq_chembl_bindingdb,
           bool_or(hq) AS hq_all,
           bool_or(hq AND src = 'pdbbind') AS hq_pdbbind,
           bool_or(hq AND src = 'bindingdb') AS hq_bindingdb
    FROM r GROUP BY 1, 2""",
    "CREATE INDEX ON pairs (pdb_id, comp_id)",
    "ANALYZE pairs",
]

BCG_QUERIES = {
    "bcg_totals": """SELECT count(DISTINCT (pdb_id, target, mol)) AS triplets,
        count(DISTINCT pdb_id) AS pdb, count(DISTINCT (pdb_id, lig)) AS pdb_ligand_pairs FROM bcg""",
    "chembl_triplets_found": """SELECT count(*) AS bcg_triplets,
        count(*) FILTER (WHERE EXISTS (SELECT 1 FROM ours_chembl o
            WHERE o.pdb_id = b.pdb_id AND o.target = b.target AND o.mol = b.mol)) AS found
        FROM (SELECT DISTINCT pdb_id, target, mol FROM bcg) b""",
    # BioChemGraph's (PDB, ligand) pairs: linked by which sources, at which level.
    "bcg_pairs_linked": """WITH b AS (SELECT DISTINCT pdb_id, lig FROM bcg)
      SELECT count(*) AS pairs,
        count(*) FILTER (WHERE p.lvl_chembl IS NOT NULL) AS chembl_any,
        count(*) FILTER (WHERE p.lvl_all IS NOT NULL) AS all_any,
        count(*) FILTER (WHERE p.lvl_chembl <= 4) AS chembl_specific,
        count(*) FILTER (WHERE p.lvl_all <= 4) AS all_specific,
        count(*) FILTER (WHERE p.hq_chembl) AS chembl_hq,
        count(*) FILTER (WHERE p.hq_chembl_pdbbind) AS chembl_pdbbind_hq,
        count(*) FILTER (WHERE p.hq_chembl_bindingdb) AS chembl_bindingdb_hq,
        count(*) FILTER (WHERE least(p.lvl_chembl, p.lvl_bindingdb) IS NOT NULL) AS chembl_bindingdb_any,
        count(*) FILTER (WHERE least(p.lvl_chembl, p.lvl_bindingdb) <= 4) AS chembl_bindingdb_specific,
        count(*) FILTER (WHERE p.hq_all) AS all_hq,
        count(*) FILTER (WHERE p.lvl_chembl IS NULL AND p.lvl_all IS NOT NULL) AS only_new_any,
        count(*) FILTER (WHERE (p.lvl_chembl IS NULL OR p.lvl_chembl > 4) AND p.lvl_all <= 4) AS only_new_specific
      FROM b LEFT JOIN pairs p ON p.pdb_id = b.pdb_id AND p.comp_id = b.lig""",
    # The BioChemGraph triplets ChEMBL doesn't recover: does another source link the pair?
    "missed_triplets_new_sources": """WITH m AS (
        SELECT DISTINCT b.pdb_id, b.lig, b.target, b.mol FROM bcg b
        WHERE NOT EXISTS (SELECT 1 FROM ours_chembl o
                          WHERE o.pdb_id = b.pdb_id AND o.target = b.target AND o.mol = b.mol))
      SELECT count(*) AS missed,
        count(*) FILTER (WHERE p.lvl_pdbbind IS NOT NULL OR p.lvl_bindingdb IS NOT NULL) AS new_any,
        count(*) FILTER (WHERE least(p.lvl_pdbbind, p.lvl_bindingdb) <= 4) AS new_specific,
        count(*) FILTER (WHERE p.hq_pdbbind OR p.hq_bindingdb) AS new_hq,
        count(*) FILTER (WHERE p.lvl_pdbbind <= 4) AS pdbbind_specific,
        count(*) FILTER (WHERE p.lvl_bindingdb <= 4) AS bindingdb_specific
      FROM m LEFT JOIN pairs p ON p.pdb_id = m.pdb_id AND p.comp_id = m.lig""",
    # What we add: (PDB, CCD) pairs and PDB entries with a high-quality link absent from BioChemGraph.
    "extra_hq": """WITH bp AS (SELECT DISTINCT pdb_id, lig FROM bcg), be AS (SELECT DISTINCT pdb_id FROM bcg)
      SELECT s.name,
        count(*) FILTER (WHERE NOT EXISTS (SELECT 1 FROM bp WHERE bp.pdb_id = p.pdb_id AND bp.lig = p.comp_id)) AS pairs_not_in_bcg,
        count(DISTINCT p.pdb_id) FILTER (WHERE p.pdb_id NOT IN (SELECT pdb_id FROM be)) AS pdb_absent_from_bcg
      FROM pairs p CROSS JOIN LATERAL (VALUES ('chembl', p.hq_chembl), ('chembl+pdbbind', p.hq_chembl_pdbbind),
                                             ('chembl+bindingdb', p.hq_chembl_bindingdb), ('all', p.hq_all)) s(name, ok)
      WHERE s.ok GROUP BY 1 ORDER BY 2""",
    "extra_specific": """WITH bp AS (SELECT DISTINCT pdb_id, lig FROM bcg), be AS (SELECT DISTINCT pdb_id FROM bcg)
      SELECT s.name,
        count(*) FILTER (WHERE NOT EXISTS (SELECT 1 FROM bp WHERE bp.pdb_id = p.pdb_id AND bp.lig = p.comp_id)) AS pairs_not_in_bcg,
        count(DISTINCT p.pdb_id) FILTER (WHERE p.pdb_id NOT IN (SELECT pdb_id FROM be)) AS pdb_absent_from_bcg
      FROM pairs p CROSS JOIN LATERAL (VALUES ('chembl', p.lvl_chembl <= 4),
                                             ('chembl+pdbbind', least(p.lvl_chembl, p.lvl_pdbbind) <= 4),
                                             ('chembl+bindingdb', least(p.lvl_chembl, p.lvl_bindingdb) <= 4),
                                             ('all', p.lvl_all <= 4)) s(name, ok)
      WHERE s.ok GROUP BY 1 ORDER BY 2""",
    "extra_hq_pdb_by_method": """WITH be AS (SELECT DISTINCT pdb_id FROM bcg)
      SELECT pe.experimental_method, count(DISTINCT p.pdb_id) FILTER (WHERE p.hq_chembl) AS chembl,
             count(DISTINCT p.pdb_id) AS all_sources
      FROM pairs p JOIN pdb_staging.entries pe ON pe.entry_id = p.pdb_id
      WHERE p.hq_all AND p.pdb_id NOT IN (SELECT pdb_id FROM be) GROUP BY 1 ORDER BY 3 DESC""",
}


def rows(result) -> list[dict]:
    return [
        {k: (float(v) if hasattr(v, "is_finite") else v) for k, v in row._mapping.items()}
        for row in result
    ]


def main() -> None:
    database = sys.argv[1]
    url = make_url(str(get_settings().database_url)).set(database=database)
    out: dict = {}
    with create_engine(url).connect() as conn:
        for sql in SETUP:
            t0 = time.time()
            conn.execute(text(sql))
            print(f"setup {time.time() - t0:.0f} s: {sql.split()[0:4]}", file=sys.stderr)
        out["af"] = {}
        for sname, scond in SUBSETS.items():
            for oname, ocond in SOURCE_SETS.items():
                res = conn.execute(
                    text(f"""SELECT {COUNTS} FROM r WHERE ({scond}) AND ({ocond})""")
                ).one()
                ids = conn.execute(
                    text(f"""SELECT {ID_COUNTS} FROM r
                        JOIN ids i USING (activity_molecule_id, activity_target_id, activity_sequence_id)
                        LEFT JOIN core.activity_molecule_sources m
                          ON m.activity_molecule_id = r.activity_molecule_id AND r.src = 'chembl'
                        WHERE ({scond}) AND ({ocond})""")
                ).one()
                out["af"][f"{sname}/{oname}"] = dict(res._mapping) | dict(ids._mapping)
                print(sname, oname, out["af"][f"{sname}/{oname}"], file=sys.stderr)
        for name, sql in QUERIES.items():
            out[name] = rows(conn.execute(text(sql)))
            print(name, out[name], file=sys.stderr)
        conn.execute(
            text("""CREATE TEMP TABLE bcg_raw (pdb text, chain text, uniprot text, lig text,
                bmid text, inchikey text, chembl_id_mol text, chembl_id_tar text)""")
        )
        raw = conn.connection.dbapi_connection
        with raw.cursor() as cur, BCG.open(newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            cols = [
                "PDB",
                "CHAIN",
                "UNIPROT",
                "LIG",
                "BMID",
                "INCHIKEY",
                "CHEMBL_ID_MOL",
                "CHEMBL_ID_TAR",
            ]
            with cur.copy("COPY bcg_raw FROM STDIN") as copy:
                for row in reader:
                    copy.write_row([row[c] or None for c in cols])
        for sql in BCG_SETUP:
            conn.execute(text(sql))
        for name, sql in BCG_QUERIES.items():
            out[name] = rows(conn.execute(text(sql)))
            print(name, out[name], file=sys.stderr)
    Path(f"data/builds/paper_2026-12-11/compare_sources_{database}.json").write_text(
        json.dumps(out, indent=1, default=str)
    )


if __name__ == "__main__":
    main()
