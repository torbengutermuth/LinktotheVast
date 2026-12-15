"""Diversity of the linked dataset (all three sources), for the manuscript.

Usage: uv run python diversity.py   (databases linker and chembl_37)
Writes diversity.json next to this file. Read-only except for session temp tables.

Dataset: entry links at the specific molecule levels 1-4 (identical, parent, set_subset,
stereo_different), all sources, all methods; "hq" = the high-quality core (status report
§3.6; for PDBbind and BindingDB without the assay criteria).

Proteins are annotated source-independently: every linked PDB chain sequence gets the
UniProt accession of its best linked (D3) activity sequence that carries one (ChEMBL or
BindingDB target components), and that accession ChEMBL 37's protein classification
(levels 1 and 2) and organism (component_sequences).
"""

from __future__ import annotations

import json
import statistics
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from sqlalchemy import create_engine, text
from sqlalchemy.engine import make_url

from linktothevast.config import get_settings

RDLogger.DisableLog("rdApp.*")
OUT = Path("data/builds/paper_2026-12-15/diversity.json")


def engine(database: str):
    return create_engine(make_url(str(get_settings().database_url)).set(database=database))


def protein_classes() -> list[tuple[str, str, str, str]]:
    """(accession, organism, level-1 class, level-2 class) from ChEMBL 37."""
    with engine("chembl_37").connect() as c:
        classes = {
            r.protein_class_id: (r.parent_id, r.pref_name, r.class_level)
            for r in c.execute(
                text(
                    "SELECT protein_class_id, parent_id, pref_name, class_level"
                    " FROM protein_classification"
                )
            )
        }
        comps = c.execute(
            text("""SELECT cs.accession, cs.organism, cc.protein_class_id
                    FROM component_sequences cs
                    LEFT JOIN component_class cc USING (component_id)
                    WHERE cs.accession IS NOT NULL ORDER BY cs.accession, cc.protein_class_id""")
        ).all()

    def lineage(pid):
        names = {}
        while pid is not None and pid in classes:
            parent, name, level = classes[pid]
            names[level] = name
            pid = parent
        return names.get(1), names.get(2)

    out = {}
    for acc, organism, pid in comps:
        if acc in out and out[acc][2] is not None:
            continue
        l1, l2 = lineage(pid) if pid is not None else (None, None)
        out[acc] = (organism, l1, l2)
    return [
        (a, o, l1 or "Unclassified", l2 or l1 or "Unclassified") for a, (o, l1, l2) in out.items()
    ]


SETUP = [
    "SET work_mem = '1GB'",
    """CREATE TEMP TABLE r AS
    SELECT d.pdb_id, d.comp_id, d.structure_ligand_instance_id AS copy, d.structure_molecule_id,
           d.structure_sequence_id, d.molecule_link_type_id AS lvl, d.identity, d.has_site_mutation,
           d.site_coverage, d.activity_source AS src, d.activity_entry_id AS act,
           x.pchembl_value, x.standard_type, x.data_validity_comment, a.confidence_score,
           pe.experimental_method AS method, pe.resolution,
           left(pe.initial_release_date, 4)::int AS year
    FROM derived.entry_link_details d
    JOIN core.activity_entry_details x USING (activity_entry_id)
    LEFT JOIN core.activity_assays a ON a.activity_assay_id = x.activity_assay_id
    LEFT JOIN pdb_staging.entries pe ON pe.entry_id = d.pdb_id
    WHERE d.molecule_link_type_id <= 4""",
    "ALTER TABLE r ADD COLUMN hq boolean",
    """UPDATE r SET hq = COALESCE(lvl <= 3 AND identity >= 95 AND NOT has_site_mutation
        AND site_coverage = 1 AND pchembl_value IS NOT NULL
        AND (src <> 'chembl' OR (confidence_score >= 8 AND data_validity_comment IS NULL)), false)""",
    "ANALYZE r",
    # Best accession per linked structure sequence.
    """CREATE TEMP TABLE seqacc AS
    SELECT DISTINCT ON (sm.structure_sequence_id) sm.structure_sequence_id, ats.accession, sm.identity
    FROM derived.sequence_matches sm
    JOIN core.activity_target_sequences ats ON ats.activity_sequence_id = sm.activity_sequence_id
    WHERE sm.is_linked AND ats.accession IS NOT NULL
      AND sm.structure_sequence_id IN (SELECT DISTINCT structure_sequence_id FROM r)
    ORDER BY sm.structure_sequence_id, sm.identity DESC, sm.bit_score DESC, ats.accession""",
    "CREATE TEMP TABLE acc (accession text PRIMARY KEY, organism text, l1 text, l2 text)",
]

QUERIES = {
    "totals": """SELECT count(DISTINCT pdb_id) AS pdb, count(DISTINCT comp_id) AS ccd,
        count(DISTINCT structure_molecule_id) AS structure_molecules,
        count(DISTINCT structure_sequence_id) AS structure_sequences,
        count(DISTINCT s.accession) AS proteins, count(DISTINCT act) AS activities,
        count(DISTINCT pdb_id) FILTER (WHERE s.accession IS NULL) AS pdb_without_accession_link,
        count(DISTINCT structure_sequence_id) FILTER (WHERE s.accession IS NULL) AS sequences_without_accession
        FROM r LEFT JOIN seqacc s USING (structure_sequence_id)""",
    "totals_hq": """SELECT count(DISTINCT pdb_id) AS pdb, count(DISTINCT comp_id) AS ccd,
        count(DISTINCT s.accession) AS proteins, count(DISTINCT act) AS activities
        FROM r LEFT JOIN seqacc s USING (structure_sequence_id) WHERE hq""",
    "class_l1": """SELECT COALESCE(a.l1, 'No UniProt match') AS class, count(DISTINCT r.pdb_id) AS pdb,
        count(DISTINCT s.accession) AS proteins, count(DISTINCT r.comp_id) AS ccd,
        count(DISTINCT r.act) AS activities,
        count(DISTINCT r.pdb_id) FILTER (WHERE r.hq) AS pdb_hq,
        count(DISTINCT r.pdb_id) FILTER (WHERE r.src = 'chembl') AS pdb_chembl,
        count(DISTINCT r.pdb_id) FILTER (WHERE r.src = 'pdbbind') AS pdb_pdbbind,
        count(DISTINCT r.pdb_id) FILTER (WHERE r.src = 'bindingdb') AS pdb_bindingdb
        FROM r LEFT JOIN seqacc s USING (structure_sequence_id) LEFT JOIN acc a USING (accession)
        GROUP BY 1 ORDER BY 2 DESC""",
    "class_l2": """SELECT COALESCE(a.l2, 'No UniProt match') AS class, count(DISTINCT r.pdb_id) AS pdb,
        count(DISTINCT s.accession) AS proteins, count(DISTINCT r.comp_id) AS ccd
        FROM r LEFT JOIN seqacc s USING (structure_sequence_id) LEFT JOIN acc a USING (accession)
        GROUP BY 1 ORDER BY 2 DESC LIMIT 20""",
    "organism": """SELECT COALESCE(a.organism, 'No UniProt match') AS organism, count(DISTINCT r.pdb_id) AS pdb,
        count(DISTINCT s.accession) AS proteins
        FROM r LEFT JOIN seqacc s USING (structure_sequence_id) LEFT JOIN acc a USING (accession)
        GROUP BY 1 ORDER BY 2 DESC LIMIT 12""",
    "n_organisms": """SELECT count(DISTINCT a.organism) FROM r JOIN seqacc s USING (structure_sequence_id)
        JOIN acc a USING (accession)""",
    "top_proteins": """SELECT s.accession, count(DISTINCT r.pdb_id) AS pdb, count(DISTINCT r.comp_id) AS ccd
        FROM r JOIN seqacc s USING (structure_sequence_id) GROUP BY 1 ORDER BY 2 DESC LIMIT 15""",
    "protein_pdb_counts": """SELECT n, count(*) AS proteins FROM (
        SELECT s.accession, count(DISTINCT r.pdb_id) AS n FROM r JOIN seqacc s USING (structure_sequence_id)
        GROUP BY 1) x GROUP BY 1 ORDER BY 1""",
    # Ligand chemistry: linkable parts of linked structure molecules.
    "scaffolds": """WITH m AS (SELECT DISTINCT structure_molecule_id FROM r),
        p AS (SELECT p.* FROM core.structure_molecule_parts p JOIN m USING (structure_molecule_id) WHERE p.is_linkable)
        SELECT count(DISTINCT structure_molecule_id) AS molecules,
               count(DISTINCT scaffold_smiles) AS scaffolds,
               count(DISTINCT structure_molecule_id) FILTER (WHERE scaffold_smiles IS NULL) AS acyclic_parts_molecules,
               (SELECT count(*) FROM (SELECT scaffold_smiles FROM p WHERE scaffold_smiles IS NOT NULL
                  GROUP BY 1 HAVING count(DISTINCT structure_molecule_id) = 1) x) AS singleton_scaffolds
        FROM p""",
    "scaffolds_hq": """WITH m AS (SELECT DISTINCT structure_molecule_id FROM r WHERE hq)
        SELECT count(DISTINCT p.structure_molecule_id) AS molecules, count(DISTINCT p.scaffold_smiles) AS scaffolds
        FROM core.structure_molecule_parts p JOIN m USING (structure_molecule_id) WHERE p.is_linkable""",
    "top_scaffolds": """WITH m AS (SELECT DISTINCT structure_molecule_id FROM r)
        SELECT p.scaffold_smiles, count(DISTINCT p.structure_molecule_id) AS molecules
        FROM core.structure_molecule_parts p JOIN m USING (structure_molecule_id)
        WHERE p.is_linkable AND p.scaffold_smiles IS NOT NULL GROUP BY 1 ORDER BY 2 DESC LIMIT 10""",
    "method": """SELECT method, count(DISTINCT pdb_id) AS pdb, count(DISTINCT pdb_id) FILTER (WHERE hq) AS pdb_hq
        FROM r GROUP BY 1 ORDER BY 2 DESC""",
    "resolution": """SELECT CASE WHEN resolution IS NULL THEN 'none' WHEN resolution <= 1.5 THEN 'a <=1.5'
          WHEN resolution <= 2.0 THEN 'b 1.5-2.0' WHEN resolution <= 2.5 THEN 'c 2.0-2.5'
          WHEN resolution <= 3.0 THEN 'd 2.5-3.0' ELSE 'e >3.0' END AS bin, count(DISTINCT pdb_id) AS pdb
        FROM r GROUP BY 1 ORDER BY 1""",
    "resolution_median": """SELECT percentile_cont(0.5) WITHIN GROUP (ORDER BY resolution) FROM
        (SELECT DISTINCT pdb_id, resolution FROM r WHERE resolution IS NOT NULL) x""",
    "year": """SELECT CASE WHEN year < 2000 THEN 'a <2000' WHEN year < 2005 THEN 'b 2000-2004'
          WHEN year < 2010 THEN 'c 2005-2009' WHEN year < 2015 THEN 'd 2010-2014'
          WHEN year < 2020 THEN 'e 2015-2019' WHEN year < 2025 THEN 'f 2020-2024' ELSE 'g 2025-2026' END AS bin,
          count(DISTINCT pdb_id) AS pdb FROM r GROUP BY 1 ORDER BY 1""",
    "endpoints": """SELECT standard_type, count(DISTINCT act) AS activities,
        count(DISTINCT act) FILTER (WHERE pchembl_value IS NOT NULL) AS pchembl
        FROM r GROUP BY 1 ORDER BY 2 DESC LIMIT 8""",
    "pchembl_bins": """SELECT CASE WHEN p < 5 THEN 'a <5' WHEN p < 6 THEN 'b 5-6' WHEN p < 7 THEN 'c 6-7'
          WHEN p < 8 THEN 'd 7-8' WHEN p < 9 THEN 'e 8-9' ELSE 'f >=9' END AS bin, count(*) AS activities
        FROM (SELECT DISTINCT act, pchembl_value AS p FROM r WHERE pchembl_value IS NOT NULL) x GROUP BY 1 ORDER BY 1""",
    "pchembl_stats": """SELECT percentile_cont(ARRAY[0.25, 0.5, 0.75]) WITHIN GROUP (ORDER BY p) AS q
        FROM (SELECT DISTINCT act, pchembl_value AS p FROM r WHERE pchembl_value IS NOT NULL) x""",
    "ligands_per_pdb": """SELECT percentile_cont(0.5) WITHIN GROUP (ORDER BY n), max(n) FROM
        (SELECT pdb_id, count(DISTINCT comp_id) n FROM r GROUP BY 1) x""",
    "molecule_ids": "SELECT DISTINCT r.structure_molecule_id, r.hq FROM r",
}


def properties(conn) -> dict:
    """RDKit descriptors of the linked structure molecules (CCD ligands), whole molecule."""
    hq_ids = {
        row[0]
        for row in conn.execute(text("SELECT DISTINCT structure_molecule_id FROM r WHERE hq"))
    }
    rows = conn.execute(
        text("""SELECT m.structure_molecule_id, m.smiles FROM core.structure_molecules m
                WHERE m.structure_molecule_id IN (SELECT structure_molecule_id FROM r)""")
    ).all()
    values: dict[str, list[float]] = {}
    values_hq: dict[str, list[float]] = {}
    ro5 = Counter()
    for molecule_id, smiles in rows:
        mol = Chem.MolFromSmiles(smiles.split(" |")[0]) if smiles else None
        if mol is None:
            ro5["unparsed"] += 1
            continue
        d = {
            "mw": Descriptors.MolWt(mol),
            "heavy_atoms": mol.GetNumHeavyAtoms(),
            "clogp": Crippen.MolLogP(mol),
            "hbd": Lipinski.NumHDonors(mol),
            "hba": Lipinski.NumHAcceptors(mol),
            "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "rings": rdMolDescriptors.CalcNumRings(mol),
            "fsp3": rdMolDescriptors.CalcFractionCSP3(mol),
            "qed": QED.qed(mol),
        }
        violations = (d["mw"] > 500) + (d["clogp"] > 5) + (d["hbd"] > 5) + (d["hba"] > 10)
        ro5["ro5_ok" if violations <= 1 else "ro5_violated"] += 1
        for k, v in d.items():
            values.setdefault(k, []).append(v)
            if molecule_id in hq_ids:
                values_hq.setdefault(k, []).append(v)

    def summary(vals):
        return {
            k: {
                "median": statistics.median(v),
                "q1": statistics.quantiles(v, n=4)[0],
                "q3": statistics.quantiles(v, n=4)[2],
                "n": len(v),
            }
            for k, v in vals.items()
        }

    mw = values["mw"]
    return {
        "all": summary(values),
        "hq": summary(values_hq),
        "ro5": dict(ro5),
        "mw_bins": dict(
            Counter(
                "a <200"
                if x < 200
                else "b 200-300"
                if x < 300
                else "c 300-400"
                if x < 400
                else "d 400-500"
                if x < 500
                else "e 500-700"
                if x < 700
                else "f >=700"
                for x in mw
            )
        ),
    }


def plain(value):
    if isinstance(value, list):
        return [plain(v) for v in value]
    return float(value) if hasattr(value, "is_finite") else value


def main() -> None:
    classes = protein_classes()
    print(f"{len(classes)} ChEMBL accessions", file=sys.stderr)
    out: dict = {}
    with engine("linker").connect() as conn:
        for sql in SETUP:
            conn.execute(text(sql))
        raw = conn.connection.dbapi_connection
        with raw.cursor() as cur, cur.copy("COPY acc FROM STDIN") as copy:
            for row in classes:
                copy.write_row(row)
        conn.execute(text("ANALYZE acc"))
        conn.execute(text("ANALYZE seqacc"))
        for name, sql in QUERIES.items():
            if name == "molecule_ids":
                continue
            res = conn.execute(text(sql))
            out[name] = [{k: plain(v) for k, v in row._mapping.items()} for row in res]
            print(name, out[name], file=sys.stderr)
        out["properties"] = properties(conn)
        print("properties", out["properties"], file=sys.stderr)
        # Names of the top proteins.
    accs = [r["accession"] for r in out["top_proteins"]]
    with engine("chembl_37").connect() as c:
        names = dict(
            c.execute(
                text(
                    "SELECT accession, description FROM component_sequences WHERE accession = ANY(:a)"
                ),
                {"a": accs},
            ).all()
        )
    for r in out["top_proteins"]:
        r["name"] = names.get(r["accession"])
    OUT.write_text(json.dumps(out, indent=1, default=str))
    print("top_proteins", out["top_proteins"], file=sys.stderr)


if __name__ == "__main__":
    main()
