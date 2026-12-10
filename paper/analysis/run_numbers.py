"""Counts of the current build and links, for the manuscript's methods and results.

Usage: uv run python paper/analysis/run_numbers.py [database]   (default linker)
Writes data/builds/paper_2026-12-10/run_numbers_<database>.json. Read-only.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from sqlalchemy import create_engine, text
from sqlalchemy.engine import make_url

from linktothevast.config import get_settings

OUT = Path("data/builds/paper_2026-12-10")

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
    "tautomeric_stereo_only": "SELECT count(*) FROM derived.molecule_links WHERE tautomeric_stereo_only",
    "copies_with_molecule_link": """SELECT count(*) FROM core.structure_ligand_instances i
        WHERE EXISTS (SELECT 1 FROM core.structure_entries e JOIN derived.molecule_links ml USING (structure_molecule_id)
                      WHERE e.structure_entry_id = i.structure_entry_id)""",
    "entry_links": "SELECT count(*) FROM derived.entry_links",
    "entry_links_mutation": "SELECT count(*) FROM derived.entry_link_details WHERE has_site_mutation",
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
    "best_by_source": """SELECT activity_source, count(*) AS links,
        count(DISTINCT structure_ligand_instance_id) AS copies
        FROM derived.entry_link_details WHERE is_best_link GROUP BY 1 ORDER BY 1""",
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
