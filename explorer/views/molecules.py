"""Molecules: look a compound up and see every version of it, on both sides, and its links."""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st
from rdkit import Chem

from common import (
    detect_molecule,
    has_column,
    molecule_index,
    public_id_sql,
    public_number,
    query,
    selected_row,
    show_molecule,
    show_table,
    sidebar,
)
from suggest import search_box

db, chembl = sidebar()
st.title("Molecules")

MODES = [
    "Auto",
    "ChEMBL ID",
    "VASTMOL ID",
    "Name (ChEMBL)",
    "InChIKey",
    "CCD code",
    "BindingDB monomer ID",
    "SMILES",
    "Activity molecule ID",
    "Structure molecule ID",
]

c1, c2 = st.columns([3, 1])
with c1:
    term, hint = search_box(
        "mol_q",
        "Search",
        lambda: molecule_index(db, chembl),
        placeholder="imatinib, CHEMBL941, STI, VASTMOL12, an InChIKey, BDBM13530, a SMILES …",
        help="Type a name to get suggestions (ChEMBL names and synonyms, PDB ligands); "
        "IDs, InChIKeys and SMILES are searched as typed (first entry, or Enter).",
    )
mode = c2.selectbox("Search by", MODES, key="mol_mode")


if not term:
    st.info(
        "Type an identifier. Auto mode recognizes ChEMBL IDs, public molecule IDs (VASTMOL), "
        "InChIKeys, CCD codes (upper case, "
        "≤ 5 characters), BindingDB monomer IDs, SMILES, and otherwise searches ChEMBL names."
    )
    st.stop()

if mode == "Auto":
    mode = hint or detect_molecule(term)
st.caption(f"Searching by **{mode}**")

ids = lambda df, col: [int(x) for x in df[col].dropna().unique()]  # noqa: E731

chembl_id: str | None = None
act_ids: list[int] = []
str_ids: list[int] = []

if mode == "Name (ChEMBL)":
    if not chembl:
        st.error("No ChEMBL database found.")
        st.stop()
    hits = query(
        chembl,
        """
        SELECT chembl_id, pref_name FROM molecule_dictionary WHERE pref_name ILIKE :q
        UNION
        SELECT md.chembl_id, md.pref_name FROM molecule_synonyms s
        JOIN molecule_dictionary md USING (molregno) WHERE s.synonyms ILIKE :q
        LIMIT 200
        """,
        {"q": f"%{term}%"},
    )
    if hits.empty:
        st.warning("No ChEMBL molecule with that name or synonym.")
        st.stop()
    options = [f"{r.chembl_id} · {r.pref_name or ''}" for r in hits.itertuples()]
    chembl_id = st.selectbox(f"{len(hits)} ChEMBL molecules match", options).split(" · ")[0]
elif mode == "ChEMBL ID":
    chembl_id = term.upper()
elif mode == "VASTMOL ID":
    number = public_number(term, "public_molecule_id")
    if number is None or not has_column(db, "core", "activity_molecules", "public_molecule_id"):
        st.error("Not a VASTMOL ID, or this database has no public IDs (built before D20).")
        st.stop()
    # The molecule itself and every molecule with it as a part (salts, mixtures).
    for side in ("activity", "structure"):
        found = ids(
            query(
                db,
                f"""SELECT {side}_molecule_id FROM core.{side}_molecules
                    WHERE public_molecule_id = :n
                    UNION SELECT {side}_molecule_id FROM core.{side}_molecule_parts
                    WHERE public_molecule_id = :n""",
                {"n": number},
            ),
            f"{side}_molecule_id",
        )
        if side == "activity":
            act_ids = found
        else:
            str_ids = found
elif mode == "InChIKey":
    act_ids = ids(
        query(
            db,
            """SELECT activity_molecule_id FROM core.activity_molecules WHERE inchikey = :k
               UNION SELECT activity_molecule_id FROM core.activity_molecule_parts
               WHERE inchikey = :k""",
            {"k": term},
        ),
        "activity_molecule_id",
    )
    str_ids = ids(
        query(
            db,
            """SELECT structure_molecule_id FROM core.structure_molecules WHERE inchikey = :k
               UNION SELECT structure_molecule_id FROM core.structure_molecule_parts
               WHERE inchikey = :k""",
            {"k": term},
        ),
        "structure_molecule_id",
    )
elif mode == "SMILES":
    mol = Chem.MolFromSmiles(term)
    if mol is None:
        st.error("RDKit cannot read this SMILES.")
        st.stop()
    key = Chem.MolToInchiKey(mol)
    st.caption(f"InChIKey of the input: `{key}` (matched against molecules and their parts)")
    show_molecule(term, 300, 200)
    act_ids = ids(
        query(
            db,
            """SELECT activity_molecule_id FROM core.activity_molecules WHERE inchikey = :k
               UNION SELECT activity_molecule_id FROM core.activity_molecule_parts
               WHERE inchikey = :k""",
            {"k": key},
        ),
        "activity_molecule_id",
    )
    str_ids = ids(
        query(
            db,
            """SELECT structure_molecule_id FROM core.structure_molecules WHERE inchikey = :k
               UNION SELECT structure_molecule_id FROM core.structure_molecule_parts
               WHERE inchikey = :k""",
            {"k": key},
        ),
        "structure_molecule_id",
    )
elif mode == "CCD code":
    code = term.upper()
    str_ids = ids(
        query(
            db,
            "SELECT structure_molecule_id FROM core.structure_molecule_sources WHERE comp_id = :c",
            {"c": code},
        ),
        "structure_molecule_id",
    )
    act_ids = ids(
        query(
            db,
            "SELECT activity_molecule_id FROM core.activity_molecule_sources WHERE comp_id = :c",
            {"c": code},
        ),
        "activity_molecule_id",
    )
elif mode == "BindingDB monomer ID":
    act_ids = ids(
        query(
            db,
            """SELECT activity_molecule_id FROM core.activity_molecule_sources
               WHERE bindingdb_monomer_id = :m""",
            {"m": int(re.sub(r"(?i)^BDBM", "", term))},
        ),
        "activity_molecule_id",
    )
elif mode == "Activity molecule ID":
    act_ids = [int(term)]
elif mode == "Structure molecule ID":
    str_ids = [int(term)]

# --------------------------------------------------------------------------- ChEMBL forms
if chembl_id:
    st.subheader(f"{chembl_id} in {chembl or 'ChEMBL'}: parent and salt forms")
    forms = pd.DataFrame()
    if chembl:
        forms = query(
            chembl,
            """
            WITH m AS (SELECT molregno FROM molecule_dictionary WHERE chembl_id = :id),
            p AS (SELECT coalesce((SELECT h.parent_molregno FROM molecule_hierarchy h
                                   JOIN m USING (molregno)), (SELECT molregno FROM m)) AS parent)
            SELECT md.chembl_id, md.pref_name,
              CASE WHEN md.molregno = p.parent THEN 'parent' ELSE 'salt / other form' END AS role,
              md.molecule_type, md.max_phase, cp.full_mwt, cs.canonical_smiles,
              cs.standard_inchi_key, md.molregno
            FROM molecule_dictionary md CROSS JOIN p
            LEFT JOIN molecule_hierarchy h ON h.molregno = md.molregno
            LEFT JOIN compound_structures cs ON cs.molregno = md.molregno
            LEFT JOIN compound_properties cp ON cp.molregno = md.molregno
            WHERE md.molregno = p.parent OR h.parent_molregno = p.parent
            ORDER BY (md.molregno = p.parent) DESC, md.chembl_id
            """,
            {"id": chembl_id},
        )
    if forms.empty:
        st.warning(f"{chembl_id} is not in {chembl}.")
        regnos = []
    else:
        show_table(forms, key="forms")
        regnos = ids(forms, "molregno")
    # Core molecules of the searched ID and of all its forms.
    src = query(
        db,
        """SELECT chembl_id, activity_molecule_id FROM core.activity_molecule_sources
           WHERE chembl_molregno = ANY(:r) OR chembl_id = :id""",
        {"r": regnos, "id": chembl_id},
    )
    act_ids = ids(src, "activity_molecule_id")
    missing = sorted(set(forms.get("chembl_id", [])) - set(src.chembl_id))
    if missing:
        st.caption(
            "Not in the core tables (no linkable part, failed standardization, or no linkable "
            f"activity): {', '.join(missing)}"
        )

if not act_ids and not str_ids:
    st.warning("No molecule found in the core tables.")
    st.stop()

# --------------------------------------------------------------------------- related molecules
# Every activity/structure molecule that shares a linkable part (by InChIKey) with a hit:
# the same compound from other sources, salts, mixtures.
keys = query(
    db,
    """SELECT inchikey FROM core.activity_molecule_parts
       WHERE activity_molecule_id = ANY(:a) AND is_linkable
       UNION SELECT inchikey FROM core.structure_molecule_parts
       WHERE structure_molecule_id = ANY(:s) AND is_linkable""",
    {"a": act_ids, "s": str_ids},
)["inchikey"].tolist()
related_act = ids(
    query(
        db,
        """SELECT DISTINCT activity_molecule_id FROM core.activity_molecule_parts
           WHERE inchikey = ANY(:k) AND is_linkable LIMIT 200""",
        {"k": keys},
    ),
    "activity_molecule_id",
)
related_str = ids(
    query(
        db,
        """SELECT DISTINCT structure_molecule_id FROM core.structure_molecule_parts
           WHERE inchikey = ANY(:k) AND is_linkable LIMIT 200""",
        {"k": keys},
    ),
    "structure_molecule_id",
)
all_act = sorted(set(act_ids) | set(related_act))
all_str = sorted(set(str_ids) | set(related_str))

ACT_SQL = """
SELECT m.activity_molecule_id, {vastmol}, m.source,
  (SELECT string_agg(DISTINCT coalesce(s.chembl_id, 'CCD ' || trim(s.comp_id),
                                       'BDBM' || s.bindingdb_monomer_id), ', ')
   FROM core.activity_molecule_sources s
   WHERE s.activity_molecule_id = m.activity_molecule_id) AS source_ids,
  m.smiles, m.inchikey, m.n_parts, m.n_linkable_parts, m.is_mixture,
  (SELECT count(*) FROM core.activity_entries e
   WHERE e.activity_molecule_id = m.activity_molecule_id) AS n_entries
FROM core.activity_molecules m WHERE m.activity_molecule_id = ANY(:ids)
ORDER BY m.activity_molecule_id
"""
STR_SQL = """
SELECT m.structure_molecule_id, {vastmol},
  (SELECT string_agg(trim(s.comp_id), ', ') FROM core.structure_molecule_sources s
   WHERE s.structure_molecule_id = m.structure_molecule_id) AS ccd_codes,
  m.smiles, m.inchikey, m.n_parts, m.n_linkable_parts, m.is_mixture,
  (SELECT count(DISTINCT pdb_id) FROM core.structure_entries e
   WHERE e.structure_molecule_id = m.structure_molecule_id) AS n_pdb_entries,
  (SELECT string_agg(pdb_id, ' ') FROM (SELECT DISTINCT pdb_id FROM core.structure_entries e
     WHERE e.structure_molecule_id = m.structure_molecule_id ORDER BY 1 LIMIT 12) x) AS pdb_ids
FROM core.structure_molecules m WHERE m.structure_molecule_id = ANY(:ids)
ORDER BY m.structure_molecule_id
"""
PARTS_SQL = """
SELECT part_index, {vastmol}, smiles, scaffold_smiles, inchikey, n_heavy_atoms, n_copies,
       is_organic, is_linkable, is_counterion, is_unwanted, excluded_as, n_stereoisomers,
       stereo_capped, error,
       inchi
FROM core.{side}_molecule_parts WHERE {side}_molecule_id = :id ORDER BY part_index
"""


def vastmol(table: str, alias: str = "m") -> str:
    return public_id_sql(db, alias, table, "public_molecule_id", "vastmol")


act = query(db, ACT_SQL.format(vastmol=vastmol("activity_molecules")), {"ids": all_act})
act.insert(
    1, "match", act.activity_molecule_id.map(lambda i: "hit" if i in act_ids else "same part")
)
stru = query(db, STR_SQL.format(vastmol=vastmol("structure_molecules")), {"ids": all_str})
stru.insert(
    1, "match", stru.structure_molecule_id.map(lambda i: "hit" if i in str_ids else "same part")
)

tab_a, tab_s, tab_l = st.tabs(
    [f"Activity molecules ({len(act)})", f"Structure molecules ({len(stru)})", "Molecule links"]
)

with tab_a:
    st.caption(
        "Standardized molecules (core) of the hit, plus every activity molecule from any source "
        "that shares a linkable part with it. Select a row to see its parts."
    )
    event = show_table(act, key="act_table", select=True)
    row = selected_row(event, act)
    if row is not None:
        parts = query(
            db,
            PARTS_SQL.format(
                side="activity",
                vastmol=public_id_sql(
                    db,
                    "activity_molecule_parts",
                    "activity_molecule_parts",
                    "public_molecule_id",
                    "vastmol",
                ),
            ),
            {"id": int(row.activity_molecule_id)},
        )
        st.markdown(f"**Parts of activity molecule {row.activity_molecule_id}** ({row.source_ids})")
        show_table(parts, key="act_parts")

with tab_s:
    st.caption(
        "PDB ligands (CCD) with the hit's InChIKey or sharing a linkable part with it. For "
        "structures linked only by stereo or scaffold, see the Molecule links tab."
    )
    if stru.empty:
        st.info("No structure molecule shares a linkable part with the hit.")
    else:
        event = show_table(stru, key="str_table", select=True)
        row = selected_row(event, stru)
        if row is not None:
            parts = query(
                db,
                PARTS_SQL.format(
                    side="structure",
                    vastmol=public_id_sql(
                        db,
                        "structure_molecule_parts",
                        "structure_molecule_parts",
                        "public_molecule_id",
                        "vastmol",
                    ),
                ),
                {"id": int(row.structure_molecule_id)},
            )
            st.markdown(f"**Parts of structure molecule {row.structure_molecule_id}**")
            show_table(parts, key="str_parts")

with tab_l:
    where = "l.activity_molecule_id = ANY(:a) OR l.structure_molecule_id = ANY(:s)"
    params = {"a": act_ids, "s": str_ids}
    summary = query(
        db,
        f"""SELECT lt.name AS link_type, count(*) AS n,
                   count(DISTINCT l.structure_molecule_id) AS structure_molecules,
                   count(DISTINCT l.activity_molecule_id) AS activity_molecules
            FROM derived.molecule_links l JOIN derived.molecule_link_types lt
              USING (molecule_link_type_id)
            WHERE {where} GROUP BY lt.molecule_link_type_id, lt.name
            ORDER BY lt.molecule_link_type_id""",
        params,
    )
    if summary.empty:
        st.info("No molecule links for the hit.")
        st.stop()
    st.caption("Links of the hit molecules themselves (not of the related ones).")
    st.dataframe(summary, hide_index=True)
    types = st.multiselect("Link types", summary.link_type.tolist(), default=summary.link_type[:4])
    limit = st.number_input("Rows", 10, 2000, 200, step=50)
    links = query(
        db,
        f"""
        SELECT lt.name AS link_type, l.subset_direction, l.same_inchi,
          l.structure_molecule_id,
          (SELECT string_agg(trim(s.comp_id), ', ') FROM core.structure_molecule_sources s
           WHERE s.structure_molecule_id = l.structure_molecule_id) AS ccd_codes,
          coalesce(sp.smiles, sm.smiles) AS structure_smiles,
          l.activity_molecule_id, am.source,
          (SELECT string_agg(DISTINCT coalesce(s.chembl_id, 'CCD ' || trim(s.comp_id),
                                               'BDBM' || s.bindingdb_monomer_id), ', ')
           FROM core.activity_molecule_sources s
           WHERE s.activity_molecule_id = l.activity_molecule_id) AS activity_source_ids,
          coalesce(ap.smiles, am.smiles) AS activity_smiles,
          CASE WHEN lt.name = 'scaffold' THEN ap.scaffold_smiles END AS scaffold_smiles
        FROM derived.molecule_links l
        JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
        JOIN core.activity_molecules am USING (activity_molecule_id)
        JOIN core.structure_molecules sm USING (structure_molecule_id)
        LEFT JOIN core.structure_molecule_parts sp USING (structure_molecule_part_id)
        LEFT JOIN core.activity_molecule_parts ap USING (activity_molecule_part_id)
        WHERE ({where}) AND lt.name = ANY(:types)
        ORDER BY l.molecule_link_type_id, l.structure_molecule_id, l.activity_molecule_id
        LIMIT :limit
        """,
        {**params, "types": types, "limit": int(limit)},
    )
    show_table(links, key="links_table")
