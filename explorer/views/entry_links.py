"""Entry links: structure × activity entry pairs, filtered by target, PDB, ligand, molecule."""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st

from common import (
    best_links_sql,
    fmt,
    has_column,
    licensed,
    link_types,
    link_types_key,
    molecule_index,
    pdbbind_hidden_note,
    public_id_sql,
    query,
    selected_row,
    show_molecule,
    show_table,
    sidebar,
    tanimoto_slider,
    target_index,
    target_sequence_sql,
)
from suggest import search_box

db = sidebar()
st.title("Entry links")
pdbbind_hidden_note("Links to PDBbind measurements")

for k, v in {"el_target": "", "el_pdb": "", "el_ligand": "", "el_molecule": ""}.items():
    st.session_state.setdefault(k, v)

c = st.columns(4)
with c[0]:
    target, _ = search_box(
        "el_target",
        "Activity target",
        lambda: target_index(db),
        help="ChEMBL target ID, UniProt accession, or name part; type for suggestions",
    )
pdbs = c[1].text_input("PDB IDs", key="el_pdb", help="One or more, separated by spaces").strip()
with c[2]:
    ligand, _ = search_box(
        "el_ligand",
        "Ligand (CCD code)",
        lambda: molecule_index(db, chembl_names=False),
        modes={"CCD code"},
        help="A CCD code; type a code or ligand name for suggestions",
    )
    ligand = ligand.upper()
with c[3]:
    molecule, _ = search_box(
        "el_molecule",
        "Activity molecule",
        lambda: molecule_index(db),
        modes={"ChEMBL ID"},
        help="ChEMBL ID or BindingDB monomer ID (BDBM…); type a name for suggestions",
    )
c = st.columns([3, 2, 2, 1, 1, 1])
type_names = link_types(db)
types = c[0].multiselect(
    "Molecule link types",
    type_names,
    default=type_names,
    key=link_types_key("el_types", db, type_names),
)
source_options = ["chembl", "bindingdb"] + (["pdbbind"] if licensed() else [])
sources = c[1].multiselect(
    "Activity sources",
    source_options,
    default=source_options,
    key=f"el_sources_{len(source_options)}",  # a new widget when logging in or out
)
min_tanimoto = tanimoto_slider(c[2], "el_tanimoto", db)
best_only = c[3].checkbox(
    "Best links only",
    key="el_best",
    help="Per ligand copy and activity source: the most specific molecule link type left by "
    "the type and Tanimoto filters, and in it the best Tanimoto band, target and coefficient.",
)
mutation = c[4].selectbox("Site mutation", ["any", "yes", "no"], key="el_mut")
limit = c[5].number_input("Rows", 10, 5000, 200, step=100, key="el_limit")

where = ["lt.name = ANY(:types)", "d.activity_source = ANY(:sources)"]
params: dict = {"types": types, "sources": sources}
if min_tanimoto is not None:
    where.append("d.tanimoto >= :min_tanimoto")
    params["min_tanimoto"] = min_tanimoto
best_sql = best_links_sql(
    "d",
    all_types=set(types) == set(type_names),
    min_tanimoto=min_tanimoto,
    ranked=has_column(db, "derived", "entry_link_details", "level_rank"),
)
notes = []

if target:
    if target.startswith("id:"):
        tsql, tparams = "activity_target_id = :t", {"t": int(target[3:])}
    elif re.fullmatch(r"(?i)CHEMBL\d+", target):
        tsql, tparams = "chembl_id = :t", {"t": target.upper()}
    elif re.fullmatch(r"[A-Z0-9]{6,10}", target.upper()) and re.search(r"\d", target):
        tsql = """activity_target_id IN (SELECT activity_target_id
                  FROM core.activity_target_sequences WHERE accession = :t)"""
        tparams = {"t": target.upper()}
    else:
        tsql, tparams = "(name ILIKE :t OR pref_name ILIKE :t)", {"t": f"%{target}%"}
    tids = query(
        db,
        f"""SELECT activity_target_id, source, chembl_id, coalesce(pref_name, name) AS name,
                   {target_sequence_sql("activity_targets")}, target_type
            FROM core.activity_targets WHERE {tsql}""",
        tparams,
    )
    if tids.empty:
        st.warning("No activity target matches.")
        st.stop()
    notes.append(f"{len(tids)} activity targets")
    with st.expander(f"Matching activity targets ({len(tids)})"):
        st.dataframe(tids, hide_index=True)
    where.append(
        """d.activity_entry_id IN (SELECT activity_entry_id FROM core.activity_entries
           WHERE activity_target_id = ANY(:tids))"""
    )
    params["tids"] = [int(i) for i in tids.activity_target_id]
if pdbs:
    where.append("d.pdb_id = ANY(:pdbs)")
    params["pdbs"] = [p.upper() for p in re.split(r"[\s,;]+", pdbs) if p]
if ligand:
    smids = query(
        db,
        "SELECT structure_molecule_id FROM core.structure_molecule_sources WHERE comp_id = :c",
        {"c": ligand},
    )
    where.append(
        """d.structure_entry_id IN (SELECT structure_entry_id FROM core.structure_entries
           WHERE structure_molecule_id = ANY(:smids))"""
    )
    params["smids"] = [int(i) for i in smids.structure_molecule_id]
if molecule:
    if re.fullmatch(r"(?i)(BDBM)?\d+", molecule):
        msql = "bindingdb_monomer_id = :m"
        mparam = int(re.sub(r"(?i)^BDBM", "", molecule))
    else:
        msql, mparam = "chembl_id = :m", molecule.upper()
    amids = query(
        db,
        f"SELECT activity_molecule_id FROM core.activity_molecule_sources WHERE {msql}",
        {"m": mparam},
    )
    where.append(
        """d.activity_entry_id IN (SELECT activity_entry_id FROM core.activity_entries
           WHERE activity_molecule_id = ANY(:amids))"""
    )
    params["amids"] = [int(i) for i in amids.activity_molecule_id]
if best_only:
    where.append(best_sql)
if mutation != "any":
    where.append("d.has_site_mutation" if mutation == "yes" else "NOT d.has_site_mutation")

where_sql = " AND ".join(where)
FROM = """
FROM derived.entry_link_details d
JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
"""
total = query(db, f"SELECT count(*) AS n {FROM} WHERE {where_sql}", params).n.iat[0]

vastact = public_id_sql(db, "ae", "activity_entries", "public_activity_id", "vastact")
tanimoto_col = (
    "d.tanimoto, d.level_rank,"
    if has_column(db, "derived", "entry_link_details", "level_rank")
    else ""
)
rows = query(
    db,
    f"""
    SELECT d.entry_link_id, d.pdb_id, trim(d.comp_id) AS ligand, d.ligand_auth_asym_id AS chain,
           d.ligand_auth_seq_id AS resnum, lt.name AS link_type, {tanimoto_col}
           d.is_best_link AS best,
           d.activity_source AS source,
           {vastact},
           coalesce('CHEMBL_ACT ' || d.chembl_activity_id, 'BindingDB RS ' ||
                    d.bindingdb_reactant_set_id, 'PDBbind ' || d.pdbbind_pdb_id) AS activity,
           t.chembl_id AS target_chembl_id, coalesce(t.pref_name, t.name) AS target,
           {target_sequence_sql("t", "target_sequence")}, d.target_type,
           ad.standard_type, ad.standard_relation AS rel, ad.standard_value, ad.standard_units,
           ad.pchembl_value, d.identity, d.shorter_coverage AS coverage,
           d.has_site_mutation AS site_mut, d.site_mutations,
           sm.smiles AS structure_smiles, am.smiles AS activity_smiles,
           d.structure_entry_id, d.activity_entry_id
    {FROM}
    JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
    JOIN core.activity_entry_details ad ON ad.activity_entry_id = d.activity_entry_id
    JOIN core.activity_entries ae ON ae.activity_entry_id = d.activity_entry_id
    JOIN core.structure_molecules sm ON sm.structure_molecule_id = d.structure_molecule_id
    JOIN core.activity_molecules am ON am.activity_molecule_id = d.activity_molecule_id
    WHERE {where_sql}
    ORDER BY d.entry_link_id
    LIMIT :limit
    """,
    {**params, "limit": int(limit)},
)
shown = f"showing the first {fmt(len(rows))}" if total > len(rows) else "all shown"
st.caption(f"**{fmt(total)}** entry links match ({shown}). Select a row for details.")
if rows.empty:
    st.stop()

with st.expander("Summary of the matching links"):
    summ = query(
        db,
        f"""SELECT lt.name AS link_type, d.activity_source AS source, count(*) AS n,
                   count(*) FILTER (WHERE {best_sql}) AS best,
                   count(DISTINCT d.pdb_id) AS pdb_entries,
                   count(DISTINCT d.activity_entry_id) AS activity_entries
            {FROM} WHERE {where_sql}
            GROUP BY lt.molecule_link_type_id, lt.name, d.activity_source
            ORDER BY lt.molecule_link_type_id, d.activity_source""",
        params,
    )
    st.dataframe(summ, hide_index=True)

event = show_table(rows, key="el_rows", select=True, height=600)
row = selected_row(event, rows)
if row is None:
    st.stop()

# --------------------------------------------------------------------------- one link
detail = query(
    db,
    "SELECT * FROM derived.entry_link_details WHERE entry_link_id = :i",
    {"i": int(row.entry_link_id)},
).iloc[0]
act = query(
    db,
    """
    SELECT ad.*, a.chembl_id AS assay_chembl_id, a.description AS assay_description,
           a.assay_type, a.confidence_score, doc.chembl_id AS document_chembl_id, doc.title,
           doc.journal, doc.year, doc.doi, doc.pubmed_id, doc.patent_id
    FROM core.activity_entry_details ad
    LEFT JOIN core.activity_assays a USING (activity_assay_id)
    LEFT JOIN core.activity_documents doc ON doc.activity_document_id = ad.activity_document_id
    WHERE ad.activity_entry_id = :e
    """,
    {"e": int(row.activity_entry_id)},
).iloc[0]

st.subheader(
    f"{row.pdb_id} · {row.ligand} {row.chain} {row.resnum}  ⟷  {row.activity}  ({row.link_type})"
)
left, right = st.columns(2)
with left:
    st.markdown(
        f"**Structure ligand** · [{row.pdb_id} at RCSB](https://www.rcsb.org/structure/{row.pdb_id})"
    )
    show_molecule(row.structure_smiles, 420, 300)
    st.code(row.structure_smiles, language=None, wrap_lines=True)
with right:
    src_ids = query(
        db,
        """SELECT string_agg(DISTINCT coalesce(chembl_id, 'CCD ' || trim(comp_id),
                                               'BDBM' || bindingdb_monomer_id), ', ') AS ids
           FROM core.activity_molecule_sources WHERE activity_molecule_id = :m""",
        {"m": int(detail.activity_molecule_id)},
    ).ids.iat[0]
    st.markdown(f"**Activity molecule** · {src_ids}")
    show_molecule(row.activity_smiles, 420, 300)
    st.code(row.activity_smiles, language=None, wrap_lines=True)

value = " ".join(
    str(v)
    for v in (act.standard_type, act.standard_relation, act.standard_value, act.standard_units)
    if v is not None and not pd.isna(v)
)
st.markdown(
    f"**Activity:** {value or '–'} · pChEMBL {act.pchembl_value if act.pchembl_value else '–'}  \n"
    f"**Target:** {row.target_chembl_id or ''} {row.target} ({row.target_type}) · identity "
    f"{row.identity} %, coverage {row.coverage} %"
    + (f"  \n**Site mutations:** {row.site_mutations}" if row.site_mut else "")
)
if act.assay_description:
    st.markdown(f"**Assay** {act.assay_chembl_id or ''}: {act.assay_description}")
if act.title or act.doi:
    doi = f" · [doi:{act.doi}](https://doi.org/{act.doi})" if act.doi else ""
    st.markdown(
        f"**Document** {act.document_chembl_id or ''}: {act.title or ''} "
        f"({act.journal or ''} {act.year or ''}){doi}"
    )

a, b = st.columns(2)
with a:
    st.markdown("**entry_link_details**")
    st.dataframe(detail.astype(str).rename("value"), width="stretch", height=500)
with b:
    st.markdown("**activity_entry_details, assay, document**")
    st.dataframe(act.astype(str).rename("value"), width="stretch", height=500)
