"""Targets: activity targets (ChEMBL, BindingDB, PDBbind) and PDB entries, with their links."""

from __future__ import annotations

import re

import streamlit as st

from common import (
    has_column,
    has_table,
    pdb_entries_sql,
    public_id_sql,
    public_number,
    query,
    selected_row,
    show_table,
    sidebar,
    target_index,
    target_label,
    target_sequence_sql,
)
from suggest import search_box

db = sidebar()
st.title("Targets")

c1, c2 = st.columns([3, 1])
with c1:
    term, hint = search_box(
        "tgt_q",
        "Search",
        lambda: target_index(db),
        placeholder="ABL1, kinase, CHEMBL203, P00533, 3QRJ, VASTTAR12 …",
        help="Type a name or gene to get suggestions (ChEMBL and BindingDB targets, UniProt "
        "genes and proteins); IDs are searched as typed (first entry, or Enter).",
    )
mode = c2.selectbox(
    "Search by",
    [
        "Auto",
        "ChEMBL target ID",
        "VASTTAR ID",
        "UniProt accession",
        "Name",
        "PDB ID",
        "Activity target ID",
    ],
    key="tgt_mode",
)

UNIPROT = r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"


def detect(t: str) -> str:
    if re.fullmatch(r"(?i)CHEMBL\d+", t):
        return "ChEMBL target ID"
    if re.fullmatch(r"(?i)VASTTAR\d+", t):
        return "VASTTAR ID"
    if re.fullmatch(r"[0-9][A-Za-z0-9]{3}", t):
        return "PDB ID"
    if re.fullmatch(UNIPROT, t.upper()):
        return "UniProt accession"
    return "Name"


if not term:
    st.info(
        "Search activity targets by ChEMBL target ID, public target ID (VASTTAR: one per set "
        "of protein sequences, shared with structure targets), UniProt accession or name "
        "(target name, "
        "preferred name, organism), or a PDB entry by its ID."
    )
    st.stop()
if mode == "Auto":
    mode = hint or detect(term)
st.caption(f"Searching by **{mode}**")


def open_entry_links(**filters) -> None:
    for k, v in filters.items():
        st.session_state[k] = v
    st.switch_page("views/entry_links.py")


# --------------------------------------------------------------------------- PDB entry
if mode == "PDB ID":
    pdb = term.upper()
    try:
        meta = query(
            db,
            """SELECT entry_id, experimental_method, resolution, initial_release_date, doi
               FROM pdb_staging.entries WHERE entry_id = :p""",
            {"p": pdb},
        )
        if not meta.empty:
            st.dataframe(meta, hide_index=True)
    except Exception:  # noqa: BLE001 - pdb_staging is optional
        pass
    st.markdown(f"[{pdb} at RCSB](https://www.rcsb.org/structure/{pdb})")
    chains = query(
        db,
        """SELECT c.asym_id, c.auth_asym_id, c.entity_id, c.polymer_type, c.organisms,
                  c.structure_sequence_id, s.length, s.sequence
           FROM core.structure_chains c LEFT JOIN core.structure_sequences s
             USING (structure_sequence_id)
           WHERE c.pdb_id = :p ORDER BY c.asym_id""",
        {"p": pdb},
    )
    entries = query(
        db,
        """SELECT e.structure_entry_id,
             (SELECT string_agg(trim(s.comp_id), ', ') FROM core.structure_molecule_sources s
              WHERE s.structure_molecule_id = e.structure_molecule_id) AS ligand,
             m.smiles, e.structure_target_id, t.n_sequences, e.n_instances,
             e.is_subject_of_investigation, e.is_covalent,
             (SELECT count(*) FROM derived.entry_links l
              WHERE l.structure_entry_id = e.structure_entry_id) AS n_entry_links
           FROM core.structure_entries e
           JOIN core.structure_molecules m USING (structure_molecule_id)
           JOIN core.structure_targets t USING (structure_target_id)
           WHERE e.pdb_id = :p ORDER BY e.structure_entry_id""",
        {"p": pdb},
    )
    if chains.empty and entries.empty:
        st.warning(f"{pdb} has no chains or entries in the core tables.")
        st.stop()
    st.subheader(f"Ligand × target entries ({len(entries)})")
    show_table(entries, key="pdb_entries")
    st.subheader(f"Chains ({len(chains)})")
    st.dataframe(chains, hide_index=True)
    st.subheader("Linked activity targets")
    linked = query(
        db,
        f"""SELECT tl.structure_target_id, t.activity_target_id, t.source, t.chembl_id,
                  coalesce(t.pref_name, t.name) AS name, {target_sequence_sql()},
                  t.target_type, t.organism, tl.best_identity, tl.best_coverage, tl.best_evalue,
                  tl.n_linked_structure_sequences, tl.n_structure_sequences,
                  tl.n_linked_activity_sequences, tl.n_activity_sequences
           FROM derived.target_links tl JOIN core.activity_targets t USING (activity_target_id)
           WHERE tl.structure_target_id = ANY(:ids)
           ORDER BY tl.structure_target_id, tl.best_bit_score DESC""",
        {"ids": [int(i) for i in entries.structure_target_id.unique()]},
    )
    st.dataframe(linked, hide_index=True)
    if st.button(f"Show entry links of {pdb}"):
        open_entry_links(el_pdb=pdb, el_target="", el_ligand="", el_molecule="")
    st.stop()

# --------------------------------------------------------------------------- activity targets
if mode == "ChEMBL target ID":
    where, params = "t.chembl_id = :q", {"q": term.upper()}
elif mode == "VASTTAR ID":
    number = public_number(term, "public_target_id")
    if number is None or not has_column(db, "core", "activity_targets", "public_target_id"):
        st.error("Not a VASTTAR ID, or this database has no public IDs (built before D20).")
        st.stop()
    where, params = "t.public_target_id = :q", {"q": number}
elif mode == "UniProt accession":
    where = """t.activity_target_id IN (SELECT activity_target_id
               FROM core.activity_target_sequences WHERE accession = :q)"""
    if has_table(db, "ids", "public_target_accessions"):
        # D21: also targets whose sequences carry it from another source (incl. SIFTS).
        where = f"""({where} OR t.public_target_id IN (SELECT public_target_id
                   FROM ids.public_target_accessions WHERE accession = :q))"""
    params = {"q": term.upper()}
elif mode == "Activity target ID":
    where, params = "t.activity_target_id = :q", {"q": int(term)}
else:
    where = "(t.name ILIKE :q OR t.pref_name ILIKE :q OR t.organism ILIKE :q)"
    params = {"q": f"%{term}%"}

vasttar = public_id_sql(db, "t", "activity_targets", "public_target_id", "vasttar")
targets = query(
    db,
    f"""
    SELECT t.activity_target_id, {vasttar}, t.source, t.chembl_id,
           coalesce(t.pref_name, t.name) AS name, {target_sequence_sql()}, t.target_type,
           t.organism, t.mutation, t.n_sequences,
           (SELECT string_agg(DISTINCT ts.accession, ' ') FROM core.activity_target_sequences ts
            WHERE ts.activity_target_id = t.activity_target_id) AS accessions,
           (SELECT count(*) FROM core.activity_entries e
            WHERE e.activity_target_id = t.activity_target_id) AS n_entries,
           (SELECT count(*) FROM derived.target_links tl
            WHERE tl.activity_target_id = t.activity_target_id) AS n_linked_structure_targets
    FROM core.activity_targets t WHERE {where}
    ORDER BY n_entries DESC LIMIT 300
    """,
    params,
)
if targets.empty:
    st.warning("No activity target found.")
    st.stop()

st.caption(f"{len(targets)} activity targets (at most 300). Select one for details.")
event = show_table(targets, key="targets", select=True, draw=False)
row = selected_row(event, targets)
if row is None:
    st.stop()

tid = int(row.activity_target_id)
label = target_label(row.chembl_id, row.name, row.mutation, row.source, tid)
if isinstance(row.chembl_id, str) and isinstance(row.name, str):
    label += f"  ·  {row.name}"
st.subheader(f"{label}  ·  {row.target_type}  ·  {row.source}")

if st.button("Show entry links of this target"):
    open_entry_links(el_target=f"id:{tid}", el_pdb="", el_ligand="", el_molecule="")

seqs, uniprot, links, summary = st.tabs(
    ["Sequences", "UniProt", "Linked structure targets", "Entry links"]
)
with seqs:
    s = query(
        db,
        """SELECT ts.accession, ts.is_variant, ts.chembl_component_id, s.activity_sequence_id,
                  s.length, s.sequence
           FROM core.activity_target_sequences ts JOIN core.activity_sequences s
             USING (activity_sequence_id)
           WHERE ts.activity_target_id = :t""",
        {"t": tid},
    )
    st.dataframe(s, hide_index=True)
    for r in s.itertuples():
        with st.expander(f"{r.accession or 'sequence'} · {r.length} residues"):
            st.code("\n".join(r.sequence[i : i + 60] for i in range(0, len(r.sequence), 60)))
with uniprot:
    if not has_table(db, "ids", "public_target_accessions"):
        st.info("This database has no UniProt table (built before D21, migration 0019).")
    else:
        acc = query(
            db,
            """SELECT a.accession, a.side, a.source, a.is_variant, a.sequence_md5
               FROM ids.public_target_accessions a
               JOIN core.activity_targets t USING (public_target_id)
               WHERE t.activity_target_id = :t
               ORDER BY a.accession, a.side, a.source""",
            {"t": tid},
        )
        st.caption(
            "Accessions annotated to this target's sequences by ChEMBL, BindingDB, and SIFTS "
            "(for the PDB chains with the same sequence), shared by every target with its "
            "VASTTAR."
        )
        st.dataframe(acc, hide_index=True)
with links:
    linked = query(
        db,
        """
        SELECT tl.structure_target_id, tl.best_identity, tl.best_coverage, tl.best_evalue,
               tl.best_bit_score, tl.n_linked_structure_sequences, tl.n_structure_sequences,
               tl.n_linked_activity_sequences, tl.n_activity_sequences,
               (SELECT count(*) FROM {pdb_entries} e
                WHERE e.structure_target_id = tl.structure_target_id) AS n_pdb_entries,
               (SELECT count(*) FROM {pdb_entries} e
                WHERE e.structure_target_id = tl.structure_target_id
                  AND e.n_structure_entries = 0) AS n_without_ligand,
               (SELECT string_agg(pdb_id, ' ') FROM (SELECT e.pdb_id
                  FROM {pdb_entries} e
                  WHERE e.structure_target_id = tl.structure_target_id ORDER BY 1 LIMIT 15) x)
                 AS pdb_ids
        FROM derived.target_links tl WHERE tl.activity_target_id = :t
        ORDER BY tl.best_bit_score DESC
        """.format(pdb_entries=pdb_entries_sql(db)),
        {"t": tid},
    )
    st.caption(
        f"{len(linked)} structure targets pass the D3 rule, in "
        f"{int(linked.n_pdb_entries.sum()):,} PDB entries; "
        f"{int(linked.n_without_ligand.sum()):,} of them have no usable ligand (apo "
        "structures or only excluded ligands) and so no entry links."
    )
    st.dataframe(linked, hide_index=True)
with summary:
    el = query(
        db,
        """
        SELECT lt.name AS link_type, count(*) AS entry_links,
               count(*) FILTER (WHERE d.is_best_link) AS best_links,
               count(*) FILTER (WHERE d.has_site_mutation) AS with_site_mutation,
               count(DISTINCT d.pdb_id) AS pdb_entries,
               count(DISTINCT d.activity_entry_id) AS activity_entries
        FROM derived.entry_link_details d
        JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
        WHERE d.activity_entry_id IN (SELECT activity_entry_id FROM core.activity_entries
                                      WHERE activity_target_id = :t)
        GROUP BY lt.molecule_link_type_id, lt.name ORDER BY lt.molecule_link_type_id
        """,
        {"t": tid},
    )
    st.dataframe(el, hide_index=True)
