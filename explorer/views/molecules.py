"""Molecules: look a compound up and see every version of it, on both sides, and its links."""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st
from rdkit import Chem

from common import (
    detect_molecule,
    has_column,
    metric,
    molecule_index,
    pdbbind_hidden_note,
    public_id_sql,
    public_number,
    query,
    selected_row,
    show_molecule,
    show_table,
    sidebar,
    tanimoto_slider,
)
from suggest import search_box

db = sidebar()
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
        lambda: molecule_index(db),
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
    # ChEMBL's names and synonyms, copied by ``build activity`` for the build's compounds
    # and their salt forms (core.activity_chembl_molecules, activity_molecule_names).
    hits = query(
        db,
        """
        SELECT DISTINCT c.chembl_id, c.pref_name
        FROM core.activity_molecule_names n
        JOIN core.activity_chembl_molecules c USING (activity_chembl_molecule_id)
        WHERE n.name ILIKE :q
        ORDER BY c.chembl_id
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
    st.subheader(f"{chembl_id} in ChEMBL: parent and salt forms")
    # ChEMBL's molecule_hierarchy, copied by ``build activity`` for the families of the
    # build's compounds (core.activity_chembl_molecules).
    forms = query(
        db,
        """
        WITH m AS (SELECT chembl_molregno, parent_molregno FROM core.activity_chembl_molecules
                   WHERE chembl_id = :id),
        p AS (SELECT coalesce(parent_molregno, chembl_molregno) AS parent FROM m)
        SELECT c.chembl_id, c.pref_name,
          CASE WHEN c.chembl_molregno = p.parent THEN 'parent' ELSE 'salt / other form' END
            AS role,
          c.molecule_type, c.max_phase, c.full_mwt, c.smiles AS canonical_smiles,
          c.inchikey AS standard_inchi_key, c.chembl_molregno AS molregno
        FROM core.activity_chembl_molecules c CROSS JOIN p
        WHERE c.chembl_molregno = p.parent OR c.parent_molregno = p.parent
        ORDER BY (c.chembl_molregno = p.parent) DESC, c.chembl_id
        """,
        {"id": chembl_id},
    )
    if forms.empty:
        st.warning(
            f"{chembl_id} is not in this build, nor a salt form of a compound in it (or the "
            "build predates the ChEMBL family tables)."
        )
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

# Every PDB entry with a ligand copy of the given structure molecules (by their CCD codes):
# the entry's metadata, the protein chains the copies touch (RCSB's neighbours, ≤ ~5 Å) with
# their names, organisms and UniProt accessions (SIFTS), and what the entry links to.
PDB_SQL = """
WITH codes AS (
  SELECT comp_id, structure_molecule_id FROM core.structure_molecule_sources
  WHERE structure_molecule_id = ANY(:ids)),
inst AS (
  SELECT l.entry_id AS pdb_id, c.structure_molecule_id,
    string_agg(DISTINCT trim(l.comp_id), ', ') AS ligand, count(*) AS copies,
    bool_or(l.is_subject_of_investigation) AS of_interest,
    bool_or(l.is_covalent_to_polymer) AS covalent, array_agg(l.asym_id) AS asyms
  FROM codes c JOIN pdb_staging.ligand_instances l ON l.comp_id = c.comp_id
  GROUP BY 1, 2)
SELECT i.pdb_id, i.ligand, i.structure_molecule_id, en.experimental_method AS method,
  en.resolution, left(en.initial_release_date::text, 10) AS released, i.copies,
  i.of_interest, i.covalent, ch.chains, ch.proteins, ch.organisms, ch.uniprot, {vasttar},
  coalesce(lk.linked_activities, 0) AS linked_activities,
  coalesce(lk.best_links, 0) AS best_links, lk.sources
FROM inst i
LEFT JOIN pdb_staging.entries en ON en.entry_id = i.pdb_id
LEFT JOIN core.structure_entries e
  ON e.pdb_id = i.pdb_id AND e.structure_molecule_id = i.structure_molecule_id
LEFT JOIN core.structure_targets t ON t.structure_target_id = e.structure_target_id
LEFT JOIN LATERAL (
  SELECT string_agg(DISTINCT cc.target_auth_asym_id, ',') AS chains,
    string_agg(DISTINCT sr.description, '; ') AS proteins,
    string_agg(DISTINCT pc.organisms, '; ') AS organisms,
    string_agg(DISTINCT su.accession, ' ') AS uniprot
  FROM pdb_staging.ligand_chain_contacts cc
  LEFT JOIN pdb_staging.seqres sr
    ON sr.entry_id = cc.entry_id AND sr.auth_asym_id = cc.target_auth_asym_id
  LEFT JOIN pdb_staging.polymer_chains pc
    ON pc.entry_id = cc.entry_id AND pc.asym_id = cc.target_asym_id
  LEFT JOIN pdb_staging.sifts_chain_uniprot su
    ON su.entry_id = cc.entry_id AND su.auth_asym_id = cc.target_auth_asym_id
  WHERE cc.entry_id = i.pdb_id AND cc.ligand_asym_id = ANY(i.asyms)
    AND cc.target_kind = 'polymer') ch ON true
LEFT JOIN LATERAL (
  SELECT count(DISTINCT d.activity_entry_id) AS linked_activities,
    count(*) FILTER (WHERE d.is_best_link) AS best_links,
    string_agg(DISTINCT d.activity_source, ', ') AS sources
  FROM derived.entry_link_details d
  WHERE d.structure_entry_id = e.structure_entry_id) lk ON true
ORDER BY en.initial_release_date DESC NULLS LAST, i.pdb_id
"""
STEREO_SQL = """
SELECT DISTINCT l.structure_molecule_id FROM derived.molecule_links l
JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
WHERE l.activity_molecule_id = ANY(:a) AND lt.name IN ('stereo_subset', 'stereo_different')
LIMIT 200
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

tab_a, tab_s, tab_p, tab_l = st.tabs(
    [
        f"Activity molecules ({len(act)})",
        f"Structure molecules ({len(stru)})",
        "PDB structures",
        "Molecule links",
    ]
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

with tab_p:
    st.caption(
        "PDB entries with a copy of the hit or of a structure molecule that shares a linkable "
        "part with it (Structure molecules tab). Chains are the protein chains the copies touch "
        "(RCSB's neighbours, ≤ ~5 Å), with their UniProt accessions from SIFTS. Linked "
        "activities and best links count the entry links of all link types. Select a row to "
        "open the entry."
    )
    stereo = st.checkbox(
        "Also structures of stereoisomers (structure molecules linked to the activity "
        "molecules as stereo_subset or stereo_different)",
        key="mol_pdb_stereo",
    )
    stereo_ids = (
        [
            i
            for i in ids(query(db, STEREO_SQL, {"a": all_act}), "structure_molecule_id")
            if i not in all_str
        ]
        if stereo and all_act
        else []
    )
    pdb_ids = all_str + stereo_ids
    entries = (
        query(
            db,
            PDB_SQL.format(
                vasttar=public_id_sql(db, "t", "structure_targets", "public_target_id", "vasttar")
            ),
            {"ids": pdb_ids},
        )
        if pdb_ids
        else pd.DataFrame()
    )
    if entries.empty:
        hint = "" if stereo or not all_act else " Tick the box above to include stereoisomers."
        st.info(
            "No PDB entry contains the hit or a structure molecule sharing a part with it." + hint
        )
    else:
        role = {i: "hit" for i in str_ids} | {i: "stereoisomer" for i in stereo_ids}
        entries.insert(
            2,
            "match",
            entries.structure_molecule_id.map(lambda i: role.get(i, "same part")),
        )
        c = st.columns(5)
        metric(c[0], "PDB entries", entries.pdb_id.nunique())
        metric(c[1], "Ligand codes", len(set(", ".join(entries.ligand).split(", "))))
        metric(
            c[2],
            "UniProt accessions",
            len({a for u in entries.uniprot.dropna() for a in u.split()}),
        )
        metric(
            c[3],
            "Entries with linked activities",
            entries.loc[entries.linked_activities > 0, "pdb_id"].nunique(),
            help="Entries whose copies of the molecule are linked to at least one activity.",
        )
        best = entries.resolution.min()
        c[4].metric("Best resolution", f"{best:.2f} Å" if pd.notna(best) else "–")
        pdbbind_hidden_note("Links to PDBbind measurements")

        proteins = (
            entries.assign(uniprot=entries.uniprot.fillna("(no UniProt)"))
            .groupby(["uniprot", "proteins", "organisms"], dropna=False)
            .agg(
                pdb_entries=("pdb_id", "nunique"),
                with_links=("linked_activities", lambda s: int((s > 0).sum())),
                best_resolution=("resolution", "min"),
                latest=("released", "max"),
            )
            .reset_index()
            .sort_values("pdb_entries", ascending=False)
        )
        with st.expander(f"Proteins it is bound to ({len(proteins)})"):
            show_table(proteins, draw=False, key="mol_pdb_proteins")

        event = show_table(
            entries.drop(columns="structure_molecule_id"),
            draw=False,
            key="mol_pdb_table",
            select=True,
            column_config={
                "resolution": st.column_config.NumberColumn("resolution (Å)", format="%.2f")
            },
        )
        row = selected_row(event, entries)
        if row is not None and st.button(
            f"Open {row.pdb_id} on the PDB entry page", icon=":material/view_in_ar:"
        ):
            st.session_state["pdb_code"] = row.pdb_id
            st.switch_page("views/pdb_entry.py")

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
    has_tanimoto = has_column(db, "derived", "molecule_links", "tanimoto")
    c = st.columns([3, 2, 1])
    types = c[0].multiselect(
        "Link types", summary.link_type.tolist(), default=summary.link_type[:4]
    )
    min_tanimoto = tanimoto_slider(c[1], "mol_tanimoto", db)
    limit = c[2].number_input("Rows", 10, 2000, 200, step=50)
    tanimoto_where = "" if min_tanimoto is None else "AND l.tanimoto >= :min_tanimoto"
    links = query(
        db,
        f"""
        SELECT lt.name AS link_type, {"l.tanimoto," if has_tanimoto else ""}
          l.subset_direction, l.same_inchi,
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
        WHERE ({where}) AND lt.name = ANY(:types) {tanimoto_where}
        ORDER BY l.molecule_link_type_id, {"l.tanimoto DESC NULLS LAST," if has_tanimoto else ""}
                 l.structure_molecule_id, l.activity_molecule_id
        LIMIT :limit
        """,
        {**params, "types": types, "limit": int(limit), "min_tanimoto": min_tanimoto},
    )
    show_table(links, key="links_table")
