"""Molecule links: structure × activity molecule pairs by link type, both molecules drawn.

``derived.molecule_links`` keeps one row per (structure molecule, activity molecule) with
its most specific link type (D2) and the parts that matched (NULL for ``identical``,
which compares whole molecules). ``tanimoto`` (migration 0023) is the compared parts'
coefficient: 1 at levels 1-4, any value for ``scaffold``, at least the stored floor for
``similar``. For ``stereo_subset`` (``set_subset`` before migration
0016) ``subset_direction`` says whose stereoisomers are contained in the other's; for
``stereo_different`` ``tautomeric_stereo_only`` says whether the stereo differs only at
tautomeric atoms (migration 0016; absent in older databases, then not offered).
"""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st

from common import (
    fmt,
    has_column,
    licensed,
    link_types,
    link_types_key,
    molecule_index,
    parse_molecule,
    pdbbind_hidden_note,
    query,
    run,
    selected_row,
    show_molecule,
    show_table,
    sidebar,
    tanimoto_slider,
)
from differences import Differences, differences
from suggest import search_box

#: subset_direction -> how it reads.
DIRECTIONS = {
    "structure_in_activity": "structure ⊂ activity",
    "activity_in_structure": "activity ⊂ structure",
    "equal": "equal sets",
}
MAX_ISOMERS_SHOWN = 64

db = sidebar()
st.title("Molecule links")
pdbbind_hidden_note("Links to PDBbind molecules")

type_names = link_types(db)
has_flag = has_column(db, "derived", "molecule_links", "tautomeric_stereo_only")
#: Registered builds (D19, migration 0017) identify molecules and parts by hash.
has_hash = has_column(db, "core", "structure_molecules", "registration_hash")
has_drawn = has_column(db, "core", "structure_molecules", "registered_drawn_form")

c = st.columns([3, 2, 2, 2])
types = c[0].multiselect(
    "Molecule link types",
    type_names,
    default=type_names,
    key=link_types_key("ml_types", db, type_names),
)
source_options = ["chembl", "bindingdb"] + (["pdbbind"] if licensed() else [])
sources = c[1].multiselect(
    "Activity sources", source_options, default=source_options, key=f"ml_src_{len(source_options)}"
)
direction = c[2].selectbox(
    "Subset direction",
    ["any", *DIRECTIONS],
    format_func=lambda d: DIRECTIONS.get(d, d),
    key="ml_direction",
    help="Only stereo subset links have one: whose enumerated stereoisomers are contained "
    "in the other's.",
)
min_tanimoto = tanimoto_slider(c[3], "ml_tanimoto", db)
has_tanimoto = has_column(db, "derived", "molecule_links", "tanimoto")
c = st.columns([2, 2, 1, 1, 1, 1])
with c[0]:
    ligand, _ = search_box(
        "ml_ligand",
        "Ligand (CCD code)",
        lambda: molecule_index(db, chembl_names=False),
        modes={"CCD code"},
        help="A CCD code; type a code or ligand name for suggestions",
    )
    ligand = ligand.upper()
with c[1]:
    molecule, _ = search_box(
        "ml_molecule",
        "Activity molecule",
        lambda: molecule_index(db),
        modes={"ChEMBL ID"},
        help="ChEMBL ID or BindingDB ID (BDBM…); type a name for suggestions",
    )
same_inchi = c[2].selectbox("Same InChI", ["any", "yes", "no"], key="ml_inchi")
tautomeric = (
    c[3].selectbox(
        "Tautomeric stereo only",
        ["any", "yes", "no"],
        key="ml_tauto",
        help="Stereo-different links whose stereo differs only at atoms or bonds a tautomer "
        "shift could invert (same RDKit tautomer hash), e.g. (R)/(S)-bupropion.",
    )
    if has_flag
    else "any"
)
order = c[4].selectbox("Order", ["key", "random"], key="ml_order")
limit = c[5].number_input("Rows", 10, 2000, 100, step=50, key="ml_limit")

where = ["lt.name = ANY(:types)", "am.source = ANY(:sources)"]
params: dict = {"types": types, "sources": sources}
if min_tanimoto is not None:
    where.append("l.tanimoto >= :min_tanimoto")
    params["min_tanimoto"] = min_tanimoto
if direction != "any":
    where.append("l.subset_direction = :direction")
    params["direction"] = direction
if same_inchi != "any":
    where.append("l.same_inchi" if same_inchi == "yes" else "NOT l.same_inchi")
if tautomeric != "any":
    where.append(
        "l.tautomeric_stereo_only" if tautomeric == "yes" else "NOT l.tautomeric_stereo_only"
    )
if ligand:
    where.append(
        """l.structure_molecule_id IN (SELECT structure_molecule_id
           FROM core.structure_molecule_sources WHERE trim(comp_id) = :ligand)"""
    )
    params["ligand"] = ligand
if molecule:
    if re.fullmatch(r"(?i)(BDBM)?\d+", molecule):
        msql, mparam = "bindingdb_monomer_id = :m", int(re.sub(r"(?i)^BDBM", "", molecule))
    else:
        msql, mparam = "chembl_id = :m", molecule.upper()
    where.append(
        f"""l.activity_molecule_id IN (SELECT activity_molecule_id
            FROM core.activity_molecule_sources WHERE {msql})"""
    )
    params["m"] = mparam

where_sql = " AND ".join(where)
FROM = """
FROM derived.molecule_links l
JOIN derived.molecule_link_types lt ON lt.molecule_link_type_id = l.molecule_link_type_id
JOIN core.activity_molecules am ON am.activity_molecule_id = l.activity_molecule_id
"""
total = query(db, f"SELECT count(*) AS n {FROM} WHERE {where_sql}", params).n.iat[0]
flag_col = "l.tautomeric_stereo_only AS tautomeric_only," if has_flag else ""
tanimoto_col = "l.tanimoto," if has_tanimoto else ""
order_sql = (
    "random()"
    if order == "random"
    else "l.molecule_link_type_id, "
    + ("l.tanimoto DESC NULLS LAST, " if has_tanimoto else "")
    + "l.structure_molecule_id, 2"
)
# A random order is a fresh sample each time, so it bypasses the cache.
rows = (run if order == "random" else query)(
    db,
    f"""
    SELECT (SELECT string_agg(DISTINCT trim(s.comp_id), ', ')
              FROM core.structure_molecule_sources s
             WHERE s.structure_molecule_id = l.structure_molecule_id) AS ligand,
           (SELECT string_agg(DISTINCT coalesce(a.chembl_id, 'BDBM' || a.bindingdb_monomer_id,
                                                'PDBbind ' || trim(a.comp_id)), ', ')
              FROM core.activity_molecule_sources a
             WHERE a.activity_molecule_id = l.activity_molecule_id) AS activity_molecule,
           am.source, lt.name AS link_type, {tanimoto_col} l.subset_direction, l.same_inchi,
           {flag_col}
           sm.smiles AS structure_molecule_smiles,
           am.smiles AS activity_molecule_smiles,
           -- the compared parts, empty where a part is the whole molecule as registered
           NULLIF(ps.smiles, sm.smiles) AS structure_part_smiles,
           NULLIF(pa.smiles, am.smiles) AS activity_part_smiles,
           ps.n_stereoisomers AS structure_isomers, pa.n_stereoisomers AS activity_isomers,
           l.structure_molecule_id, l.activity_molecule_id,
           l.structure_molecule_part_id, l.activity_molecule_part_id
    {FROM}
    JOIN core.structure_molecules sm ON sm.structure_molecule_id = l.structure_molecule_id
    LEFT JOIN core.structure_molecule_parts ps
      ON ps.structure_molecule_part_id = l.structure_molecule_part_id
    LEFT JOIN core.activity_molecule_parts pa
      ON pa.activity_molecule_part_id = l.activity_molecule_part_id
    WHERE {where_sql}
    ORDER BY {order_sql}
    LIMIT :limit
    """,
    {**params, "limit": int(limit)},
)
rows["subset_direction"] = rows["subset_direction"].map(lambda d: DIRECTIONS.get(d, d))
shown = f"showing {fmt(len(rows))}" if total > len(rows) else "all shown"
st.caption(
    f"**{fmt(total)}** molecule links match ({shown}). Drawn are the whole molecules as "
    "registered (mixtures, salts and isotopes as recorded) and, where they differ from "
    "them, the compared parts (split, isotopes removed, neutralized; none for identical "
    "links, which compare whole molecules). Select a row for details."
)

with st.expander("Summary of the matching links"):
    flag_sum = (
        "count(*) FILTER (WHERE l.tautomeric_stereo_only) AS tautomeric_only," if has_flag else ""
    ) + (
        "min(l.tanimoto) AS min_tanimoto, round(avg(l.tanimoto), 3) AS mean_tanimoto,"
        if has_tanimoto
        else ""
    )
    summary = query(
        db,
        f"""SELECT lt.name AS link_type, am.source, count(*) AS n,
                   count(*) FILTER (WHERE l.same_inchi) AS same_inchi, {flag_sum}
                   count(*) FILTER (WHERE l.subset_direction = 'structure_in_activity')
                       AS "structure ⊂ activity",
                   count(*) FILTER (WHERE l.subset_direction = 'activity_in_structure')
                       AS "activity ⊂ structure",
                   count(*) FILTER (WHERE l.subset_direction = 'equal') AS "equal sets",
                   count(DISTINCT l.structure_molecule_id) AS structure_molecules,
                   count(DISTINCT l.activity_molecule_id) AS activity_molecules
            {FROM} WHERE {where_sql}
            GROUP BY lt.molecule_link_type_id, lt.name, am.source
            ORDER BY lt.molecule_link_type_id, am.source""",
        params,
    )
    st.dataframe(summary, hide_index=True)

if rows.empty:
    st.stop()

hidden = {
    c: None
    for c in (
        "structure_molecule_id",
        "activity_molecule_id",
        "structure_molecule_part_id",
        "activity_molecule_part_id",
    )
}
event = show_table(rows, key="ml_rows", select=True, height=600, column_config=hidden)
row = selected_row(event, rows)
if row is None:
    st.stop()

# --------------------------------------------------------------------------- one link
s_id, a_id = int(row.structure_molecule_id), int(row.activity_molecule_id)
s_part = None if pd.isna(row.structure_molecule_part_id) else int(row.structure_molecule_part_id)
a_part = None if pd.isna(row.activity_molecule_part_id) else int(row.activity_molecule_part_id)

MOLECULE_COLUMNS = (
    "smiles, inchi, inchikey, is_mixture, n_fragments, n_parts, n_linkable_parts"
    + (", registration_hash" if has_hash else "")
    + (", registered_drawn_form" if has_drawn else "")
)
s_mol = query(
    db,
    f"SELECT {MOLECULE_COLUMNS} FROM core.structure_molecules WHERE structure_molecule_id = :i",
    {"i": s_id},
).iloc[0]
a_mol = query(
    db,
    f"SELECT {MOLECULE_COLUMNS} FROM core.activity_molecules WHERE activity_molecule_id = :i",
    {"i": a_id},
).iloc[0]
PART_COLUMNS = (
    """{side}_molecule_part_id AS part_id, part_index, smiles, smiles_without_stereo,
    inchi, inchikey, scaffold_smiles, n_stereoisomers, stereo_capped, n_copies, n_heavy_atoms,
    is_organic, is_linkable, is_counterion, is_unwanted, excluded_as"""
    + (", registration_hash, tautomer_hash" if has_hash else "")
    + (", registered_drawn_form" if has_drawn else "")
)
s_parts = query(
    db,
    f"""SELECT {PART_COLUMNS.format(side="structure")} FROM core.structure_molecule_parts
        WHERE structure_molecule_id = :i ORDER BY part_index""",
    {"i": s_id},
)
a_parts = query(
    db,
    f"""SELECT {PART_COLUMNS.format(side="activity")} FROM core.activity_molecule_parts
        WHERE activity_molecule_id = :i ORDER BY part_index""",
    {"i": a_id},
)
pdb_ids = query(
    db,
    """SELECT string_agg(DISTINCT pdb_id, ' ' ORDER BY pdb_id) AS ids, count(DISTINCT pdb_id) AS n
       FROM core.structure_entries WHERE structure_molecule_id = :i""",
    {"i": s_id},
).iloc[0]

direction_raw = next((k for k, v in DIRECTIONS.items() if v == row.subset_direction), None)
similarity = (
    f", Tanimoto {row.tanimoto:.3f}"
    if has_tanimoto and not pd.isna(row.tanimoto) and row.tanimoto < 1
    else ""
)
st.subheader(f"{row.ligand}  ⟷  {row.activity_molecule}  ({row.link_type}{similarity})")
facts = [f"**Source:** {row.source}", f"**same InChI:** {'yes' if row.same_inchi else 'no'}"]
if direction_raw:
    facts.append(f"**subset direction:** {row.subset_direction}")
if has_flag and row.link_type == "stereo_different" and not pd.isna(row.tautomeric_only):
    facts.append(
        f"**stereo differs only at tautomeric atoms:** {'yes' if row.tautomeric_only else 'no'}"
    )
st.markdown(" · ".join(facts))
if direction_raw:
    n_s, n_a = row.structure_isomers, row.activity_isomers
    st.info(
        {
            "structure_in_activity": f"Every stereoisomer the structure's part allows ({n_s}) "
            f"is among the activity part's ({n_a}): the PDB ligand is the more specific "
            "description, e.g. one enantiomer against a racemate or an undefined centre.",
            "activity_in_structure": f"Every stereoisomer the activity part allows ({n_a}) is "
            f"among the structure part's ({n_s}): the measured compound is the more specific "
            "description, e.g. the CCD leaves a centre undefined that the activity defines.",
            "equal": f"Both parts enumerate the same {n_s} stereoisomer(s), but their "
            "registration hashes differ: stereo that only the drawn tautomer has (hashed as "
            "drawn; the canonical tautomer the isomers come from lacks it, so a real "
            "difference can hide here), or undefined against racemic or OR stereo "
            "(docs/cases.md case 18).",
        }[direction_raw]
    )


@st.cache_data(max_entries=5000, show_spinner=False)
def _differences(first: str, second: str) -> Differences | None:
    """Atoms and bonds to highlight in two drawn molecules; None if one can't be compared."""
    a, b = parse_molecule(first), parse_molecule(second)
    if a is None or b is None:
        return None
    try:
        return differences(a, b)
    except Exception:  # noqa: BLE001 - an odd structure should not break the page
        return None


highlight = st.toggle(
    "Highlight differences",
    value=True,
    key="ml_highlight",
    help="Atoms and bonds outside the largest common substructure of the two drawings "
    "(same elements and bond orders, whole rings only), and common atoms or bonds whose "
    "isotope, charge, hydrogen count, R/S or E/Z label, or stereo group (abs, and, or) "
    "differs. Whole molecule against whole molecule, compared part against compared part.",
)
parts_shown = {
    side: parts[parts.part_id == part_id].iloc[0]
    for side, part_id, parts in (("s", s_part, s_parts), ("a", a_part, a_parts))
    if part_id is not None
}
whole_diff = _differences(s_mol.smiles, a_mol.smiles) if highlight else None
part_diff = (
    _differences(parts_shown["s"].smiles, parts_shown["a"].smiles)
    if highlight and len(parts_shown) == 2
    else None
)


def _marks(diff: Differences | None, side: str) -> dict:
    if diff is None:
        return {}
    marked = diff.first if side == "s" else diff.second
    return {"atoms": marked.atoms, "bonds": marked.bonds}


left, right = st.columns(2)
for col, side, label, mol, extra in (
    (left, "s", "Structure molecule", s_mol, f"s:{s_id} · {row.ligand} · "
     f"{fmt(pdb_ids.n)} PDB entries"),
    (right, "a", "Activity molecule", a_mol, f"a:{a_id} · {row.activity_molecule}"),
):  # fmt: skip
    with col:
        st.markdown(f"**{label}** · {extra}")
        show_molecule(
            mol.smiles, 460, 320, caption="whole molecule (as registered)",
            **_marks(whole_diff, side),
        )  # fmt: skip
        part = parts_shown.get(side)
        if part is not None:
            # Also for a single part: it can differ by isotopes or charges.
            if part.smiles != mol.smiles:
                show_molecule(
                    part.smiles, 460, 320, caption=f"compared part {part.part_index}",
                    **_marks(part_diff, side),
                )  # fmt: skip
            else:
                st.caption(f"compared part {part.part_index}: the whole molecule")
if highlight:
    incomplete = [d for d in (whole_diff, part_diff) if d is not None and not d.complete]
    st.caption(
        "Highlighted: what has no identical counterpart in the other drawing."
        + (
            " The common-substructure search timed out, so more may be highlighted than differs."
            if incomplete
            else ""
        )
    )
if pdb_ids.ids:
    st.caption(f"PDB entries with the structure molecule: {pdb_ids.ids[:600]}")


def _compared(parts: pd.DataFrame, part_id: int | None) -> pd.Series | None:
    """The compared part; for identical links the first linkable part."""
    if part_id is not None:
        return parts[parts.part_id == part_id].iloc[0]
    linkable = parts[parts.is_linkable]
    return linkable.iloc[0] if len(linkable) else None


sp, ap = _compared(s_parts, s_part), _compared(a_parts, a_part)
strings = [
    ("molecule CXSMILES", s_mol.smiles, a_mol.smiles),
    ("molecule InChI", s_mol.inchi, a_mol.inchi),
    ("molecule InChIKey", s_mol.inchikey, a_mol.inchikey),
]
if has_hash:
    strings.insert(
        0, ("molecule registration hash", s_mol.registration_hash, a_mol.registration_hash)
    )
if has_drawn:
    # D19: the canonical tautomer would lose defined stereo, so the drawn form is hashed.
    strings.insert(
        1,
        ("molecule hashed as drawn", s_mol.registered_drawn_form, a_mol.registered_drawn_form),
    )
if sp is not None and ap is not None:
    if has_hash:
        strings += [
            ("part registration hash", sp.registration_hash, ap.registration_hash),
            ("part tautomer hash (v2)", sp.tautomer_hash, ap.tautomer_hash),
        ]
    if has_drawn:
        strings += [("part hashed as drawn", sp.registered_drawn_form, ap.registered_drawn_form)]
    strings += [
        ("part CXSMILES (canonical tautomer)", sp.smiles, ap.smiles),
        ("part SMILES without stereo", sp.smiles_without_stereo, ap.smiles_without_stereo),
        ("part InChI", sp.inchi, ap.inchi),
        ("part InChIKey", sp.inchikey, ap.inchikey),
        ("part scaffold SMILES", sp.scaffold_smiles, ap.scaffold_smiles),
        ("part stereoisomers", sp.n_stereoisomers, ap.n_stereoisomers),
    ]
table = pd.DataFrame(strings, columns=["representation", "structure", "activity"])
table["equal"] = [s == a for _, s, a in strings]
table[["structure", "activity"]] = table[["structure", "activity"]].astype(str)
st.markdown("**String representations**" + ("" if s_part else " (parts: first linkable part)"))
st.dataframe(
    table,
    hide_index=True,
    width="stretch",
    column_config={
        "structure": st.column_config.TextColumn(width="large"),
        "activity": st.column_config.TextColumn(width="large"),
    },
)
with st.expander("Copy the strings"):
    for name, s, a in strings:
        st.markdown(f"*{name}*")
        st.code(f"structure: {s}\nactivity:  {a}", language=None, wrap_lines=True)

# Stereoisomer sets: which ones each side allows, and which they share.
if sp is not None and ap is not None and row.link_type not in ("scaffold", "similar"):
    isomers = query(
        db,
        """
        WITH s AS (SELECT stereo_smiles FROM core.structure_molecule_part_stereoisomers
                   WHERE structure_molecule_part_id = :sp),
             a AS (SELECT stereo_smiles FROM core.activity_molecule_part_stereoisomers
                   WHERE activity_molecule_part_id = :ap)
        SELECT coalesce(s.stereo_smiles, a.stereo_smiles) AS stereo_smiles,
               s.stereo_smiles IS NOT NULL AS in_structure,
               a.stereo_smiles IS NOT NULL AS in_activity
        FROM s FULL JOIN a ON a.stereo_smiles = s.stereo_smiles
        ORDER BY 2 DESC, 3 DESC, 1
        """,
        {"sp": int(sp.part_id), "ap": int(ap.part_id)},
    )
    if not isomers.empty:
        shared = int((isomers.in_structure & isomers.in_activity).sum())
        st.markdown(
            f"**Stereoisomers** · structure {fmt(isomers.in_structure.sum())}, activity "
            f"{fmt(isomers.in_activity.sum())}, shared {fmt(shared)}"
        )
        if len(isomers) > MAX_ISOMERS_SHOWN:
            st.caption(f"Showing the first {MAX_ISOMERS_SHOWN} of {fmt(len(isomers))}.")
        show_table(isomers.head(MAX_ISOMERS_SHOWN), key="ml_isomers")
    elif sp.stereo_capped or ap.stereo_capped:
        st.caption("Too many stereoisomers to enumerate (stereo_capped).")

a, b = st.columns(2)
with a:
    st.markdown("**Parts of the structure molecule**")
    show_table(s_parts, key="ml_sparts", draw=False)
with b:
    st.markdown("**Parts of the activity molecule**")
    show_table(a_parts, key="ml_aparts", draw=False)
