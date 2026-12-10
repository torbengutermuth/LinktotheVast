"""Compare two molecules: aligned drawings with the differences highlighted, properties, and
what the database says about the pair (molecule links, shared targets, shared PDB entries)."""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, rdDepictor, rdFMCS, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Geometry import Point2D

from common import (
    detect_molecule,
    molecule_index,
    parse_molecule,
    query,
    show_table,
    sidebar,
    svg_uri,
    viridis,
)
from suggest import search_box

db, chembl = sidebar()
st.title("Compare molecules")
st.caption(
    "Each box takes a ChEMBL ID, ChEMBL name, InChIKey, CCD code, BindingDB monomer ID (BDBM…), "
    "SMILES, or a core key as `a:<activity_molecule_id>` / `s:<structure_molecule_id>`."
)

SOURCE_IDS = """(SELECT string_agg(DISTINCT coalesce(s.chembl_id, 'CCD ' || trim(s.comp_id),
                 'BDBM' || s.bindingdb_monomer_id), ', ') FROM core.activity_molecule_sources s
                 WHERE s.activity_molecule_id = m.activity_molecule_id)"""
CCD_IDS = """(SELECT string_agg(trim(s.comp_id), ', ') FROM core.structure_molecule_sources s
              WHERE s.structure_molecule_id = m.structure_molecule_id)"""


def act_rows(where: str, params: dict) -> pd.DataFrame:
    return query(
        db,
        f"""SELECT 'activity' AS side, m.activity_molecule_id AS molecule_id, m.source,
                   {SOURCE_IDS} AS ids, m.smiles, m.inchikey
            FROM core.activity_molecules m WHERE {where} ORDER BY m.activity_molecule_id
            LIMIT 50""",
        params,
    )


def str_rows(where: str, params: dict) -> pd.DataFrame:
    return query(
        db,
        f"""SELECT 'structure' AS side, m.structure_molecule_id AS molecule_id, 'pdb' AS source,
                   {CCD_IDS} AS ids, m.smiles, m.inchikey
            FROM core.structure_molecules m WHERE {where} ORDER BY m.structure_molecule_id
            LIMIT 50""",
        params,
    )


def candidates(term: str) -> pd.DataFrame:
    """Core molecules (or a bare SMILES) an identifier stands for."""
    if m := re.fullmatch(r"(?i)a:(\d+)", term):
        return act_rows("m.activity_molecule_id = :i", {"i": int(m[1])})
    if m := re.fullmatch(r"(?i)s:(\d+)", term):
        return str_rows("m.structure_molecule_id = :i", {"i": int(m[1])})
    mode = detect_molecule(term)
    by_source = """m.activity_molecule_id IN (SELECT activity_molecule_id
                   FROM core.activity_molecule_sources WHERE {})"""
    if mode == "ChEMBL ID":
        df = act_rows(by_source.format("chembl_id = :c"), {"c": term.upper()})
        if df.empty and chembl:  # not in core: show ChEMBL's own structure
            df = query(
                chembl,
                """SELECT 'chembl only' AS side, NULL AS molecule_id, 'chembl' AS source,
                          md.chembl_id AS ids, cs.canonical_smiles AS smiles,
                          cs.standard_inchi_key AS inchikey
                   FROM molecule_dictionary md JOIN compound_structures cs USING (molregno)
                   WHERE md.chembl_id = :c""",
                {"c": term.upper()},
            )
        return df
    if mode == "Name (ChEMBL)" and chembl:
        ids = query(
            chembl,
            """SELECT chembl_id FROM molecule_dictionary WHERE pref_name ILIKE :q
               UNION SELECT md.chembl_id FROM molecule_synonyms s
               JOIN molecule_dictionary md USING (molregno) WHERE s.synonyms ILIKE :q LIMIT 50""",
            {"q": f"%{term}%"},
        ).chembl_id.tolist()
        return act_rows(by_source.format("chembl_id = ANY(:c)"), {"c": ids})
    if mode == "InChIKey":
        return pd.concat(
            [str_rows("m.inchikey = :k", {"k": term}), act_rows("m.inchikey = :k", {"k": term})]
        )
    if mode == "CCD code":
        return pd.concat(
            [
                str_rows(
                    """m.structure_molecule_id IN (SELECT structure_molecule_id
                       FROM core.structure_molecule_sources WHERE comp_id = :c)""",
                    {"c": term.upper()},
                ),
                act_rows(by_source.format("comp_id = :c"), {"c": term.upper()}),
            ]
        )
    if mode == "BindingDB monomer ID":
        return act_rows(
            by_source.format("bindingdb_monomer_id = :b"),
            {"b": int(re.sub(r"(?i)^BDBM", "", term))},
        )
    mol = Chem.MolFromSmiles(term)
    if mol is None:
        return pd.DataFrame()
    return pd.DataFrame(
        [
            dict(
                side="smiles",
                molecule_id=None,
                source="input",
                ids="input SMILES",
                smiles=term,
                inchikey=Chem.MolToInchiKey(mol),
            )
        ]
    )


def pick(col, key: str, default: str) -> pd.Series | None:
    with col:
        term, _ = search_box(
            f"cmpmol_{key}",
            f"Molecule {key}",
            lambda: molecule_index(db, chembl),
            default=default,
            placeholder="a name, ChEMBL ID, CCD code, SMILES …",
        )
    if not term:
        return None
    df = candidates(term).reset_index(drop=True)
    if df.empty:
        col.warning("Nothing found.")
        return None
    labels = [
        f"{r.side} {'' if pd.isna(r.molecule_id) else int(r.molecule_id)} · {r.ids or ''}"
        f" ({r.source})"
        for r in df.itertuples()
    ]
    i = col.selectbox(
        f"{len(df)} match(es)",
        range(len(df)),
        format_func=labels.__getitem__,
        key=f"cmpmol_pick_{key}_{term}",
    )
    return df.iloc[i]


left, right = st.columns(2)
a = pick(left, "A", "CHEMBL941")
b = pick(right, "B", "CHEMBL1642")
if a is None or b is None:
    st.stop()

mol_a, mol_b = parse_molecule(a.smiles), parse_molecule(b.smiles)
if mol_a is None or mol_b is None:
    st.error("RDKit cannot read one of the structures.")
    st.stop()


# --------------------------------------------------------------------------- MCS and drawing
@st.cache_data(show_spinner="Finding the maximum common substructure …")
def mcs(smiles_a: str, smiles_b: str) -> tuple[str, bool]:
    res = rdFMCS.FindMCS(
        [parse_molecule(smiles_a), parse_molecule(smiles_b)],
        timeout=10,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrder,
    )
    return res.smartsString, res.canceled


smarts, canceled = mcs(a.smiles, b.smiles)
core = Chem.MolFromSmarts(smarts) if smarts else None
match_a = mol_a.GetSubstructMatch(core) if core is not None else ()
match_b = mol_b.GetSubstructMatch(core) if core is not None else ()


def stereo_labels(mol) -> dict[int, str]:
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    return dict(centres)


st_a, st_b = stereo_labels(mol_a), stereo_labels(mol_b)
stereo_diff = [
    (ia, ib, st_a.get(ia, "–"), st_b.get(ib, "–"))
    for ia, ib in zip(match_a, match_b)
    if (ia in st_a or ib in st_b) and st_a.get(ia) != st_b.get(ib)
]


def mapped_bonds(mol, match) -> set[int]:
    bonds = set()
    for bond in core.GetBonds() if core is not None else []:
        b_ = mol.GetBondBetweenAtoms(match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()])
        if b_ is not None:
            bonds.add(b_.GetIdx())
    return bonds


def rgb(hex_: str) -> tuple[float, float, float]:
    return tuple(int(hex_[k : k + 2], 16) / 255 for k in (1, 3, 5))


# Light viridis steps, so the drawing stays readable on the white molecule background.
DIFF = rgb(viridis(1.0))  # atoms outside the common substructure (yellow)
STEREO = rgb(viridis(0.7))  # common atoms whose stereo label differs (green)


def draw(mol, match, stereo_atoms) -> str:
    mol = Chem.Mol(mol)
    atoms = [i for i in range(mol.GetNumAtoms()) if i not in set(match)]
    common = mapped_bonds(mol, match) if match else set()
    bonds = [bd.GetIdx() for bd in mol.GetBonds() if bd.GetIdx() not in common]
    colors = {i: DIFF for i in atoms} | {i: STEREO for i in stereo_atoms}
    drawer = rdMolDraw2D.MolDraw2DSVG(520, 380)
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = True
    opts.padding = 0.08
    rdMolDraw2D.PrepareAndDrawMolecule(
        drawer,
        mol,
        highlightAtoms=list(colors),
        highlightAtomColors=colors,
        highlightBonds=bonds,
        highlightBondColors={i: DIFF for i in bonds},
        kekulize=False,
    )
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


# Same orientation: lay A out, then place B's common atoms on A's coordinates.
rdDepictor.Compute2DCoords(mol_a)
if match_a:
    conf = mol_a.GetConformer()
    coord_map = {
        ib: Point2D(conf.GetAtomPosition(ia).x, conf.GetAtomPosition(ia).y)
        for ia, ib in zip(match_a, match_b)
    }
    rdDepictor.Compute2DCoords(mol_b, coordMap=coord_map)
else:
    rdDepictor.Compute2DCoords(mol_b)

left, right = st.columns(2)
for col, row, mol, match, stereo in (
    (left, a, mol_a, match_a, [d[0] for d in stereo_diff]),
    (right, b, mol_b, match_b, [d[1] for d in stereo_diff]),
):
    with col:
        key = "" if pd.isna(row.molecule_id) else int(row.molecule_id)
        st.markdown(f"**{row.ids or ''}** · {row.side} {key}")
        st.image(svg_uri(draw(mol, match, stereo)), width=520)
        st.code(row.smiles, language=None, wrap_lines=True)

n_core = core.GetNumAtoms() if core is not None else 0
fp = lambda m: rdMolDescriptors.GetMorganFingerprintAsBitVect(m, 2, 2048)  # noqa: E731
tanimoto = DataStructs.TanimotoSimilarity(fp(mol_a), fp(mol_b))
c = st.columns(4)
c[0].metric("Tanimoto (Morgan r=2)", f"{tanimoto:.2f}", border=True)
c[1].metric("Common substructure", f"{n_core} atoms", border=True)
c[2].metric(
    "Outside it (A / B)",
    f"{mol_a.GetNumHeavyAtoms() - len(match_a)} / {mol_b.GetNumHeavyAtoms() - len(match_b)}",
    border=True,
)
c[3].metric("Stereo differences", len(stereo_diff), border=True)
st.caption(
    "Yellow: atoms and bonds outside the maximum common substructure (elements and bond orders, "
    "complete rings). Green: common atoms whose CIP label differs."
    + (" The MCS search timed out; the common part may be larger." if canceled else "")
)
if stereo_diff:
    st.dataframe(
        pd.DataFrame(stereo_diff, columns=["atom in A", "atom in B", "CIP in A", "CIP in B"]),
        hide_index=True,
    )


# --------------------------------------------------------------------------- properties
def props(mol, row) -> dict:
    key = row.inchikey if isinstance(row.inchikey, str) else Chem.MolToInchiKey(mol)
    groups = [g.GetGroupType().name.replace("STEREO_", "") for g in mol.GetStereoGroups()]
    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:  # noqa: BLE001
        scaffold = None
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular weight": round(Descriptors.MolWt(mol), 2),
        "heavy atoms": mol.GetNumHeavyAtoms(),
        "fragments": len(Chem.GetMolFrags(mol)),
        "formal charge": Chem.GetFormalCharge(mol),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "H-bond donors": rdMolDescriptors.CalcNumHBD(mol),
        "H-bond acceptors": rdMolDescriptors.CalcNumHBA(mol),
        "rotatable bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 1),
        "cLogP": round(Crippen.MolLogP(mol), 2),
        "stereocentres": ", ".join(f"{i}:{lab}" for i, lab in stereo_labels(mol).items()) or "–",
        "enhanced stereo groups": ", ".join(groups) or "–",
        "InChIKey": key,
        "InChIKey connectivity": key.split("-")[0] if key else None,
        "InChIKey stereo/isotopes": key.split("-")[1] if key and "-" in key else None,
        "Murcko scaffold": scaffold,
    }


pa, pb = props(mol_a, a), props(mol_b, b)
table = pd.DataFrame({"A": pa, "B": pb}).astype(str)
table.insert(0, "same", ["✓" if x == y else "✗" for x, y in zip(table.A, table.B)])
st.subheader("Properties")
st.caption("Computed with RDKit from the stored CXSMILES (whole molecule, salts included).")
st.dataframe(table, width="stretch", height=670)

# --------------------------------------------------------------------------- database relations
st.subheader("In the database")
sides = {a.side, b.side}
ida = None if pd.isna(a.molecule_id) else int(a.molecule_id)
idb = None if pd.isna(b.molecule_id) else int(b.molecule_id)

if ida is not None and idb is not None and ida == idb and a.side == b.side:
    st.info("A and B are the same core molecule.")
elif sides == {"structure", "activity"}:
    s_id, a_id = (ida, idb) if a.side == "structure" else (idb, ida)
    links = query(
        db,
        """
        SELECT lt.name AS link_type, l.subset_direction, l.same_inchi,
               coalesce(sp.smiles, sm.smiles) AS structure_smiles,
               coalesce(ap.smiles, am.smiles) AS activity_smiles,
               CASE WHEN lt.name = 'scaffold' THEN ap.scaffold_smiles END AS scaffold_smiles
        FROM derived.molecule_links l
        JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
        JOIN core.structure_molecules sm USING (structure_molecule_id)
        JOIN core.activity_molecules am USING (activity_molecule_id)
        LEFT JOIN core.structure_molecule_parts sp USING (structure_molecule_part_id)
        LEFT JOIN core.activity_molecule_parts ap USING (activity_molecule_part_id)
        WHERE l.structure_molecule_id = :s AND l.activity_molecule_id = :a
        ORDER BY l.molecule_link_type_id
        """,
        {"s": s_id, "a": a_id},
    )
    if links.empty:
        st.info("No molecule link between the two (D2): they would never give an entry link.")
    else:
        st.markdown(f"**Molecule links** (D2): {', '.join(links.link_type.unique())}")
        show_table(links, key="cmp_links")
    n = query(
        db,
        """SELECT count(*) AS n, count(*) FILTER (WHERE is_best_link) AS best
           FROM derived.entry_link_details
           WHERE structure_molecule_id = :s AND activity_molecule_id = :a""",
        {"s": s_id, "a": a_id},
    ).iloc[0]
    st.markdown(f"**Entry links** between the two: {n.n:,} ({n.best:,} best links)")
elif sides == {"activity"}:
    t = query(
        db,
        """
        SELECT t.activity_target_id, t.source, t.chembl_id, t.name, t.target_type,
          count(*) FILTER (WHERE e.activity_molecule_id = :a) AS n_a,
          count(*) FILTER (WHERE e.activity_molecule_id = :b) AS n_b,
          percentile_cont(0.5) WITHIN GROUP (ORDER BY d.pchembl_value)
            FILTER (WHERE e.activity_molecule_id = :a) AS pchembl_a,
          percentile_cont(0.5) WITHIN GROUP (ORDER BY d.pchembl_value)
            FILTER (WHERE e.activity_molecule_id = :b) AS pchembl_b
        FROM core.activity_entries e
        JOIN core.activity_entry_details d USING (activity_entry_id)
        JOIN core.activity_targets t USING (activity_target_id)
        WHERE e.activity_molecule_id IN (:a, :b)
        GROUP BY 1, 2, 3, 4, 5
        """,
        {"a": ida, "b": idb},
    )
    t["delta (B − A)"] = (t.pchembl_b - t.pchembl_a).round(2)
    both = t[(t.n_a > 0) & (t.n_b > 0)].sort_values("delta (B − A)", key=abs, ascending=False)
    only_a, only_b = t[t.n_b == 0], t[t.n_a == 0]
    c = st.columns(3)
    c[0].metric("Targets of both", len(both), border=True)
    c[1].metric("Only A", len(only_a), border=True)
    c[2].metric("Only B", len(only_b), border=True)
    st.markdown("**Targets measured for both** (median pChEMBL per molecule)")
    st.dataframe(both, hide_index=True)
    with st.expander(f"Targets only of A ({len(only_a)})"):
        st.dataframe(only_a.drop(columns=["n_b", "pchembl_b", "delta (B − A)"]), hide_index=True)
    with st.expander(f"Targets only of B ({len(only_b)})"):
        st.dataframe(only_b.drop(columns=["n_a", "pchembl_a", "delta (B − A)"]), hide_index=True)
elif sides == {"structure"}:
    p = query(
        db,
        """SELECT pdb_id, bool_or(structure_molecule_id = :a) AS has_a,
                  bool_or(structure_molecule_id = :b) AS has_b
           FROM core.structure_entries WHERE structure_molecule_id IN (:a, :b)
           GROUP BY pdb_id""",
        {"a": ida, "b": idb},
    )
    both = p[p.has_a & p.has_b].pdb_id.tolist()
    c = st.columns(3)
    c[0].metric("PDB entries with both", len(both), border=True)
    c[1].metric("Only A", int((p.has_a & ~p.has_b).sum()), border=True)
    c[2].metric("Only B", int((~p.has_a & p.has_b).sum()), border=True)
    if both:
        st.write(" ".join(both[:200]))
else:
    st.info("One of the two is not a core molecule, so there is nothing stored about the pair.")
