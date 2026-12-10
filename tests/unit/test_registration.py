"""The registration chain of molecules/registration.py (offline, RDKit only)."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

from linktothevast.molecules import registration as reg

MORPHINE = "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5"


def registered(kind: str, smiles: str, chirality: int | None = None) -> reg.Registration:
    return reg.register_molecule(reg.read_input(kind, smiles, chirality=chirality))


def test_salt_stays_whole_and_parts_are_neutralized():
    result = registered(reg.SMILES, "CC(=O)[O-].[Na+].OC(=O)c1ccccc1")
    assert result.n_fragments == 3
    assert result.molecule.canonical_smiles == "CC(=O)[O-].O=C(O)c1ccccc1.[Na+]"
    assert [p.structure.canonical_smiles for p in result.parts] == [
        "O=C(O)c1ccccc1",
        "CC(=O)O",
        "[Na+]",
    ]
    # The acetic acid part is the same registered structure as acetic acid itself.
    acid = registered(reg.SMILES, "CC(=O)O")
    assert result.parts[1].structure.fullhash == acid.molecule.fullhash


def test_identical_fragments_are_one_part_with_copies():
    result = registered(reg.SMILES, "Cl.Cl.CN1CCN(C)CC1")
    assert result.n_fragments == 3
    assert [(p.structure.canonical_smiles, p.n_copies) for p in result.parts] == [
        ("CN1CCN(C)CC1", 1),
        ("Cl", 2),
    ]


def test_isotopes_stay_in_the_molecule_but_not_in_its_part():
    result = registered(reg.SMILES, "[2H]C([2H])([2H])Oc1ccccc1")
    plain = registered(reg.SMILES, "COc1ccccc1")
    assert result.molecule.fullhash != plain.molecule.fullhash
    assert result.parts[0].structure.fullhash == plain.molecule.fullhash


@pytest.mark.parametrize("chirality", [-1, 1, 2, None])
def test_chembl_stereo_is_absolute_unless_curated_racemic(chirality):
    chembl = registered(reg.CHEMBL_SMILES, MORPHINE, chirality)
    ccd = registered(reg.SMILES, MORPHINE)
    assert chembl.molecule.fullhash == ccd.molecule.fullhash
    assert "|a:" in chembl.molecule.canonical_smiles
    assert len(chembl.parts[0].stereoisomers) == 1


def test_chembl_curated_racemate_gets_an_and_group():
    racemate = registered(reg.CHEMBL_SMILES, MORPHINE, reg.CHEMBL_RACEMIC)
    assert "&1:" in racemate.molecule.canonical_smiles
    assert len(racemate.parts[0].stereoisomers) == 2
    assert racemate.molecule.fullhash != registered(reg.SMILES, MORPHINE).molecule.fullhash


def test_explicit_cxsmiles_groups_are_kept():
    result = registered(reg.CXSMILES, "C[C@H](N)C(=O)O |&1:1|")
    assert "&1:" in result.molecule.canonical_smiles


def test_undefined_centres_enumerate_both_configurations():
    result = registered(reg.SMILES, "CC(N)C(=O)O")
    assert len(result.parts[0].stereoisomers) == 2


# Case 16 (docs/cases.md): CCD and ChEMBL draw other tautomers; standard InChI differs.
CASE_16 = [
    ("040", "Cc1ccccc1C(=O)CC(=O)C(=O)O", "Cc1ccccc1C(=O)/C=C(\\O)C(=O)O"),
    ("55E", "Cc1cc(ccc1O)C2=NC(=O)N=C(C2)c3ccccc3", "Cc1cc(-c2cc(-c3ccccc3)[nH]c(=O)n2)ccc1O"),
    (
        "22E",
        "CC1=C2c3cc(ccc3N=C2C(=C4C1C(=O)NC=C4)C)OC(=O)c5ccccc5",
        "Cc1c2cc[nH]c(=O)c2c(C)c2c1[nH]c1ccc(OC(=O)c3ccccc3)cc12",
    ),
    ("A1ADG", "Cc1ccccc1N2C(=Nc3ccccc3C2=O)C", "C=C1Nc2ccccc2C(=O)N1c1ccccc1C"),
]


@pytest.mark.parametrize(("code", "ccd", "chembl"), CASE_16, ids=[c[0] for c in CASE_16])
def test_case_16_tautomers_register_as_one_molecule(code, ccd, chembl):
    a = registered(reg.SMILES, ccd)
    b = registered(reg.CHEMBL_SMILES, chembl, -1)
    assert a.inchikey != b.inchikey  # why they were only set_subset before
    assert a.parts[0].skeleton.no_stereo_smiles == b.parts[0].skeleton.no_stereo_smiles
    if code == "040":
        # ChEMBL draws the enol with E/Z, which the keto tautomer cannot keep: the drawn
        # form is registered, so the pair meets in stereo_subset, not identical.
        assert b.drawn_form and not a.drawn_form
        assert a.molecule.fullhash != b.molecule.fullhash
        assert a.parts[0].stereoisomers == b.parts[0].stereoisomers
    else:
        assert a.molecule.fullhash == b.molecule.fullhash


THIOHYDANTOINS = (  # CHEMBL1866884 (undefined), CHEMBL1956800 (Z), CHEMBL3623270 (E)
    "COc1ccc(C=C2NC(=S)NC2=O)cc1",
    "COc1ccc(/C=C2\\NC(=S)NC2=O)cc1",
    "COc1ccc(/C=C2/NC(=S)NC2=O)cc1",
)


def test_drawn_form_is_registered_when_the_tautomer_loses_stereo():
    undefined, z, e = (registered(reg.CHEMBL_SMILES, s, -1) for s in THIOHYDANTOINS)
    # The canonical tautomer moves the exocyclic C=C into the ring (C=N): Z and E would
    # share its hash. Registered as drawn, the three stay apart.
    assert len({undefined.molecule.fullhash, z.molecule.fullhash, e.molecule.fullhash}) == 3
    assert (undefined.drawn_form, z.drawn_form, e.drawn_form) == (False, True, True)
    assert z.molecule.smiles == "COc1ccc(/C=C2\\NC(=S)NC2=O)cc1"
    # The stereo link types still see one skeleton (from the canonical tautomer).
    skeletons = {r.parts[0].skeleton.no_stereo_smiles for r in (undefined, z, e)}
    assert skeletons == {"COc1ccc(CC2=NC(=S)NC2=O)cc1"}
    assert z.parts[0].skeleton.tautomer_hash == e.parts[0].skeleton.tautomer_hash


def test_deuterated_enantiomers_stay_apart():
    # CHEMBL5219205 and CHEMBL5220856: deuterium at the centre slows racemization.
    r, s = (
        registered(reg.CHEMBL_SMILES, f"[2H]C([2H])([2H])[{c}]([2H])(NC(C)(C)C)C(=O)c1cccc(Cl)c1")
        for c in ("C@@", "C@")
    )
    assert r.drawn_form and r.molecule.fullhash != s.molecule.fullhash
    # Without the deuterium the parts are plain (R)- and (S)-bupropion.
    plain = registered(reg.SMILES, "C[C@@H](NC(C)(C)C)C(=O)c1cccc(Cl)c1")
    assert r.parts[0].structure.fullhash == plain.molecule.fullhash
    assert not plain.drawn_form and not r.parts[0].drawn_form


def _cip(smiles: str) -> list[str]:
    """The molecule's R/S labels, sorted (comparable across tautomers of one skeleton)."""
    mol = Chem.MolFromSmiles(smiles)
    rdCIPLabeler.AssignCIPLabels(mol)
    return sorted(a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode"))


#: docs/cases.md case 19: stereoisomers whose tautomer sets hold each other, (first, second,
#: the first's canonical tautomer). RDKit's alphabetical tie-break gave both the same form.
CASE_19 = {
    # BindingDB 704137 (S) and 704138 (R): the ring C=C can move to the other side of the
    # ring through the pyrazolopyrazine, which mirrors the ring around the centre.
    "cyclohexene": (
        "C[C@@]1(CN)CC=C(c2cnc3c(N4CCCc5ncccc54)n[nH]c3n2)CC1",
        "C[C@]1(CN)CC=C(c2cnc3c(N4CCCc5ncccc54)n[nH]c3n2)CC1",
    ),
    # D- and L-erythrose: the C=O can walk along the chain to the other end.
    "erythrose": ("O=C[C@H](O)[C@H](O)CO", "O=C[C@@H](O)[C@@H](O)CO"),
    # D- and L-ribose, open chain (CCD RB5 and ROR).
    "ribose": ("C([C@H]([C@H]([C@H](C=O)O)O)O)O", "C([C@@H]([C@@H]([C@@H](C=O)O)O)O)O"),
}


@pytest.mark.parametrize("name", CASE_19)
def test_case_19_stereoisomers_stay_apart(name):
    first, second = (registered(reg.SMILES, s) for s in CASE_19[name])
    assert first.molecule.fullhash != second.molecule.fullhash
    # Each keeps its drawn configuration (the canonical tautomer closest to the drawing).
    for smiles, result in zip(CASE_19[name], (first, second), strict=True):
        canonical = result.molecule.canonical_smiles.split(" ")[0]  # without the stereo groups
        assert _cip(canonical) == _cip(smiles)
        assert not result.drawn_form
    # The skeleton (for the stereo link types) is still one.
    assert first.parts[0].skeleton.no_stereo_smiles == second.parts[0].skeleton.no_stereo_smiles


def test_tie_break_keeps_rdkit_canonical_tautomer():
    # PickCanonical(Enumerate(m)) picks the amine here, Canonicalize the hydrazone; the
    # tie-break must not change which tautomer is canonical (CHEMBL1201214, hydralazine).
    result = registered(reg.CHEMBL_SMILES, "N/N=C1\\N=NC=C2C=CC=CC21", chirality=-1)
    assert result.parts[0].canonical.smiles.split(" ")[0] == "N/N=c1\\[nH]ncc2ccccc12"


def test_tie_break_keeps_the_other_stereo_cases():
    trans, cis = (
        registered(reg.SMILES, f"C[C@@H](N)[C@H]1CC[{c}H](C(=O)Nc2ccncc2)CC1")
        for c in ("C@", "C@@")
    )
    assert trans.molecule.fullhash != cis.molecule.fullhash
    alanine = registered(reg.SMILES, "N[C@@H](C)C(=O)O").molecule
    assert alanine.canonical_smiles.startswith("C[C@H](N)C(=O)O")
    # Keto and enol forms (CHEMBL1337, CHEMBL23996) still share the canonical tautomer.
    keto, enol = (
        registered(reg.SMILES, s)
        for s in (
            "O=C1CCCC(=O)C1C(=O)c1ccc(C(F)(F)F)cc1[N+](=O)[O-]",
            "O=C1CCCC(=O)C1=C(O)c1ccc(C(F)(F)F)cc1[N+](=O)[O-]",
        )
    )
    assert keto.molecule.fullhash == enol.molecule.fullhash


def test_tautomer_loses_stereo_compares_defined_elements():
    drawn = Chem.MolFromSmiles(THIOHYDANTOINS[1])
    assert reg.tautomer_loses_stereo(drawn, Chem.MolFromSmiles("COc1ccc(CC2=NC(=S)NC2=O)cc1"))
    assert not reg.tautomer_loses_stereo(drawn, drawn)
    alanine = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    assert not reg.tautomer_loses_stereo(alanine, Chem.MolFromSmiles("C[C@H](N)C(=O)O"))


def test_case_13_imine_hydrogen_is_removed_with_its_bond_stereo():
    # CCD 745 (1U6Q) draws the amidine's imine H with C=N stereo; ChEMBL does not.
    ccd = registered(reg.SMILES, "[H]/N=C(/N)c1ccc2cc(C3CC3c3ccccc3)ccc2c1")
    chembl = registered(reg.CHEMBL_SMILES, "N=C(N)c1ccc2cc(C3CC3c3ccccc3)ccc2c1", -1)
    assert "[H]" not in ccd.molecule.canonical_smiles
    assert ccd.molecule.fullhash == chembl.molecule.fullhash
    assert ccd.inchikey == chembl.inchikey


def test_double_bond_stereo_defined_by_hydrogens_is_kept():
    trans = registered(reg.SMILES, "[H]/C(C)=C(/[H])Cl")
    cis = registered(reg.SMILES, "[H]/C(C)=C(\\[H])Cl")
    assert trans.molecule.canonical_smiles == "C/C=C/Cl"
    assert trans.molecule.fullhash != cis.molecule.fullhash


def test_tautomer_hash_v2_is_used():
    # v2 merges 040's keto and enol forms as drawn, before any canonicalization.
    keto = reg.register(Chem.MolFromSmiles(CASE_16[0][1]))
    enol = reg.register(Chem.MolFromSmiles(CASE_16[0][2]))
    assert keto.canonical_smiles != enol.canonical_smiles
    assert keto.tautomer_hash == enol.tautomer_hash


def test_entry_scaffold_joins_the_part_scaffolds():
    result = registered(reg.SMILES, "c1ccccc1CCN.C1CCCCC1C(=O)O.Cl")
    part_scaffolds = sorted(p.scaffold.canonical_smiles for p in result.parts if p.scaffold)
    assert part_scaffolds == ["C1CCCCC1", "c1ccccc1"]
    assert result.scaffold is not None
    assert result.scaffold.canonical_smiles == "C1CCCCC1.c1ccccc1"
    assert reg.entry_scaffold_smiles(["c1ccccc1", None, "c1ccccc1", "C1CC1"]) == "C1CC1.c1ccccc1"
    assert reg.entry_scaffold_smiles([None]) is None


def test_scaffold_has_no_stereo():
    result = registered(reg.SMILES, MORPHINE)
    assert "@" not in result.parts[0].scaffold.canonical_smiles


def test_registration_is_deterministic():
    first = registered(reg.CHEMBL_SMILES, MORPHINE, 1)
    second = registered(reg.CHEMBL_SMILES, MORPHINE, 1)
    assert first == second


def test_record_errors_are_returned_not_raised():
    assert reg.register_record(("x", reg.SMILES, "not a smiles", None))[1:] == (
        None,
        "SMILES could not be parsed",
    )
    assert reg.register_record(("y", "molfile", "...", None))[2].startswith("unknown input kind")
    assert reg.register_record(("z", reg.SMILES, "", None))[2] == "empty SMILES"


def test_chembl_kind_follows_the_curated_chirality():
    assert reg.chembl_kind(reg.CHEMBL_RACEMIC) == reg.CHEMBL_RACEMIC_SMILES
    assert {reg.chembl_kind(c) for c in (-1, 1, 2, None)} == {reg.CHEMBL_SMILES}
    racemate = registered(reg.CHEMBL_RACEMIC_SMILES, MORPHINE)
    assert racemate == registered(reg.CHEMBL_SMILES, MORPHINE, reg.CHEMBL_RACEMIC)


# --- moved from the ChEMBL-pipeline tests (test_standardize.py, test_representations.py)

IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"
IMATINIB_KEY = "KTUFNOKKBVMGRW-UHFFFAOYSA-N"  # CCD STI and ChEMBL CHEMBL941
IBUPROFEN = "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1"
IBUPROFEN_KEY = "HEFNNWSXXWATRW-JTQLQIEISA-N"


def test_inchikey_matches_the_ccd_and_chembl():
    assert registered(reg.SMILES, IMATINIB).inchikey == IMATINIB_KEY
    assert registered(reg.CHEMBL_SMILES, IBUPROFEN, -1).inchikey == IBUPROFEN_KEY


def test_salt_inchi_keeps_the_counter_ion():
    salt = registered(reg.SMILES, "CN1CCC(CC1)c1ccccc1.Cl.Cl.O")
    assert salt.inchi.startswith("InChI=1S/C12H17N.2ClH.H2O/")
    organic, *inorganic = salt.parts  # organic first; equal sizes in hash order
    assert organic.structure.is_organic and organic.n_copies == 1
    assert sorted((p.structure.smiles, p.n_copies) for p in inorganic) == [("Cl", 2), ("O", 1)]


def test_parts_are_neutralized_to_the_free_acid():
    organic, sodium = registered(reg.SMILES, "CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1.[Na+]").parts
    assert organic.inchikey == IBUPROFEN_KEY
    assert sodium.structure.smiles == "[Na+]" and not sodium.structure.is_organic
    assert sodium.scaffold is None


def test_zwitterions_are_neutralized():
    zwitterion = registered(reg.SMILES, "[NH3+]CCC(=O)[O-]")
    assert zwitterion.molecule.fullhash == registered(reg.SMILES, "NCCC(=O)O").molecule.fullhash


def test_stereo_is_kept():
    l_ala, d_ala = (registered(reg.SMILES, s) for s in ("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"))
    assert l_ala.inchikey != d_ala.inchikey
    assert l_ala.molecule.fullhash != d_ala.molecule.fullhash
    # The canonical tautomer keeps the stereo next to the carbonyl (D13).
    assert l_ala.molecule.smiles == "C[C@H](N)C(=O)O |a:1|"
    assert l_ala.parts[0].structure.no_stereo_smiles == "CC(N)C(=O)O"


@pytest.mark.parametrize(
    ("smiles", "layer"),
    [
        # CCD HEM: Fe–N coordination becomes dative bonds the InChI reader rejects.
        (
            "Cc1c2n3c(c1CCC(=O)O)C=C4C(=C(C5=[N]4[Fe]36[N]7=C(C=C8N6C(=C5)C(=C8C)C=C)"
            "C(=C(C7=C2)C)C=C)C)CCC(=O)O",
            "InChI=1S/C34H34N4O4.Fe/",
        ),
        # CCD CPT (cisplatin): the ammine ligands must stay NH3, not become NH2-.
        ("[NH3][Pt]([NH3])(Cl)Cl", "2H3N"),
    ],
)
def test_metal_complexes_get_an_inchi(smiles, layer):
    result = registered(reg.SMILES, smiles)
    assert layer in result.inchi
    assert all(p.inchikey for p in result.parts)


@pytest.mark.parametrize(
    "smiles", ["C[C@H](N)[C@@H](C)O |r|", "C[C@H](N)[C@@H](C)O |r,c:3|", "C[C@H](N)[C@@H](C)O"]
)
def test_bindingdb_cxsmiles_stereo_is_absolute(smiles):
    """BindingDB (D18): stereo as drawn, like the CCD; ChemAxon's ``|r|`` is ignored."""
    result = registered(reg.CXSMILES, smiles)
    assert result.molecule.smiles == "C[C@H](N)[C@@H](C)O |a:1,3|"
    assert result == registered(reg.SMILES, "C[C@H](N)[C@@H](C)O")


def test_scaffold_of_a_part():
    [part] = registered(reg.SMILES, "O=C(O)[C@@H]1CCCN1C(=O)c1ccc2ccccc2c1").parts
    assert part.scaffold.canonical_smiles == "O=C(c1ccc2ccccc2c1)N1CCCC1"
    assert registered(reg.SMILES, "CCCCO").parts[0].scaffold is None


def test_too_many_stereoisomers_are_not_enumerated():
    # 11 undefined stereocentres: 2,048 > MAX_STEREOISOMERS possible isomers.
    [part] = registered(reg.SMILES, "C" + "C(O)" * 11 + "CC").parts
    assert part.stereo_capped and part.stereoisomers == ()
    assert part.structure.no_stereo_smiles


@pytest.mark.parametrize(
    ("a", "b", "same"),
    [
        # Bupropion (R)/(S): the centre is alpha to the ketone (case 17).
        ("C[C@@H](NC(C)(C)C)C(=O)c1cccc(Cl)c1", "C[C@H](NC(C)(C)C)C(=O)c1cccc(Cl)c1", True),
        # An enone's C=C (as in 2CR) is in the tautomeric system.
        ("C/C=C/C=C(\\C#N)C(C)O", "C/C=C/C=C(/C#N)C(C)O", True),
        # Stable stereo keeps different hashes: amino acids, ibuprofen, stilbene.
        ("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O", False),
        ("CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1", "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1", False),
        ("c1ccccc1/C=C/c1ccccc1", "c1ccccc1/C=C\\c1ccccc1", False),
    ],
)
def test_tautomer_hash_ignores_only_tautomeric_stereo(a, b, same):
    """``molecule_links.tautomeric_stereo_only`` compares the parts' tautomer layers."""
    first, second = (registered(reg.SMILES, s).parts[0].structure for s in (a, b))
    assert first.fullhash != second.fullhash
    assert (first.tautomer_hash == second.tautomer_hash) is same


def test_build_record_needs_an_inchi():
    source_id, result, error = reg.build_record(("STI", reg.SMILES, IMATINIB))
    assert (source_id, result.inchikey, error) == ("STI", IMATINIB_KEY, None)
    assert reg.build_record(("X", reg.SMILES, "C1CC"))[1:] == (None, "SMILES could not be parsed")
    assert "unknown input kind" in reg.build_record(("Z", "molfile", "..."))[2]
