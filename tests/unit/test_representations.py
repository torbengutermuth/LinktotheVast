"""Molecule representations (D11): parts, CXSMILES with enhanced stereo, scaffolds."""

import pytest
from rdkit import Chem

from bioactivity_linker.ingestion.entries import standardize_all
from bioactivity_linker.molecules.representations import (
    DEFAULT_MAX_TAUTOMERS,
    max_tautomers,
    set_max_tautomers,
)
from bioactivity_linker.molecules.standardize import SMILES, from_molblock, from_smiles

IBUPROFEN = "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1"
IBUPROFEN_KEY = "HEFNNWSXXWATRW-JTQLQIEISA-N"


def _molfile(smiles: str, chiral_flag: int) -> str:
    """A V2000 molfile of ``smiles`` with the given chiral flag, as ChEMBL ships them."""
    lines = Chem.MolToMolBlock(Chem.MolFromSmiles(smiles)).splitlines()
    lines[3] = lines[3][:12] + f"{chiral_flag:>3}" + lines[3][15:]
    return "\n".join(lines) + "\n"


def test_single_molecule_has_one_part_with_the_same_inchi():
    result = from_smiles(IBUPROFEN)
    rep = result.representations
    assert not rep.is_mixture and rep.n_fragments == 1
    [part] = rep.parts
    assert part.inchikey == result.inchikey == IBUPROFEN_KEY
    assert part.is_organic and part.n_copies == 1 and part.scaffold_smiles == "c1ccccc1"


def test_salt_is_split_and_neutralized_and_counted():
    result = from_smiles("CN1CCC(CC1)c1ccccc1.Cl.Cl.O")
    rep = result.representations
    assert rep.is_mixture and rep.n_fragments == 4
    assert [(p.smiles, p.is_organic, p.n_copies) for p in rep.parts] == [
        ("CN1CCC(c2ccccc2)CC1", True, 1),  # organic first
        ("Cl", False, 2),
        ("O", False, 1),
    ]
    # The molecule itself keeps the salt.
    assert result.inchi.startswith("InChI=1S/C12H17N.2ClH.H2O/")


def test_parts_are_neutralized():
    [organic, sodium] = from_smiles("CC(C)Cc1ccc([C@H](C)C(=O)[O-])cc1.[Na+]").representations.parts
    assert organic.inchikey == IBUPROFEN_KEY  # the free acid
    assert sodium.smiles == "[Na+]" and not sodium.is_organic and sodium.scaffold_smiles is None


def test_each_organic_part_is_separate():
    parts = from_smiles("CCO.OC(=O)c1ccccc1").representations.parts
    assert [p.smiles for p in parts] == ["O=C(O)c1ccccc1", "CCO"]
    assert all(p.is_organic for p in parts)


def test_isotopes_are_removed_from_parts_only():
    result = from_smiles("[2H]C([2H])([2H])N1CC[C@@H](O)C1")
    [part] = result.representations.parts
    assert "/i" in result.inchi  # the molecule keeps its isotopes
    assert "/i" not in part.inchi and part.inchikey == from_smiles("CN1CC[C@@H](O)C1").inchikey
    assert "2H" not in part.smiles


@pytest.mark.parametrize(
    ("flag", "group"),
    [(0, "&1"), (1, "a")],  # chiral flag 0: racemic/relative (AND group); 1: absolute
)
def test_chembl_chiral_flag_becomes_enhanced_stereo(flag, group):
    result = from_molblock(_molfile(IBUPROFEN, flag))
    assert result.inchikey == IBUPROFEN_KEY  # standard InChI cannot tell the difference
    assert result.representations.smiles.endswith(f"|{group}:8|")
    assert result.representations.parts[0].smiles.endswith(f"|{group}:8|")


def test_ccd_stereo_is_absolute_and_matches_chembl():
    from_ccd = from_smiles(IBUPROFEN).representations.smiles
    assert from_ccd == from_molblock(_molfile(IBUPROFEN, 1)).representations.smiles


def test_scaffold_has_no_stereo_and_acyclic_parts_have_none():
    [part] = from_smiles("O=C(O)[C@@H]1CCCN1C(=O)c1ccc2ccccc2c1").representations.parts
    assert part.scaffold_smiles == "O=C(c1ccc2ccccc2c1)N1CCCC1"
    assert from_smiles("CCCCO").representations.parts[0].scaffold_smiles is None


def test_metal_complex_parts_get_an_inchi():
    [part] = from_smiles("[NH3][Pt]([NH3])(Cl)Cl").representations.parts
    assert part.inchikey == "LXZZYRPGZAFOLE-UHFFFAOYSA-L"  # the CCD's key for cisplatin
    assert not part.is_organic and part.error is None


# --- Linking representations (D13) ---------------------------------------------


TRIAZOLES = ("Oc1cccc(-c2n[nH]c(NC)n2)c1", "Oc1cccc(-c2nnc(NC)[nH]2)c1")  # two tautomers


@pytest.fixture
def default_tautomer_limit():
    """Restore the process-wide tautomer limit after a test changes it."""
    yield
    set_max_tautomers(DEFAULT_MAX_TAUTOMERS)


def test_tautomers_get_the_same_smiles():
    a, b = (from_smiles(s).representations.parts[0] for s in TRIAZOLES)
    assert a.smiles == b.smiles and a.smiles_without_stereo == b.smiles_without_stereo
    assert a.scaffold_smiles == b.scaffold_smiles


def test_tautomer_limit_is_configurable(default_tautomer_limit):
    assert max_tautomers() == DEFAULT_MAX_TAUTOMERS
    set_max_tautomers(1)  # only the drawn tautomer: no longer canonical
    a, b = (from_smiles(s).representations.parts[0] for s in TRIAZOLES)
    assert a.smiles != b.smiles
    with pytest.raises(ValueError):
        set_max_tautomers(0)


@pytest.mark.parametrize("workers", [1, 2])
def test_tautomer_limit_reaches_the_workers(workers, default_tautomer_limit):
    records = [(str(i), SMILES, s) for i, s in enumerate(TRIAZOLES)]
    for limit, same in ((1, False), (DEFAULT_MAX_TAUTOMERS, True)):
        results = standardize_all(records, workers=workers, max_tautomers=limit)
        smiles = {r.representations.parts[0].smiles for _, r, _ in results}
        assert (len(smiles) == 1) is same


def test_tautomer_canonicalization_keeps_stereo_next_to_carbonyls():
    [part] = from_smiles("C[C@H](N)C(=O)O").representations.parts  # L-alanine
    assert part.smiles == "C[C@H](N)C(=O)O |a:1|"
    assert part.smiles_without_stereo == "CC(N)C(=O)O"


@pytest.mark.parametrize(
    ("flag", "n_isomers"),
    [(0, 2), (1, 1)],  # racemic/relative: both enantiomers; absolute: just this one
)
def test_stereoisomers_follow_the_stereo_groups(flag, n_isomers):
    [part] = from_molblock(_molfile(IBUPROFEN, flag)).representations.parts
    assert len(part.stereoisomers) == n_isomers and not part.stereo_capped
    assert IBUPROFEN in part.stereoisomers


def test_undefined_stereo_is_enumerated():
    [part] = from_smiles("CC(C)Cc1ccc(C(C)C(=O)O)cc1").representations.parts
    assert sorted(part.stereoisomers) == sorted(
        ["CC(C)Cc1ccc([C@H](C)C(=O)O)cc1", "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"]
    )


def test_too_many_stereoisomers_are_not_enumerated():
    # 11 undefined stereocentres: 2,048 > MAX_STEREOISOMERS possible isomers.
    polyol = "C" + "C(O)" * 11 + "CC"
    [part] = from_smiles(polyol).representations.parts
    assert part.stereo_capped and part.stereoisomers == ()
    assert part.smiles_without_stereo is not None
