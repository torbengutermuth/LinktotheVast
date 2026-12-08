"""Molecule standardization: mixtures are kept, both inputs give the same InChI."""

import pytest
from rdkit import Chem

from linktothevast.molecules.standardize import (
    CXSMILES,
    MOLFILE,
    SMILES,
    StandardizationError,
    from_cxsmiles,
    from_molblock,
    from_smiles,
    standardize_record,
)

IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"
IMATINIB_KEY = "KTUFNOKKBVMGRW-UHFFFAOYSA-N"  # CCD STI and ChEMBL CHEMBL941


def test_smiles_and_molfile_give_the_same_inchi():
    from_smi = from_smiles(IMATINIB)
    from_mol = from_molblock(Chem.MolToMolBlock(Chem.MolFromSmiles(IMATINIB)))
    assert from_smi == from_mol
    assert from_smi.inchikey == IMATINIB_KEY


def test_salts_and_mixtures_are_not_split():
    salt = from_smiles("CC(=O)[O-].[Na+]")
    assert salt.inchi.startswith("InChI=1S/C2H4O2.Na/")
    assert salt.inchikey != from_smiles("CC(=O)O").inchikey


def test_standardization_neutralizes_zwitterions():
    assert from_smiles("[NH3+]CCC(=O)[O-]").inchikey == from_smiles("NCCC(=O)O").inchikey


def test_stereo_is_kept():
    assert from_smiles("C[C@H](N)C(=O)O").inchikey != from_smiles("C[C@@H](N)C(=O)O").inchikey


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
    assert layer in from_smiles(smiles).inchi


def test_unparsable_input_is_reported():
    with pytest.raises(StandardizationError):
        from_smiles("not a smiles")
    with pytest.raises(StandardizationError):
        from_molblock("")


def test_standardize_record_never_raises():
    source_id, result, error = standardize_record(("STI", SMILES, IMATINIB))
    assert (source_id, result.inchikey, error) == ("STI", IMATINIB_KEY, None)
    source_id, result, error = standardize_record(("X", SMILES, "C1CC"))
    assert (source_id, result) == ("X", None) and error
    assert standardize_record(("Y", MOLFILE, None))[2] == "empty molfile"
    assert "unknown input kind" in standardize_record(("Z", "inchi", "InChI=1S/H2O/h1H2"))[2]


@pytest.mark.parametrize(
    "smiles", ["C[C@H](N)[C@@H](C)O |r|", "C[C@H](N)[C@@H](C)O |r,c:3|", "C[C@H](N)[C@@H](C)O"]
)
def test_cxsmiles_stereo_is_absolute(smiles):
    """BindingDB (D18): stereo as drawn, like the CCD; ChemAxon's ``|r|`` is ignored."""
    result = from_cxsmiles(smiles)
    assert result.representations.smiles == "C[C@H](N)[C@@H](C)O |a:1,3|"
    assert result == from_smiles("C[C@H](N)[C@@H](C)O")
    _, record, error = standardize_record(("bindingdb:1", CXSMILES, "C[C@H](N)C(=O)O |r|"))
    assert error is None and record.representations.smiles.endswith("|a:1|")
