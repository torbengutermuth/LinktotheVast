"""Reference keys for excluded parts (D12)."""

from linktothevast.molecules import registration as reg
from linktothevast.molecules.counterions import counterion_keys, unwanted_keys


def _part_key(smiles: str) -> str:
    return reg.register_molecule(reg.read_input(reg.SMILES, smiles)).parts[0].inchikey


def _block(smiles: str) -> str:
    return _part_key(smiles)[:14]


def test_counterion_list_matches_any_stereo_and_charge_form():
    keys = counterion_keys()
    assert keys[_block("OC(=O)C(F)(F)F")] == "Triflutate"
    assert _block("CS(=O)(=O)[O-]") in keys  # mesylate, neutralized like a part
    assert _block("OC(=O)[C@@H](O)[C@H](O)C(O)=O") in keys  # any tartaric acid
    assert _block("CC(C)Cc1ccc(C(C)C(=O)O)cc1") not in keys


def test_unwanted_keys_use_the_full_part_inchikey():
    keys = unwanted_keys([("GOL", "OCC(O)CO"), ("BAD", "not a smiles"), ("NONE", None)])
    assert keys == {_part_key("OCC(O)CO"): "GOL"}
