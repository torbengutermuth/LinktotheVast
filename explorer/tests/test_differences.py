"""Offline checks for the difference highlighting of the Molecule links page."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from differences import differences  # noqa: E402


def _symbols(smiles: str, indices: tuple[int, ...]) -> list[str]:
    mol = Chem.MolFromSmiles(smiles)
    return [
        f"{mol.GetAtomWithIdx(i).GetIsotope() or ''}{mol.GetAtomWithIdx(i).GetSymbol()}"
        for i in indices
    ]


def _diff(first: str, second: str):
    return differences(Chem.MolFromSmiles(first), Chem.MolFromSmiles(second))


def test_identical_molecules_have_no_highlight():
    d = _diff("CCO.Cl", "Cl.OCC")
    assert d.first.atoms == d.second.atoms == ()
    assert d.first.bonds == d.second.bonds == ()
    assert d.complete


def test_counter_ion_is_highlighted():
    d = _diff("COc1ccccc1N", "COc1ccccc1N.Cl")
    assert d.first.atoms == ()
    assert _symbols("COc1ccccc1N.Cl", d.second.atoms) == ["Cl"]


def test_deuterium_atoms_only():
    # Y60 against deuterated (R)-bupropion (docs/cases.md case 17): the carbons that
    # carry the deuterium keep their place, so only D atoms and C-D bonds are marked.
    plain = "C[C@@H](NC(C)(C)C)C(=O)c1cccc(Cl)c1 |a:1|"
    heavy = "[2H]C([2H])([2H])[C@@]([2H])(NC(C)(C)C)C(=O)c1cccc(Cl)c1 |a:4|"
    d = _diff(plain, heavy)
    assert d.first.atoms == d.first.bonds == ()
    assert _symbols(heavy, d.second.atoms) == ["2H"] * 4
    assert len(d.second.bonds) == 4


def test_hydrogen_moved_without_a_substituent_is_marked():
    # Pyrazole NH tautomers: same bonds (aromatic), the H sits on the other nitrogen.
    d = _diff("Cc1cc(C(=O)O)[nH]n1", "Cc1cc(C(=O)O)n[nH]1")
    assert sorted(_symbols("Cc1cc(C(=O)O)[nH]n1", d.first.atoms)) == ["N", "N"]


@pytest.mark.parametrize(
    "second",
    ["C[C@@H](N)C(=O)O", "C[C@H](N)C(=O)O |&1:1|", "CC(N)C(=O)O"],
    ids=["enantiomer", "racemate", "undefined"],
)
def test_stereocentre_that_differs(second):
    d = _diff("C[C@H](N)C(=O)O", second)
    assert d.first.atoms == d.second.atoms == (1,)
    assert d.first.bonds == ()


def test_double_bond_stereo():
    d = _diff("C/C=C/C", "C/C=C\\C")
    assert d.first.atoms == ()
    assert d.first.bonds == d.second.bonds == (1,)


def test_tautomer_marks_the_moved_hydrogen_and_bond():
    d = _diff("Oc1ccncc1", "O=c1cc[nH]cc1")
    assert _symbols("Oc1ccncc1", d.first.atoms) == ["O", "N"]
    assert d.first.bonds == d.second.bonds == (0,)


def test_scaffold_link_marks_the_different_substituent():
    d = _diff("NCCc1ccccc1", "OCCc1ccccc1")
    assert _symbols("NCCc1ccccc1", d.first.atoms) == ["N"]
    assert _symbols("OCCc1ccccc1", d.second.atoms) == ["O"]


def test_attachment_atom_of_an_extra_substituent_is_not_marked():
    d = _diff("c1ccccc1CC", "c1ccc(F)cc1CC")
    assert d.first.atoms == ()
    assert _symbols("c1ccc(F)cc1CC", d.second.atoms) == ["F"]


def test_mixture_pairs_each_fragment():
    # The connected MCS alone would match only one of the two organic fragments.
    d = _diff("c1ccccc1O.NCCN", "c1ccccc1N.NCCN")
    assert _symbols("c1ccccc1O.NCCN", d.first.atoms) == ["O"]
    assert _symbols("c1ccccc1N.NCCN", d.second.atoms) == ["N"]
