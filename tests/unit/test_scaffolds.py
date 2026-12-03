"""Which Bemis-Murcko scaffolds get scaffold links (D2, revised 2026-12-03)."""

import pytest

from bioactivity_linker.molecules.scaffolds import (
    DEFAULT_MIN_SCAFFOLD_ATOMS,
    ScaffoldRule,
    canonical_scaffold,
    heavy_atoms,
)


@pytest.fixture(scope="module")
def rule():
    return ScaffoldRule.load()


def test_default_cutoff_is_seven_heavy_atoms(rule):
    assert rule.min_atoms == DEFAULT_MIN_SCAFFOLD_ATOMS == 7


@pytest.mark.parametrize(
    ("scaffold", "linked"),
    [
        ("c1ccccc1", False),  # benzene: 84.5 million of 93.3 million links
        ("c1ccncc1", False),  # pyridine
        ("C1CCCCC1", False),  # cyclohexane
        ("C1=COCCC1", False),  # dihydropyran (DANA, zanamivir): deliberately not allowed
        ("C1CCOCC1", True),  # pyranose sugars, allow-listed
        ("C1CCOC1", True),  # furanose sugars, allow-listed
        ("c1ccc2[nH]ccc2c1", True),  # indole, 9 atoms
        ("c1ccc2ccccc2c1", True),  # naphthalene, 10 atoms
    ],
)
def test_small_rings_are_cut_except_sugars(rule, scaffold, linked):
    assert rule.links(canonical_scaffold(scaffold)) is linked


def test_allow_list_is_canonicalized(tmp_path):
    path = tmp_path / "allow.toml"
    path.write_text('scaffolds = ["O1CCCCC1"]\n')
    rule = ScaffoldRule.load(path=path)
    assert rule.allowed == frozenset({canonical_scaffold("C1CCOCC1")})
    assert rule.links(canonical_scaffold("C1CCOCC1"))


def test_zero_links_every_scaffold_and_bad_smiles_are_not_linked():
    rule = ScaffoldRule(min_atoms=0)
    assert rule.linked(["C1CC1", "not a smiles"]) == ["C1CC1"]
    assert heavy_atoms("not a smiles") is None
    with pytest.raises(ValueError):
        canonical_scaffold("not a smiles")
