"""Shared representation helpers (D11, D13): canonical tautomer and its limit."""

import pytest

from linktothevast.ingestion.entries import standardize_all
from linktothevast.molecules import registration as reg
from linktothevast.molecules.representations import (
    DEFAULT_MAX_TAUTOMERS,
    max_tautomers,
    set_max_tautomers,
)

TRIAZOLES = ("Oc1cccc(-c2n[nH]c(NC)n2)c1", "Oc1cccc(-c2nnc(NC)[nH]2)c1")  # two tautomers


@pytest.fixture
def default_tautomer_limit():
    """Restore the process-wide tautomer limit after a test changes it."""
    yield
    set_max_tautomers(DEFAULT_MAX_TAUTOMERS)


def _part(smiles: str) -> reg.Part:
    return reg.register_molecule(reg.read_input(reg.SMILES, smiles)).parts[0]


def test_tautomers_get_the_same_smiles():
    a, b = (_part(s) for s in TRIAZOLES)
    assert a.structure.smiles == b.structure.smiles
    assert a.structure.fullhash == b.structure.fullhash
    assert a.scaffold == b.scaffold


def test_tautomer_limit_is_configurable(default_tautomer_limit):
    assert max_tautomers() == DEFAULT_MAX_TAUTOMERS
    set_max_tautomers(1)  # only the drawn tautomer: no longer canonical
    a, b = (_part(s) for s in TRIAZOLES)
    assert a.structure.smiles != b.structure.smiles
    with pytest.raises(ValueError):
        set_max_tautomers(0)


@pytest.mark.parametrize("workers", [1, 2])
def test_tautomer_limit_reaches_the_workers(workers, default_tautomer_limit):
    records = [(str(i), reg.SMILES, s) for i, s in enumerate(TRIAZOLES)]
    for limit, same in ((1, False), (DEFAULT_MAX_TAUTOMERS, True)):
        results = standardize_all(records, workers=workers, max_tautomers=limit)
        smiles = {r.parts[0].structure.smiles for _, r, _ in results}
        assert (len(smiles) == 1) is same
