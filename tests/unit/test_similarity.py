"""Tanimoto search for the ``similar`` link type (molecules/similarity.py)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from rdkit import DataStructs
from rdkit.Chem import MolFromSmiles, rdFingerprintGenerator

from linktothevast.molecules.similarity import (
    band,
    fingerprint,
    fingerprints,
    pair_tanimoto,
    search,
)

STRUCTURES = [
    "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",  # imatinib
    "CC(C)Cc1ccc(C(C)C(=O)O)cc1",  # ibuprofen
    "c1ccccc1",
    "not a smiles",
]
ACTIVITIES = [
    "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "Cc1ccc(NC(=O)c2ccc(CN3CCNCC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",  # N-desmethyl imatinib
    "CC(C)Cc1ccc(C(C)C(=O)OC)cc1",  # ibuprofen methyl ester
    "CCCCCCCCCC",
    "Cc1ccccc1",
    "OCC(O)CO",
]


def _rdkit(a: str, b: str) -> float:
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return DataStructs.TanimotoSimilarity(
        gen.GetFingerprint(MolFromSmiles(a)), gen.GetFingerprint(MolFromSmiles(b))
    )


def test_fingerprint_matches_rdkit_tanimoto():
    s, a = fingerprints(STRUCTURES[:3]), fingerprints(ACTIVITIES)
    ia = np.array([0, 0, 1, 2], dtype=np.int64)
    ib = np.array([0, 1, 2, 4], dtype=np.int64)
    got = pair_tanimoto(s, a, ia, ib)
    want = [_rdkit(STRUCTURES[i], ACTIVITIES[j]) for i, j in zip(ia, ib, strict=True)]
    assert got.tolist() == pytest.approx([round(w, 3) for w in want], abs=1e-9)
    assert got[0] == 1.0


def test_invalid_smiles_is_marked_and_never_found():
    assert fingerprint("not a smiles") is None
    s = fingerprints(STRUCTURES)
    assert s.valid.tolist() == [True, True, True, False]
    hits = search(s, fingerprints(ACTIVITIES), 0.01, threads=2)
    assert 3 not in hits.query.tolist()
    nan = pair_tanimoto(s, fingerprints(ACTIVITIES), np.array([3]), np.array([0]))
    assert math.isnan(nan[0])


@pytest.mark.parametrize("floor", [0.3, 0.5, 0.7])
def test_search_equals_brute_force(floor):
    s, a = fingerprints(STRUCTURES), fingerprints(ACTIVITIES)
    want = sorted(
        (i, j, round(_rdkit(x, y), 3))
        for i, x in enumerate(STRUCTURES)
        if s.valid[i]
        for j, y in enumerate(ACTIVITIES)
        if _rdkit(x, y) >= floor
    )
    # A block smaller than the target set exercises the per-block bit-count slices.
    hits = search(s, a, floor, threads=3, block=2)
    got = list(zip(hits.query.tolist(), hits.target.tolist(), hits.tanimoto.tolist(), strict=True))
    assert got == want


def test_search_on_random_fingerprints_equals_brute_force():
    rng = np.random.default_rng(7)
    from linktothevast.molecules.similarity import Fingerprints

    def random_fps(n: int) -> Fingerprints:
        bits = rng.random((n, 2048)) < rng.uniform(0.005, 0.04, size=(n, 1))
        words = np.packbits(bits.astype(np.uint8), axis=1).view(np.uint64)
        return Fingerprints(words, np.ones(n, dtype=bool))

    q, t = random_fps(40), random_fps(300)
    hits = search(q, t, 0.2, threads=4, block=37)
    common = np.array(
        [[np.bitwise_count(t.words[j] & q.words[i]).sum() for j in range(300)] for i in range(40)]
    )
    sims = common / (q.counts[:, None] + t.counts[None, :] - common)
    want = {(i, j) for i, j in zip(*np.nonzero(sims >= 0.2), strict=True)}
    assert set(zip(hits.query.tolist(), hits.target.tolist(), strict=True)) == want


def test_floor_must_be_a_coefficient():
    s = fingerprints(STRUCTURES[:1])
    with pytest.raises(ValueError):
        search(s, s, 0)


def test_band():
    assert band(0.73) == pytest.approx(0.7)
    assert band(0.7) == pytest.approx(0.7)
    assert band(0.6999) == pytest.approx(0.7)  # rounded to three decimals first
    assert band(1.0) == pytest.approx(1.0)
    assert band(None) is None
