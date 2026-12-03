"""Merging the sequence pairs behind one entry link (D4, 2026-12-03)."""

import pytest

from bioactivity_linker.sequences.merge import PairMatch, merge_matches

# 1O5M against human farnesyltransferase: chain A (alpha) and chain B (beta).
ALPHA = PairMatch(1, 10, 93.103, 351, 377, 643.0, 1e-200, 99.683, 377)
BETA = PairMatch(2, 20, 96.568, 422, 437, 886.0, 1e-250, 100.0, 437)


def test_two_subunits_merge_into_one_identity_and_score():
    merged = merge_matches([ALPHA, BETA])
    assert merged.identity == pytest.approx(100 * 773 / 814, abs=1e-3)  # 94.963
    assert merged.bit_score == 1529.0
    assert merged.evalue == 1e-200  # the weakest pair
    assert merged.best is BETA  # by bit score
    assert (merged.n_structure_sequences, merged.n_activity_sequences) == (2, 2)
    expected = (99.683 * 377 + 100.0 * 437) / 814
    assert merged.shorter_coverage == pytest.approx(expected, abs=1e-3)


def test_a_homodimer_is_one_pair_not_two():
    merged = merge_matches([BETA, BETA])
    assert (merged.identity, merged.bit_score) == (pytest.approx(96.568, abs=1e-3), 886.0)
    assert (merged.n_structure_sequences, merged.n_activity_sequences) == (1, 1)


def test_nothing_to_merge_is_an_error():
    with pytest.raises(ValueError):
        merge_matches([])
