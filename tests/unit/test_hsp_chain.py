"""Chaining the HSPs of one sequence pair (D3 amendment, 2026-12-11)."""

import pytest

from linktothevast.sequences.hsp_chain import (
    Hsp,
    _covered,
    chain_hsps,
    collinear,
    merge_chain,
)


def hsp(hit_id, s, a, *, identity=97.0, bit=500.0, lengths=(400, 320), btop=None):
    """An ungapped HSP from structure span ``s`` to activity span ``a``."""
    length = s[1] - s[0] + 1
    n_identical = round(length * identity / 100)
    return Hsp(
        hit_id=hit_id,
        identity=identity,
        n_identical=n_identical,
        alignment_length=length,
        n_mismatches=length - n_identical,
        n_gaps=0,
        structure_start=s[0],
        structure_end=s[1],
        activity_start=a[0],
        activity_end=a[1],
        structure_length=lengths[0],
        activity_length=lengths[1],
        evalue=1e-100,
        bit_score=bit,
        btop=btop,
    )


# A receptor (activity, 320 residues) with a 120-residue fusion partner inserted after
# residue 200 in the structure (400 residues): two HSPs on either side of the insertion.
BEFORE = hsp(1, (1, 200), (1, 200), bit=400.0)
AFTER = hsp(2, (321, 400), (201, 280), bit=150.0)


def test_covered_counts_overlaps_once():
    assert _covered([(1, 10), (5, 20), (30, 30), (8, 12)]) == 21
    assert _covered([]) == 0


def test_collinear_needs_the_same_order_on_both_sequences():
    assert collinear(BEFORE, AFTER) and collinear(AFTER, BEFORE)
    swapped = hsp(3, (321, 400), (1, 80))
    assert not collinear(BEFORE, swapped)


def test_collinear_allows_a_limited_overlap_only():
    assert collinear(BEFORE, hsp(3, (151, 260), (151, 260)))  # 50 residues
    assert not collinear(BEFORE, hsp(3, (150, 260), (150, 260)))  # 51 residues
    assert not collinear(BEFORE, hsp(3, (191, 260), (191, 260)), max_overlap=9)
    assert not collinear(BEFORE, hsp(3, (50, 150), (250, 300)))  # contained in structure


def test_a_repeat_aligning_twice_to_one_stretch_is_not_chained():
    repeat = hsp(3, (210, 300), (1, 90), bit=200.0)
    assert chain_hsps([BEFORE, repeat]) == [BEFORE]


def test_chain_starts_with_the_best_and_skips_weak_hsps():
    weak = hsp(3, (321, 400), (201, 280), identity=40.0, bit=300.0)
    assert chain_hsps([AFTER, weak, BEFORE]) == [BEFORE, AFTER]
    with pytest.raises(ValueError):
        chain_hsps([])


def test_merge_of_a_fusion_construct_passes_d3():
    match = merge_chain(chain_hsps([BEFORE, AFTER]))
    assert match.hit_ids == (1, 2) and match.n_chained == 2
    assert match.alignment_length == 280 and match.n_identical == 194 + 78
    assert match.identity == pytest.approx(100 * 272 / 280, abs=1e-3)
    # The activity sequence is the shorter one: 280 of 320 residues together, 200 alone.
    assert match.shorter_coverage == match.activity_coverage == 87.5
    assert match.best_hsp_shorter_coverage == 62.5
    assert match.structure_coverage == 70.0
    assert match.bit_score == 550.0 and match.evalue == 1e-100


def test_a_single_hsp_merges_to_itself():
    match = merge_chain([BEFORE])
    assert match.n_chained == 1 and match.identity == match.best_hsp_identity
    assert match.shorter_coverage == match.best_hsp_shorter_coverage == 62.5
    with pytest.raises(ValueError):
        merge_chain([])


def test_overlapping_columns_count_once_with_btop():
    # The best HSP runs 10 residues into the insert (structure 201-210 against activity
    # 201-210, all mismatched); the second aligns activity 201-280 again, identically.
    first = hsp(1, (1, 210), (1, 210), bit=400.0, btop="200" + "AC" * 10)
    second = hsp(2, (321, 400), (201, 280), bit=150.0, identity=100.0, btop="80")
    match = merge_chain(chain_hsps([first, second]))
    # Activity 201-210 is counted once, from the best HSP: 210 + 70 columns.
    assert match.alignment_length == 280 and match.n_identical == 270
    assert match.n_mismatches == 10 and match.n_gaps == 0
    assert match.activity_coverage == 87.5
