"""Best entry link: target-type rules and the per-target comparison (D4, 2026-12-03)."""

import pytest

from bioactivity_linker.linking.selection import (
    OTHER_TYPE_RANK,
    allows_several_sequences,
    target_type_rank,
    target_type_ranks_sql,
)
from bioactivity_linker.sequences.merge import PairMatch
from bioactivity_linker.sequences.sites import SiteResidue
from bioactivity_linker.sequences.target_match import ChainPair, match_target


def test_complex_like_types_may_use_several_sequences():
    for complex_like in (
        "PROTEIN COMPLEX",
        "PROTEIN COMPLEX GROUP",
        "PROTEIN-PROTEIN INTERACTION",
        "CHIMERIC PROTEIN",
        "PROTEIN NUCLEIC-ACID COMPLEX",
    ):
        assert allows_several_sequences(complex_like)
    for alternatives in ("SINGLE PROTEIN", "PROTEIN FAMILY", "SELECTIVITY GROUP", None):
        assert not allows_several_sequences(alternatives)


def test_defined_targets_rank_before_groups():
    ranks = [
        target_type_rank(t)
        for t in ("SINGLE PROTEIN", "PROTEIN COMPLEX", "PROTEIN FAMILY", "SELECTIVITY GROUP")
    ]
    assert ranks == sorted(ranks) and ranks[0] == 1
    assert target_type_rank("ORGANISM") == target_type_rank(None) == OTHER_TYPE_RANK
    assert "('SINGLE PROTEIN', 1)" in target_type_ranks_sql()


def _pair(chain, structure_id, activity_id, bit, n_residues, label):
    return ChainPair(
        chain=chain,
        pair=PairMatch(structure_id, activity_id, 100.0, 100, 100, bit, 1e-50, 100.0, 100),
        btop="100",
        structure_start=1,
        activity_start=1,
        residues=tuple(SiteResidue(p) for p in range(1, n_residues + 1)),
        label=label,
    )


# A ligand between chain A (10 site residues, matching sequence 10) and chain B
# (5 site residues, matching sequence 20), e.g. two subunits.
PAIRS = [_pair("A", 1, 10, 600.0, 10, "P1"), _pair("B", 2, 20, 800.0, 5, "P2")]


def test_a_complex_uses_both_sequences():
    match = match_target(PAIRS, several_sequences=True)
    assert match.merged.n_activity_sequences == 2 and match.n_compared_residues == 15
    assert match.merged.bit_score == 1400.0 and match.compared_pairs == "A:P1 100.0 B:P2 100.0"


def test_a_family_uses_the_one_sequence_that_covers_most_of_the_site():
    match = match_target(PAIRS, several_sequences=False)
    # Sequence 10 covers 10 residues, sequence 20 only 5 (despite its higher bit score).
    assert match.merged.n_activity_sequences == 1 and match.n_compared_residues == 10
    assert match.compared_pairs == "A:P1 100.0"


def test_one_sequence_on_two_chains_is_one_pair():
    homodimer = [_pair("A", 1, 10, 600.0, 10, "P1"), _pair("B", 1, 10, 600.0, 8, "P1")]
    match = match_target(homodimer, several_sequences=False)
    assert match.n_compared_chains == 2 and match.n_compared_residues == 18
    assert match.merged.bit_score == 600.0  # the pair counts once


def test_nothing_to_compare_is_an_error():
    with pytest.raises(ValueError):
        match_target([], several_sequences=True)
