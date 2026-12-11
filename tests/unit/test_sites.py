"""Binding-site comparison through a BLAST alignment (D4, 2026-12-03)."""

from linktothevast.sequences.sites import (
    SiteComparison,
    SiteResidue,
    compare_site,
    residues_from_arrays,
)

# Query (structure) 1-10 against subject (activity) 1-9: position 4 is T in the
# structure and I in the activity sequence, position 7 has no partner (gap).
BTOP = "3TI2K-3"


def test_identical_substituted_gap_and_unaligned():
    residues = [
        SiteResidue(2, 102, "ALA"),  # identical
        SiteResidue(4, 315, "THR"),  # T -> I
        SiteResidue(7, 318, "LYS"),  # gap in the activity sequence
        SiteResidue(12, 400, "GLY"),  # beyond the alignment
        SiteResidue(None, 401, "GLY"),  # no position in the sequence
    ]
    result = compare_site([(BTOP, 1, 1)], residues, chain="A")
    assert (result.n_residues, result.n_identical, result.n_substituted) == (5, 1, 1)
    assert (result.n_gaps, result.n_unaligned) == (1, 2)
    assert result.mutations == ["A:T315I", "A:K318-"]
    assert result.has_mutation


def test_alignment_starts_shift_the_positions():
    # The alignment starts at query 5 / subject 20: query 5 + 3 = 8 is the T -> I.
    result = compare_site([(BTOP, 5, 20)], [SiteResidue(8, None, "THR"), SiteResidue(4)])
    assert result.mutations == [":T8I"] and result.n_unaligned == 1


def test_unknown_residue_counts_as_a_substitution():
    result = compare_site([("2XA2", 1, 1)], [SiteResidue(3, 3, "UNK")], chain="B")
    assert result.n_substituted == 1 and result.mutations == ["B:X3A"]


def test_identical_site_has_no_mutation_and_chains_add_up():
    total = SiteComparison()
    total.add(compare_site([("10", 1, 1)], [SiteResidue(1), SiteResidue(10)], chain="A"))
    total.add(compare_site([(BTOP, 1, 1)], [SiteResidue(4, 315)], chain="B"))
    assert (total.n_residues, total.n_identical, total.mutations) == (3, 2, ["B:T315I"])
    assert not compare_site([("10", 1, 1)], [SiteResidue(5)]).has_mutation


def test_a_site_split_by_an_insertion_is_compared_on_both_sides():
    # Structure 1-5 aligns to activity 1-5, structure 16-20 (after a 10-residue insert)
    # to activity 6-10 with one substitution at structure 18 (activity 8).
    alignments = [("5", 1, 1), ("2KR2", 16, 6)]
    residues = [SiteResidue(3), SiteResidue(10), SiteResidue(17), SiteResidue(18)]
    result = compare_site(alignments, residues, chain="A")
    assert (result.n_identical, result.n_substituted, result.n_unaligned) == (2, 1, 1)
    assert result.mutations == ["A:K18R"]
    # The best HSP decides where two overlap.
    assert compare_site([("5", 1, 1), ("KR4", 1, 1)], [SiteResidue(1)]).n_identical == 1


def test_residues_from_sql_arrays():
    assert residues_from_arrays(None, None, None) == []
    assert residues_from_arrays([93], [315], ["THR"]) == [SiteResidue(93, 315, "THR")]
