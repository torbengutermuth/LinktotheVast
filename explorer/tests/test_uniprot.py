"""Differences from a UniProt sequence, in UniProt numbering (uniprot.py)."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from uniprot import compare_to_reference  # noqa: E402

REF = (
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQT"
    "LGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPF"
    "LPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWUAAA"
)


def test_identical_construct_inside_the_entry():
    construct = "PPPP" + REF[20:120]  # a tag (no similarity there) + a domain
    c = compare_to_reference(construct, REF)
    assert (c.first, c.last) == (21, 120) and c.identity == 100.0 and not c.differences
    assert c.to_reference[5] == 21  # first domain residue after the 4-residue tag


def test_substitution_deletion_insertion_in_uniprot_numbering():
    seq = REF[:50] + "W" + REF[51:80] + REF[83:120] + REF[120:121] + "GSG" + REF[121:]
    c = compare_to_reference(seq, REF)
    labels = [d.label for d in c.differences]
    assert f"{REF[50]}51W" in labels
    assert f"{REF[80]}81_{REF[82]}83del" in labels
    assert f"{REF[120]}121_{REF[121]}122insGSG" in labels
    assert c.reliable and (c.first, c.last) == (1, len(REF))


def test_binding_site_differences_by_sequence_position():
    seq = "AAAA" + REF[:30].replace(REF[9], "W", 1)  # position 10 of REF -> 14 of seq
    c = compare_to_reference(seq, REF)
    [d] = c.differences
    assert d.position == 14 and d.reference_start == 10
    assert c.in_site({14}) == [d] and c.in_site({15}) == []


def test_unrelated_sequences_are_not_trusted():
    c = compare_to_reference("WWWWWWWWWWWWWWWWWWWWWWWWWWWWWW", REF)
    assert not c.reliable


def test_nothing_in_common():
    c = compare_to_reference("PPPPPPPP", "WWWWWWWW")
    assert c.aligned == 0 and not c.reliable and not c.differences
