"""Merge the sequence pairs behind one link into one identity and score (pure: no database).

A ligand copy can touch several chains, and each chain is compared with its
best linked sequence of the activity's target (``linking/entry_links.py``). For
a complex target that gives several *different* sequence pairs, e.g. the α and
β subunits of farnesyltransferase. Decided 2026-12-03 (D4): the link reports
them as if the matched sequences were merged into one, so that a link through
several sequences can be told from one through a single sequence:

- ``identity``: Σ identical residues / Σ alignment length, over the best
  alignments of the distinct pairs (longer chains weigh more);
- ``bit_score``: Σ bit scores (bit scores of independent alignments add up);
- ``shorter_coverage``: Σ covered residues / Σ length, of the shorter
  sequence of each pair;
- ``evalue``: the weakest (largest) E-value of the pairs; a combined E-value
  would not mean anything;
- the number of distinct structure and activity sequences used.

Pairs are counted once even if several chains carry them (homodimers), so a
homodimer is one sequence pair, not two. The strongest single pair (by bit
score) is kept as ``best``, so a weak subunit hidden in a merged identity can
still be seen.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass


@dataclass(frozen=True)
class PairMatch:
    """The best alignment of one (structure sequence, activity sequence) pair."""

    structure_sequence_id: int
    activity_sequence_id: int
    identity: float
    n_identical: int
    alignment_length: int
    bit_score: float
    evalue: float
    #: Percent of the shorter sequence covered by the alignment.
    shorter_coverage: float
    shorter_length: int


@dataclass(frozen=True)
class MergedMatch:
    identity: float
    bit_score: float
    evalue: float
    shorter_coverage: float
    best: PairMatch
    n_structure_sequences: int
    n_activity_sequences: int


def merge_matches(pairs: Iterable[PairMatch]) -> MergedMatch:
    """Merge the distinct pairs of ``pairs`` (module docstring)."""
    distinct: dict[tuple[int, int], PairMatch] = {}
    for pair in pairs:
        distinct.setdefault((pair.structure_sequence_id, pair.activity_sequence_id), pair)
    if not distinct:
        raise ValueError("No sequence pairs to merge")
    values = list(distinct.values())
    aligned = sum(p.alignment_length for p in values)
    lengths = sum(p.shorter_length for p in values)
    return MergedMatch(
        identity=round(100.0 * sum(p.n_identical for p in values) / aligned, 3) if aligned else 0.0,
        bit_score=sum(p.bit_score for p in values),
        evalue=max(p.evalue for p in values),
        shorter_coverage=round(
            sum(p.shorter_coverage * p.shorter_length for p in values) / lengths, 3
        )
        if lengths
        else 0.0,
        best=max(values, key=lambda p: (p.bit_score, p.identity, -p.activity_sequence_id)),
        n_structure_sequences=len({p.structure_sequence_id for p in values}),
        n_activity_sequences=len({p.activity_sequence_id for p in values}),
    )
