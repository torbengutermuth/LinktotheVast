"""Merge the HSPs of one sequence pair into one alignment (pure: no database).

BLAST reports a construct whose protein is interrupted, or joined from two segments, as
several HSPs: a GPCR with T4 lysozyme or β-lactamase inserted into a loop aligns to the
receptor before and after the insertion; an S1S2 glutamate-receptor domain, two pieces of
the receptor joined by a Gly-Thr linker, aligns to both pieces. The best HSP alone then
covers too little of the shorter sequence for the rule of D3 (9RX1: 64.5 % of the 6H7O
β1 construct, `docs/cases.md` case 22), although together the HSPs cover it at high
identity. Decided by the owner on 2026-12-11 (D3, amendment): identity and coverage are
taken over the *chain* of HSPs.

The chain starts with the best HSP (by bit score) and takes the others, best first, if
each

- has at least :data:`MIN_HSP_IDENTITY` identity (the storage threshold, so a weak
  paralogous hit, e.g. a pseudokinase against a kinase domain, is never chained), and
- is **collinear** with every HSP already chained: in the same order on both sequences,
  overlapping by at most :data:`MAX_OVERLAP` residues on either, and not contained in
  one. A repeat domain that aligns twice to the same stretch is therefore not chained.

Merged values: identity = identical / aligned columns, where a column whose structure or
activity position a better HSP already aligned is not counted again (BLAST often extends
an HSP a little into the inserted partner, so neighbouring HSPs overlap; this needs the
``btop``); coverage = the union of the spans over the sequence length; bit score = Σ
(independent alignments add up); E-value = the best HSP's. A single HSP merges to itself.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from linktothevast.sequences.btop import columns
from linktothevast.sequences.rules import STORE_MIN_IDENTITY

#: Residues two chained HSPs may share on either sequence. BLAST extends an HSP into the
#: inserted partner while the score holds: 31 residues for the A2a-BRIL fusions (4EIY) and
#: for 6OHR (PLD1 with a deleted loop) against rat PLD1. On the full data, 10 links 4 more pairs
#: than the best HSP alone would, 30 links 406, 50 links 843, 75 links 852 (2026-12-11).
MAX_OVERLAP = 50
#: Identity (%) an HSP needs to join a chain.
MIN_HSP_IDENTITY = STORE_MIN_IDENTITY


@dataclass(frozen=True)
class Hsp:
    """One BLAST HSP of a (structure sequence, activity sequence) pair."""

    hit_id: int
    identity: float
    n_identical: int
    alignment_length: int
    n_mismatches: int
    n_gaps: int
    structure_start: int
    structure_end: int
    activity_start: int
    activity_end: int
    structure_length: int
    activity_length: int
    evalue: float
    bit_score: float
    #: BLAST's trace-back; with it, overlapping columns are counted once (see merge_chain).
    btop: str | None = None


@dataclass(frozen=True)
class ChainedMatch:
    """The merged numbers of a chain of HSPs (module docstring)."""

    hit_ids: tuple[int, ...]
    identity: float
    n_identical: int
    alignment_length: int
    n_mismatches: int
    n_gaps: int
    structure_coverage: float
    activity_coverage: float
    shorter_coverage: float
    evalue: float
    bit_score: float
    #: The best HSP's own identity and shorter-sequence coverage.
    best_hsp_identity: float
    best_hsp_shorter_coverage: float

    @property
    def n_chained(self) -> int:
        return len(self.hit_ids)


def _rank(hsp: Hsp) -> tuple:
    return (-hsp.bit_score, hsp.evalue, hsp.structure_start, hsp.activity_start, hsp.hit_id)


def collinear(a: Hsp, b: Hsp, max_overlap: int = MAX_OVERLAP) -> bool:
    """``a`` and ``b`` follow each other in the same order on both sequences."""
    a_span, b_span = (a.structure_start, a.structure_end), (b.structure_start, b.structure_end)
    first, second = (a, b) if a_span <= b_span else (b, a)
    return (
        second.structure_end > first.structure_end
        and second.activity_start > first.activity_start
        and second.activity_end > first.activity_end
        and first.structure_end - second.structure_start + 1 <= max_overlap
        and first.activity_end - second.activity_start + 1 <= max_overlap
    )


def chain_hsps(
    hsps: Iterable[Hsp],
    *,
    max_overlap: int = MAX_OVERLAP,
    min_identity: float = MIN_HSP_IDENTITY,
) -> list[Hsp]:
    """The chained HSPs of one pair, best first (module docstring)."""
    ranked = sorted(hsps, key=_rank)
    if not ranked:
        raise ValueError("No HSPs to chain")
    chain = [ranked[0]]
    for hsp in ranked[1:]:
        if hsp.identity >= min_identity and all(
            collinear(hsp, other, max_overlap) for other in chain
        ):
            chain.append(hsp)
    return chain


def _covered(spans: Iterable[tuple[int, int]]) -> int:
    """Residues covered by the union of inclusive ``(start, end)`` spans."""
    total, last_end = 0, 0
    for start, end in sorted(spans):
        if end <= last_end:
            continue
        total += end - max(start, last_end + 1) + 1
        last_end = end
    return total


def _column_counts(chain: Sequence[Hsp]) -> tuple[int, int, int, int]:
    """(identical, aligned, mismatched, gap) columns over the chain, best HSP first; a
    column whose structure or activity position an earlier HSP already aligned is skipped,
    so the overlap of two HSPs (BLAST often extends one a little into an inserted partner)
    counts once."""
    seen_structure: set[int] = set()
    seen_activity: set[int] = set()
    n_identical = n_aligned = n_mismatches = n_gaps = 0
    for hsp in chain:
        assert hsp.btop is not None
        for column in columns(hsp.btop, hsp.structure_start, hsp.activity_start):
            q, s = column.query_position, column.subject_position
            if (q is not None and q in seen_structure) or (s is not None and s in seen_activity):
                continue
            n_aligned += 1
            if column.is_identity:
                n_identical += 1
            elif q is None or s is None:
                n_gaps += 1
            else:
                n_mismatches += 1
            if q is not None:
                seen_structure.add(q)
            if s is not None:
                seen_activity.add(s)
    return n_identical, n_aligned, n_mismatches, n_gaps


def merge_chain(chain: Sequence[Hsp]) -> ChainedMatch:
    """Merge chained HSPs (the first is the best) into one match."""
    if not chain:
        raise ValueError("No HSPs to merge")
    best = chain[0]
    structure_length, activity_length = best.structure_length, best.activity_length
    if len(chain) > 1 and all(h.btop is not None for h in chain):
        n_identical, alignment_length, n_mismatches, n_gaps = _column_counts(chain)
    else:
        n_identical = sum(h.n_identical for h in chain)
        alignment_length = sum(h.alignment_length for h in chain)
        n_mismatches = sum(h.n_mismatches for h in chain)
        n_gaps = sum(h.n_gaps for h in chain)
    structure_coverage = (
        100.0 * _covered((h.structure_start, h.structure_end) for h in chain) / structure_length
    )
    activity_coverage = (
        100.0 * _covered((h.activity_start, h.activity_end) for h in chain) / activity_length
    )
    shorter_is_structure = structure_length <= activity_length

    def shorter(h: Hsp) -> float:
        if shorter_is_structure:
            return 100.0 * (h.structure_end - h.structure_start + 1) / structure_length
        return 100.0 * (h.activity_end - h.activity_start + 1) / activity_length

    return ChainedMatch(
        hit_ids=tuple(h.hit_id for h in chain),
        identity=round(100.0 * n_identical / alignment_length, 3) if alignment_length else 0.0,
        n_identical=n_identical,
        alignment_length=alignment_length,
        n_mismatches=n_mismatches,
        n_gaps=n_gaps,
        structure_coverage=round(structure_coverage, 3),
        activity_coverage=round(activity_coverage, 3),
        shorter_coverage=round(
            structure_coverage if shorter_is_structure else activity_coverage, 3
        ),
        evalue=best.evalue,
        bit_score=sum(h.bit_score for h in chain),
        best_hsp_identity=round(best.identity, 3),
        best_hsp_shorter_coverage=round(shorter(best), 3),
    )
