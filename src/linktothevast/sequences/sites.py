"""Compare a ligand's binding site with an activity sequence (pure: no database).

The binding site of a ligand copy is the set of residues RCSB lists within
~5 Å of it (``pdb_staging.ligand_neighbor_residues``), each with its position
in the chain's entity sequence (``target_seq_id``, the 1-based index into the
stored SEQRES sequence). Given the BLAST alignment between that chain's
sequence (the query) and an activity sequence (the subject) -- the pair's chained
HSPs (``sequences/hsp_chain.py``), so a site split by an inserted fusion partner
is compared on both sides of the insertion -- every residue falls into one class
(decided 2026-12-03, decision D4):

- ``identical``: the activity sequence has the same residue there;
- ``substituted``: it has another residue (``X`` counts as a residue like
  any other, so an unknown residue on either side is a substitution);
- ``gap``: the activity sequence has no residue there (a gap in the alignment);
- ``unaligned``: the residue lies outside the alignment, or has no position.

Substitutions and gaps are binding-site mutations. Unaligned residues are
counted separately, because nothing is known about the other side there.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

from linktothevast.sequences.btop import GAP, columns


@dataclass(frozen=True)
class SiteResidue:
    """A binding-site residue: position in the structure sequence, PDB numbering, CCD code."""

    position: int | None
    auth_seq_id: int | None = None
    comp_id: str | None = None


@dataclass
class SiteComparison:
    """Counts over the binding-site residues of one or more chains."""

    n_residues: int = 0
    n_identical: int = 0
    n_substituted: int = 0
    n_gaps: int = 0
    n_unaligned: int = 0
    #: ``chain:<structure residue><PDB number><activity residue or ->``.
    mutations: list[str] = field(default_factory=list)

    @property
    def has_mutation(self) -> bool:
        return bool(self.n_substituted or self.n_gaps)

    def add(self, other: SiteComparison) -> None:
        self.n_residues += other.n_residues
        self.n_identical += other.n_identical
        self.n_substituted += other.n_substituted
        self.n_gaps += other.n_gaps
        self.n_unaligned += other.n_unaligned
        self.mutations.extend(other.mutations)


#: One HSP: BLAST's ``btop`` with its ``qstart`` (structure) and ``sstart`` (activity).
Alignment = tuple[str, int, int]


def compare_site(
    alignments: Sequence[Alignment],
    residues: Iterable[SiteResidue],
    *,
    chain: str = "",
) -> SiteComparison:
    """Classify each binding-site residue through the alignments (module docstring).

    ``alignments`` are the pair's chained HSPs, best first; where two overlap, the
    earlier one decides. ``chain`` (author chain ID) prefixes the mutation labels.
    """
    aligned = {}
    for btop, structure_start, activity_start in alignments:
        for column in columns(btop, structure_start, activity_start):
            if column.query_position is not None:
                aligned.setdefault(column.query_position, column)
    result = SiteComparison()
    for residue in residues:
        result.n_residues += 1
        column = aligned.get(residue.position) if residue.position is not None else None
        if column is None:
            result.n_unaligned += 1
            continue
        if column.is_identity:
            result.n_identical += 1
            continue
        number = residue.auth_seq_id if residue.auth_seq_id is not None else residue.position
        if column.subject_position is None or column.subject_residue == GAP:
            result.n_gaps += 1
            result.mutations.append(f"{chain}:{column.query_residue}{number}-")
        else:
            result.n_substituted += 1
            result.mutations.append(
                f"{chain}:{column.query_residue}{number}{column.subject_residue}"
            )
    return result


def residues_from_arrays(
    positions: Sequence[int | None] | None,
    auth_seq_ids: Sequence[int | None] | None,
    comp_ids: Sequence[str | None] | None,
) -> list[SiteResidue]:
    """Residues from the parallel arrays the SQL side aggregates per chain."""
    if not positions:
        return []
    auth_seq_ids = auth_seq_ids or [None] * len(positions)
    comp_ids = comp_ids or [None] * len(positions)
    return [SiteResidue(p, a, c) for p, a, c in zip(positions, auth_seq_ids, comp_ids, strict=True)]
