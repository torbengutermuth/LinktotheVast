"""How a sequence differs from a UniProt entry's: the PDB entry page's UniProt table (D21).

The accessions annotated to a target (ChEMBL, BindingDB, SIFTS; ``ids.public_target_accessions``)
come with UniProt's sequences (``uniprot_staging.sequences``, ``download|load uniprot``).
This module aligns a structure chain's SEQRES sequence or an activity sequence with such a
sequence and lists the differences in UniProt numbering, HGVS-style: ``K103N`` (a
substitution), ``K103del`` / ``K103_L109del`` (UniProt residues missing inside the aligned
region), ``K103_L104insGSG`` (residues between two UniProt positions). Overhangs at either
end (tags, constructs that cover a domain, a polyprotein's other chains) are not
differences; they show as the covered UniProt range.

The alignment is local (Smith-Waterman, BLOSUM62, gap -10/-0.5), like BLAST's: a
construct is placed inside the full-length entry, and a tag in front of a domain stays
outside instead of being aligned as substitutions (with free end gaps, as on the Compare
targets page, both overhangs can't be free at the same end). A difference in the last
residues before an end can therefore be missed. Below :data:`MIN_IDENTITY` the alignment
is not trusted and no differences are listed.

Pure (Biopython only): tested in ``tests/test_uniprot.py``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache

from Bio.Align import PairwiseAligner, substitution_matrices

#: Identity (%) over the aligned residues below which the differences are not listed.
MIN_IDENTITY = 30.0
#: Aligned residues needed at least.
MIN_ALIGNED = 20


@dataclass(frozen=True)
class Difference:
    kind: str  # substitution | deletion | insertion
    reference_start: int  # 1-based UniProt position (insertion: the position before it)
    reference: str  # UniProt residues (insertion: "")
    residues: str  # the sequence's residues (deletion: "")
    position: int | None  # 1-based position in the sequence of its first residue
    reference_next: str = ""  # insertion: the UniProt residue after it

    @property
    def label(self) -> str:
        start, ref = self.reference_start, self.reference
        if self.kind == "substitution":
            return f"{ref}{start}{self.residues}"
        if self.kind == "deletion":
            end = start + len(ref) - 1
            return f"{ref}{start}del" if len(ref) == 1 else f"{ref[0]}{start}_{ref[-1]}{end}del"
        return f"{ref}{start}_{self.reference_next}{start + 1}ins{self.residues}"


@dataclass(frozen=True)
class ReferenceComparison:
    length: int
    reference_length: int
    first: int  # covered UniProt range, 1-based
    last: int
    aligned: int
    identical: int
    differences: tuple[Difference, ...] = ()
    #: 1-based sequence position -> UniProt position, for aligned residues.
    to_reference: dict[int, int] = field(default_factory=dict)

    @property
    def identity(self) -> float:
        return 100 * self.identical / self.aligned if self.aligned else 0.0

    @property
    def reliable(self) -> bool:
        return self.aligned >= MIN_ALIGNED and self.identity >= MIN_IDENTITY

    def in_site(self, positions: set[int]) -> list[Difference]:
        """Differences at the given sequence positions (a binding site's)."""
        return [d for d in self.differences if d.position in positions and d.kind != "deletion"]


@lru_cache(maxsize=1)
def _aligner() -> PairwiseAligner:
    return PairwiseAligner(
        mode="local",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )


def _clean(sequence: str, alphabet: set[str]) -> str:
    return "".join(x if x in alphabet else "X" for x in sequence.upper())


def compare_to_reference(sequence: str, reference: str) -> ReferenceComparison:
    """Differences of ``sequence`` from the UniProt sequence ``reference``."""
    aligner = _aligner()
    alphabet = set(aligner.substitution_matrix.alphabet)
    seq, ref = _clean(sequence, alphabet), _clean(reference, alphabet)
    best = next(iter(aligner.align(ref, seq)), None) if seq and ref else None
    blocks = (
        [
            ((int(r0), int(r1)), (int(s0), int(s1)))
            for (r0, r1), (s0, s1) in zip(*best.aligned, strict=True)
        ]
        if best is not None and best.score > 0
        else []
    )
    if not blocks:
        return ReferenceComparison(len(seq), len(ref), 0, 0, 0, 0)
    differences: list[Difference] = []
    to_reference: dict[int, int] = {}
    identical = aligned = 0
    for k, ((r0, r1), (s0, s1)) in enumerate(blocks):
        for i in range(r1 - r0):
            rp, sp = r0 + i, s0 + i
            to_reference[sp + 1] = rp + 1
            aligned += 1
            if ref[rp] == seq[sp]:
                identical += 1
            else:
                differences.append(Difference("substitution", rp + 1, ref[rp], seq[sp], sp + 1))
        if k + 1 < len(blocks):
            (r2, _), (s2, _) = blocks[k + 1]
            if r2 > r1:  # UniProt residues with nothing opposite
                differences.append(Difference("deletion", r1 + 1, ref[r1:r2], "", None))
            if s2 > s1:  # residues between two UniProt positions
                differences.append(
                    Difference("insertion", r2, ref[r2 - 1], seq[s1:s2], s1 + 1, ref[r2])
                    if r2 > r1
                    else Difference("insertion", r1, ref[r1 - 1], seq[s1:s2], s1 + 1, ref[r1])
                )
    return ReferenceComparison(
        length=len(seq),
        reference_length=len(ref),
        first=blocks[0][0][0] + 1,
        last=blocks[-1][0][1],
        aligned=aligned,
        identical=identical,
        differences=tuple(differences),
        to_reference=to_reference,
    )
