"""Which residues of a PDB chain differ from an activity target's sequence: the 3D view's colours.

``link entries`` compares a ligand copy's binding site with the activity target through the
chained BLAST HSPs (D3 amendment, 2026-12-11) of each touched chain's sequence with a target
sequence, and stores only counts and labels (``entry_link_details.n_site_*``,
``site_mutations``). The viewer needs every residue, so this module repeats that
classification (``linktothevast``'s ``sequences/btop.py`` and ``sequences/sites.py``, D4)
for a whole chain, from the same stored alignments (``derived.sequence_alignments`` with
``is_chained``: ``btop``, ``structure_start``, ``activity_start``; best first, the earlier
one wins where two overlap). Positions are 1-based indices into the chain's SEQRES
sequence, which are the mmCIF ``label_seq_id`` that Mol* selects by.

- ``identical``: the activity sequence has the same residue there;
- ``substituted``: it has another one;
- ``missing``: it has no residue there (a gap in the alignment; ``gap`` in D4);
- ``unaligned``: outside the alignment, so nothing is known about the target there.

A binding-site residue on a chain without a linked sequence of the target is
``not compared``. Insertions (target residues aligned to a gap in the chain) have no
place in the structure; they are only counted.

Pure: tested in ``tests/test_residues.py``.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

GAP = "-"
IDENTICAL, SUBSTITUTED, MISSING, UNALIGNED, NOT_COMPARED = (
    "identical",
    "substituted",
    "missing",
    "unaligned",
    "not compared",
)
#: Order of the classes in tables and legends: differences first.
CLASSES = (SUBSTITUTED, MISSING, UNALIGNED, NOT_COMPARED, IDENTICAL)


@dataclass(frozen=True)
class Residue:
    """One position of the structure sequence and what the target has there."""

    position: int
    structure_residue: str
    cls: str
    activity_position: int | None = None
    activity_residue: str | None = None


@dataclass(frozen=True)
class ChainComparison:
    residues: tuple[Residue, ...]
    n_insertions: int

    def counts(self) -> dict[str, int]:
        out = dict.fromkeys((SUBSTITUTED, MISSING, UNALIGNED, IDENTICAL), 0)
        for r in self.residues:
            out[r.cls] += 1
        return out

    def by_position(self) -> dict[int, Residue]:
        return {r.position: r for r in self.residues}


def _tokens(btop: str) -> Iterator[int | tuple[str, str]]:
    """BLAST ``btop``: digit runs are identical columns, other pairs one column each."""
    index, length = 0, len(btop)
    while index < length:
        if btop[index].isdigit():
            start = index
            while index < length and btop[index].isdigit():
                index += 1
            yield int(btop[start:index])
            continue
        if index + 1 >= length:
            raise ValueError(f"truncated btop: {btop!r}")
        yield btop[index], btop[index + 1]
        index += 2


def compare_chain(
    structure_sequence: str, btop: str, structure_start: int, activity_start: int
) -> ChainComparison:
    """Classify every position of ``structure_sequence`` through one alignment (module doc)."""
    return compare_chain_hsps(structure_sequence, [(btop, structure_start, activity_start)])


def compare_chain_hsps(
    structure_sequence: str, alignments: Iterable[tuple[str, int, int]]
) -> ChainComparison:
    """Classify every position through chained HSPs ``(btop, structure start, activity
    start)``, best first; where two overlap, the earlier one decides (module doc)."""
    classified: dict[int, Residue] = {}
    insertions = 0
    for btop, structure_start, activity_start in alignments:
        hsp, n_inserted = _classify(structure_sequence, btop, structure_start, activity_start)
        insertions += n_inserted
        for position, residue in hsp.items():
            classified.setdefault(position, residue)
    residues = tuple(
        classified.get(p) or Residue(p, structure_sequence[p - 1], UNALIGNED)
        for p in range(1, len(structure_sequence) + 1)
    )
    return ChainComparison(residues, insertions)


def _classify(
    structure_sequence: str, btop: str, structure_start: int, activity_start: int
) -> tuple[dict[int, Residue], int]:
    classified: dict[int, Residue] = {}
    insertions = 0
    q, s = structure_start, activity_start
    for token in _tokens(btop):
        if isinstance(token, int):
            for _ in range(token):
                residue = structure_sequence[q - 1] if q <= len(structure_sequence) else "?"
                classified[q] = Residue(q, residue, IDENTICAL, s, residue)
                q += 1
                s += 1
            continue
        query, subject = token
        if query == GAP and subject == GAP:
            raise ValueError(f"btop column with two gaps: {btop!r}")
        if query == GAP:
            insertions += 1
            s += 1
        elif subject == GAP:
            classified[q] = Residue(q, query, MISSING)
            q += 1
        else:
            classified[q] = Residue(q, query, SUBSTITUTED, s, subject)
            q += 1
            s += 1
    return classified, insertions


def ranges(residues: Iterable[Residue], classes: Iterable[str]) -> list[tuple[str, int, int]]:
    """Consecutive positions of the same class as ``(class, first, last)``, for ``classes``."""
    wanted = set(classes)
    out: list[tuple[str, int, int]] = []
    for r in sorted(residues, key=lambda r: r.position):
        if r.cls not in wanted:
            continue
        if out and out[-1][0] == r.cls and out[-1][2] == r.position - 1:
            out[-1] = (r.cls, out[-1][1], r.position)
        else:
            out.append((r.cls, r.position, r.position))
    return out


@dataclass(frozen=True)
class SiteResidue:
    """A binding-site residue (``pdb_staging.ligand_neighbor_residues``) and its class."""

    label_asym_id: str
    auth_asym_id: str | None
    position: int | None
    auth_seq_id: int | None
    comp_id: str | None
    distance: float | None
    cls: str
    activity_residue: str | None = None
    activity_position: int | None = None

    @property
    def label(self) -> str:
        number = self.auth_seq_id if self.auth_seq_id is not None else self.position
        change = ""
        if self.cls == SUBSTITUTED:
            change = f" → {self.activity_residue}{self.activity_position}"
        elif self.cls == MISSING:
            change = " → none"
        return f"{self.auth_asym_id or self.label_asym_id}:{self.comp_id or '?'}{number}{change}"


def classify_site(
    rows: Iterable[tuple[str, str | None, int | None, int | None, str | None, float | None]],
    chains: dict[str, ChainComparison],
) -> list[SiteResidue]:
    """Binding-site rows ``(label_asym_id, auth_asym_id, position, auth_seq_id, comp_id,
    distance)`` with the class of their position in the compared chain (by label chain)."""
    out = []
    for asym, auth, position, auth_seq, comp, distance in rows:
        comparison = chains.get(asym)
        residue = comparison.by_position().get(position) if comparison and position else None
        if comparison is None:
            cls = NOT_COMPARED
        elif residue is None:
            cls = UNALIGNED
        else:
            cls = residue.cls
        out.append(
            SiteResidue(
                asym,
                auth,
                position,
                auth_seq,
                comp,
                distance,
                cls,
                residue.activity_residue if residue else None,
                residue.activity_position if residue else None,
            )
        )
    return sorted(out, key=lambda r: (CLASSES.index(r.cls), r.label_asym_id, r.position or 0))
