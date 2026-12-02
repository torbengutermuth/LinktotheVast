"""Expand BLAST's trace-back operations (``btop``) into residue positions.

``btop`` is BLAST's compact alignment description: a run of digits is that many
aligned, identical positions, and every other pair of characters is one
non-identical column, query character first, with ``-`` for a gap. Together
with the alignment's start positions it gives the full residue-by-residue
alignment without storing the aligned strings.

This is what the binding-site comparison needs (see
``docs/next-blast-matching.md``): a residue of a PDB chain that is close to a
ligand is known by its position in the SEQRES sequence
(``pdb_staging.ligand_neighbor_residues.target_seq_id``), and
:func:`position_map` says which position of the activity (ChEMBL) sequence it
is aligned to, or that it is aligned to a gap or lies outside the alignment.

Pure, and independent of the database: unit testable without BLAST+.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

GAP = "-"


@dataclass(frozen=True)
class Column:
    """One column of an alignment.

    ``query_residue``/``subject_residue`` are ``None`` in an identity run,
    which ``btop`` records as a count without naming the residues; read them
    from the sequence if they are needed. A position is ``None`` where the
    other sequence is aligned to a gap.
    """

    query_position: int | None
    subject_position: int | None
    query_residue: str | None
    subject_residue: str | None
    is_identity: bool


def tokens(btop: str) -> Iterator[int | tuple[str, str]]:
    """Split ``btop`` into identity run lengths and non-identical character pairs."""
    index = 0
    length = len(btop)
    while index < length:
        if btop[index].isdigit():
            start = index
            while index < length and btop[index].isdigit():
                index += 1
            yield int(btop[start:index])
            continue
        if index + 1 >= length:
            raise ValueError(f"Truncated btop string: {btop!r}")
        yield btop[index], btop[index + 1]
        index += 2


def columns(btop: str, query_start: int, subject_start: int) -> Iterator[Column]:
    """The alignment's columns, with 1-based positions in both sequences.

    ``query_start`` and ``subject_start`` are BLAST's ``qstart`` and ``sstart``
    of the same HSP.
    """
    query_position, subject_position = query_start, subject_start
    for token in tokens(btop):
        if isinstance(token, int):
            for _ in range(token):
                yield Column(query_position, subject_position, None, None, True)
                query_position += 1
                subject_position += 1
            continue
        query_residue, subject_residue = token
        if query_residue == GAP and subject_residue == GAP:
            raise ValueError(f"btop column with two gaps: {btop!r}")
        yield Column(
            None if query_residue == GAP else query_position,
            None if subject_residue == GAP else subject_position,
            query_residue,
            subject_residue,
            False,
        )
        if query_residue != GAP:
            query_position += 1
        if subject_residue != GAP:
            subject_position += 1


def position_map(btop: str, query_start: int, subject_start: int) -> dict[int, int | None]:
    """Query position → subject position (``None`` where it is aligned to a gap).

    Positions outside the alignment are simply absent from the mapping.
    """
    return {
        column.query_position: column.subject_position
        for column in columns(btop, query_start, subject_start)
        if column.query_position is not None
    }


def substitutions(btop: str, query_start: int, subject_start: int) -> Iterator[Column]:
    """The columns where both sequences have a residue and the residues differ."""
    for column in columns(btop, query_start, subject_start):
        if not column.is_identity and column.query_residue != GAP and column.subject_residue != GAP:
            yield column
