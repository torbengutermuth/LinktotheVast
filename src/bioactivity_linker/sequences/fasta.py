"""FASTA export for BLAST (pure: no database, no subprocess).

Sequences are written under their MD5 (``core.*_sequences.sequence_md5``), not
under the generated key: a rebuild of ``core`` renumbers the sequences, but the
MD5 of a sequence never changes, so BLAST results stay valid across rebuilds
and only have to be mapped to the new keys again (see
:mod:`bioactivity_linker.sequences.search`).

Decision D3: sequences shorter than :data:`MIN_SEQUENCE_LENGTH` residues are
not searched. BLAST's protein alphabet also has no place for the characters
that occasionally appear in SEQRES records, so anything outside ``A``-``Z`` is
written as ``X`` (unknown residue), which BLAST scores as a mismatch.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterable, Iterator
from pathlib import Path

#: Shortest sequence that is searched at all (decision D3).
MIN_SEQUENCE_LENGTH = 30
#: Residues per line in the written FASTA files.
LINE_WIDTH = 60

_NOT_A_RESIDUE = re.compile(r"[^A-Z]")


def clean_sequence(sequence: str) -> str:
    """``sequence`` uppercased, with every non-letter replaced by ``X``."""
    return _NOT_A_RESIDUE.sub("X", sequence.strip().upper())


def wrap(sequence: str, width: int = LINE_WIDTH) -> Iterator[str]:
    for start in range(0, len(sequence), width):
        yield sequence[start : start + width]


def fasta_record(name: str, sequence: str, *, width: int = LINE_WIDTH) -> str:
    """One FASTA record, ``>name`` plus the wrapped, cleaned sequence."""
    lines = "\n".join(wrap(clean_sequence(sequence), width))
    return f">{name}\n{lines}\n"


def write_fasta(path: Path, records: Iterable[tuple[str, str]], *, width: int = LINE_WIDTH) -> int:
    """Write ``(name, sequence)`` records to ``path``; returns how many were written.

    Written to ``<path>.part`` and renamed, so an interrupted run never leaves a
    FASTA file that looks finished (the invariant the downloaders follow).
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    count = 0
    with tmp.open("w", encoding="ascii") as handle:
        for name, sequence in records:
            handle.write(fasta_record(name, sequence, width=width))
            count += 1
    os.replace(tmp, path)
    return count
