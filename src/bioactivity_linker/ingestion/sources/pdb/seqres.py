"""SEQRES sequences of all PDB chains, from wwPDB's ``pdb_seqres.txt.gz``.

Each FASTA header has the form ``>101m_A mol:protein length:154  MYOGLOBIN``:
the lower-case entry ID and the author chain ID, the molecule type, the
sequence length, and the entity description.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import Any

SEQRES_URL = "https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz"
SEQRES_FILE = "pdb_seqres.txt.gz"


def parse_header(header: str) -> dict[str, Any]:
    """Split a ``pdb_seqres`` FASTA header (without ``>``) into its fields."""
    ident, _, rest = header.partition(" mol:")
    if not rest:
        raise ValueError(f"unexpected pdb_seqres header: {header!r}")
    entry_id, sep, chain = ident.rpartition("_")
    if not sep:
        raise ValueError(f"unexpected pdb_seqres identifier: {ident!r}")
    mol_type, _, rest = rest.partition(" length:")
    length, _, description = rest.partition(" ")
    return {
        "entry_id": entry_id.upper(),
        "auth_asym_id": chain,
        "mol_type": mol_type,
        "length": int(length),
        "description": description.strip() or None,
    }


def iter_seqres(path: Path) -> Iterator[dict[str, Any]]:
    """Yield one record per chain, with its sequence."""
    opener = gzip.open if path.suffix == ".gz" else open
    record: dict[str, Any] | None = None
    chunks: list[str] = []
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if record is not None:
                    yield {**record, "sequence": "".join(chunks)}
                record, chunks = parse_header(line[1:]), []
            elif line:
                chunks.append(line.strip())
    if record is not None:
        yield {**record, "sequence": "".join(chunks)}
