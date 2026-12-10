"""UniProt accessions of PDB chains, from EBI's SIFTS ``pdb_chain_uniprot.tsv.gz`` (D21).

Our PDB downloads carry no UniProt mapping, but SIFTS maps every protein chain it
covers to UniProt, segment by segment: one row per (entry, author chain, accession,
segment), with the segment's SEQRES range (``RES_BEG``/``RES_END``, 1-based), its
author residue numbers (``PDB_BEG``/``PDB_END``, empty if unobserved, with insertion
codes such as ``1H``) and the UniProt range (``SP_BEG``/``SP_END``). A chimera has
several accessions on one chain (2RH1 A: P07550 and T4 lysozyme P00720).

``CHAIN`` is the *author* chain ID (it joins to ``seqres.auth_asym_id``). The file has
CRLF line endings, a comment line with its date and the PDB and UniProt releases it
was made from (``# 2026/12/06 - 23:05 | PDB: 49.26 | UniProt: 2026.04``), then a
header line. SIFTS is updated weekly and has no archive, so a download is newer than
the PDB release it is stored with; chains it doesn't cover yet simply get no row.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import Any

SIFTS_URL = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/pdb_chain_uniprot.tsv.gz"
SIFTS_FILE = "pdb_chain_uniprot.tsv.gz"
HEADER = [
    "PDB",
    "CHAIN",
    "SP_PRIMARY",
    "RES_BEG",
    "RES_END",
    "PDB_BEG",
    "PDB_END",
    "SP_BEG",
    "SP_END",
]


def _open(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8", newline="")


def read_release(path: Path) -> str | None:
    """The comment line's text (date and source releases), or None if there is none."""
    with _open(path) as fh:
        first = fh.readline().strip()
    if not first.startswith("#"):
        return None
    return first.lstrip("#").strip() or None


def parse_row(fields: list[str]) -> dict[str, Any]:
    """One SIFTS row as a ``sifts_chain_uniprot`` record."""
    if len(fields) != len(HEADER):
        raise ValueError(f"expected {len(HEADER)} SIFTS columns, got {len(fields)}: {fields!r}")
    entry, chain, accession, res_beg, res_end, pdb_beg, pdb_end, sp_beg, sp_end = fields
    return {
        "entry_id": entry.upper(),
        "auth_asym_id": chain,
        "accession": accession,
        "res_beg": int(res_beg),
        "res_end": int(res_end),
        "pdb_beg": pdb_beg or None,
        "pdb_end": pdb_end or None,
        "sp_beg": int(sp_beg),
        "sp_end": int(sp_end),
    }


def iter_sifts(path: Path) -> Iterator[dict[str, Any]]:
    """Yield one record per mapped segment; checks the header line."""
    with _open(path) as fh:
        header: list[str] | None = None
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
                if header != HEADER:
                    raise ValueError(f"unexpected SIFTS header: {header!r}")
                continue
            yield parse_row(fields)
