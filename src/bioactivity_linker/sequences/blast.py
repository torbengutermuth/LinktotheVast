"""Command lines and output format for BLAST+ (pure: no database).

BLAST+ is an external program (``blastp``, ``makeblastdb``); it is not
installed by ``uv``. Everything here only builds command lines and describes
the tabular output, so it can be unit tested without BLAST+ being present;
:mod:`bioactivity_linker.sequences.search` runs the commands.

The output format matters for two reasons:

- It is written so that it can be fed into PostgreSQL's ``COPY ... FROM
  STDIN`` unchanged: tabular format 6 is tab separated, has no quoting, and
  none of its fields can contain a tab or a backslash. Loading therefore does
  not parse the hits in Python (:data:`OUTFMT_COLUMNS` is the column list of
  the staging table).
- ``btop`` is BLAST's compact trace-back; with the alignment start positions it
  describes the alignment residue by residue, which is what the later
  binding-site comparison needs (:mod:`bioactivity_linker.sequences.btop`).
  Without it the alignments would have to be computed again.
"""

from __future__ import annotations

import json
import re
import subprocess
from collections.abc import Callable
from dataclasses import asdict, dataclass
from hashlib import md5
from pathlib import Path
from typing import Any

#: Tabular fields of ``-outfmt 6``, in order. ``q`` is the query (a structure
#: sequence), ``s`` the subject (an activity sequence).
OUTFMT_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "gaps",
    "qstart",
    "qend",
    "sstart",
    "send",
    "qlen",
    "slen",
    "nident",
    "evalue",
    "bitscore",
    "score",
    "btop",
)
OUTFMT = "6 " + " ".join(OUTFMT_FIELDS)

#: Columns of the staging table the hit files are copied into, in the same order.
OUTFMT_COLUMNS = (
    "structure_md5",
    "activity_md5",
    "identity",
    "alignment_length",
    "n_mismatches",
    "n_gap_opens",
    "n_gaps",
    "structure_start",
    "structure_end",
    "activity_start",
    "activity_end",
    "structure_length",
    "activity_length",
    "n_identical",
    "evalue",
    "bit_score",
    "score",
    "btop",
)

PROGRAM = "blastp"
MAKEBLASTDB = "makeblastdb"
#: BLAST database version 5 (the current default), stated so runs stay comparable.
DB_VERSION = 5


class BlastNotInstalledError(RuntimeError):
    """``blastp`` or ``makeblastdb`` is not on the PATH."""


@dataclass(frozen=True)
class BlastParams:
    """Everything that changes which hits ``blastp`` reports.

    Recorded with every run and part of the cache fingerprint
    (:meth:`fingerprint`), so a run with other parameters never reuses the hits
    of an earlier one. ``threads`` is deliberately *not* part of it: it changes
    the runtime, not the result.

    ``dbsize`` is fixed instead of taken from the database, because the E-value
    of a hit depends on the size of the searched database. With the real size,
    the same alignment would get a different E-value from a sample build
    (decision D14) than from a full one, and the threshold of D3 would mean
    something slightly different in each run.
    """

    evalue: float = 1e-5
    #: Subjects kept per query. BLAST applies this during the search, so a
    #: value that is too small silently drops hits; it is set well above the
    #: number of activity sequences that can realistically pass D3.
    max_target_seqs: int = 5000
    #: Alignments kept per sequence pair (repeats and multi-domain chains).
    max_hsps: int = 10
    matrix: str = "BLOSUM62"
    comp_based_stats: str = "2"
    #: Effective database size in letters, fixed so E-values are comparable.
    dbsize: int = 1_000_000_000
    threads: int = 4

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)

    def fingerprint_source(self) -> dict[str, Any]:
        values = self.as_dict()
        values.pop("threads")
        return values

    def options(self) -> list[str]:
        return [
            "-evalue",
            repr(self.evalue),
            "-max_target_seqs",
            str(self.max_target_seqs),
            "-max_hsps",
            str(self.max_hsps),
            "-matrix",
            self.matrix,
            "-comp_based_stats",
            self.comp_based_stats,
            "-dbsize",
            str(self.dbsize),
            "-num_threads",
            str(self.threads),
        ]


def fingerprint(
    *, params: BlastParams, version: str, structure_set: str, activity_set: str, extra: Any = None
) -> str:
    """Hex digest identifying one search: parameters, BLAST+ version, both sequence sets.

    The hit files are cached under this digest, so results are only reused when
    everything that could change them is unchanged.
    """
    source = {
        "params": params.fingerprint_source(),
        "version": version,
        "structure_set": structure_set,
        "activity_set": activity_set,
        "extra": extra,
    }
    return md5(json.dumps(source, sort_keys=True).encode()).hexdigest()


_VERSION = re.compile(r"(\d+\.\d+\.\d+\+?)")


def blast_version(
    *,
    program: str = PROGRAM,
    run: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
) -> str:
    """``blastp -version``, as a bare version string (``2.16.0+``).

    Raises :class:`BlastNotInstalledError` if the program cannot be run.
    """
    try:
        completed = run([program, "-version"], capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise BlastNotInstalledError(
            f"Cannot run {program}: {exc}. BLAST+ is an external dependency; install it "
            "(e.g. apt install ncbi-blast+, or conda install -c bioconda blast)."
        ) from exc
    match = _VERSION.search(completed.stdout or "")
    return match.group(1) if match else (completed.stdout or "").strip().splitlines()[0]


def makeblastdb_command(fasta: Path, database: Path, *, title: str) -> list[str]:
    """Command building a protein BLAST database from ``fasta`` at ``database``."""
    return [
        MAKEBLASTDB,
        "-in",
        str(fasta),
        "-dbtype",
        "prot",
        "-out",
        str(database),
        "-title",
        title,
        "-blastdb_version",
        str(DB_VERSION),
    ]


def blastp_command(query: Path, database: Path, out: Path, *, params: BlastParams) -> list[str]:
    """Command searching ``query`` against ``database``, writing tabular hits to ``out``."""
    return [
        PROGRAM,
        "-query",
        str(query),
        "-db",
        str(database),
        "-out",
        str(out),
        "-outfmt",
        OUTFMT,
        *params.options(),
    ]
