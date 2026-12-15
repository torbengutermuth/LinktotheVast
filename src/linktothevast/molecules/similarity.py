"""Tanimoto similarity of molecule parts, for the ``similar`` link type (decision D2, level 6).

Pure: no database. ``link molecules`` (``linking/molecule_links.py``) reads the distinct
stereo-free SMILES of the linkable parts of each side, and this module turns them into
fingerprints, finds every structure/activity pair at or above a floor, and computes the
coefficient of given pairs (the compared parts of scaffold links).

**Fingerprint:** RDKit Morgan, radius 2, 2,048 bits (ECFP4-like), of the part's stereo-free
canonical tautomer (``smiles_without_stereo``, D13, D19). Stereo is left out because the
levels above already compare it, so parts with the same skeleton (levels 2-4) have the
same fingerprint and a coefficient of exactly 1.

**Search:** fingerprints are packed into 32 64-bit words and compared with numpy's popcount,
which needs no extra library and runs at about 10 million comparisons per second and core.
The activity side is sorted by bit count and cut into blocks. A pair can only reach the
floor ``t`` if the smaller bit count is at least ``t`` times the larger one, so each query
compares only the slice of a block whose counts lie in ``[t·a, a/t]``. Threads share one
array (numpy releases the GIL in these loops), so memory stays at one copy of the
fingerprints: 256 bytes per distinct part.
"""

from __future__ import annotations

import math
import os
from collections.abc import Iterator, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from multiprocessing import Pool

import numpy as np
from rdkit import Chem, RDLogger

#: Recorded in ``derived.run_info`` with the floor; a change means other coefficients.
FINGERPRINT = "morgan radius 2, 2048 bits, stereo-free canonical tautomer"
RADIUS = 2
N_BITS = 2048
WORDS = N_BITS // 64
#: Default floor of stored ``similar`` links (decided 2026-12-15): the explorer's slider
#: and every other filter work on stored rows from here up.
DEFAULT_MIN_TANIMOTO = 0.5
#: Rows of the activity side per search task.
BLOCK = 100_000
#: Stored coefficients are rounded to this many decimals (``numeric(4,3)``).
DECIMALS = 3

_generator = None


def _morgan():
    global _generator
    if _generator is None:
        from rdkit.Chem import rdFingerprintGenerator

        RDLogger.DisableLog("rdApp.*")
        _generator = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=N_BITS)
    return _generator


def fingerprint(smiles: str) -> np.ndarray | None:
    """The packed fingerprint (``WORDS`` uint64) of ``smiles``; None if RDKit can't read it."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    bits = _morgan().GetFingerprintAsNumPy(mol).astype(np.uint8)
    return np.packbits(bits).view(np.uint64)


def _fingerprint_bytes(smiles: str) -> bytes | None:
    fp = fingerprint(smiles)
    return None if fp is None else fp.tobytes()


@dataclass
class Fingerprints:
    """Packed fingerprints in input order; ``valid`` is False where RDKit failed (all zero)."""

    words: np.ndarray  # (n, WORDS) uint64
    valid: np.ndarray  # (n,) bool

    @property
    def counts(self) -> np.ndarray:
        return np.bitwise_count(self.words).sum(axis=1, dtype=np.int32)

    def __len__(self) -> int:
        return len(self.words)


def fingerprints(smiles: Sequence[str], *, workers: int = 1) -> Fingerprints:
    """Fingerprints of ``smiles``, computed in ``workers`` processes."""
    words = np.zeros((len(smiles), WORDS), dtype=np.uint64)
    valid = np.zeros(len(smiles), dtype=bool)
    if workers > 1 and len(smiles) > 10_000:
        with Pool(workers) as pool:
            results = pool.imap(_fingerprint_bytes, smiles, chunksize=2_000)
            _fill(words, valid, results)
    else:
        _fill(words, valid, map(_fingerprint_bytes, smiles))
    return Fingerprints(words, valid)


def _fill(words: np.ndarray, valid: np.ndarray, results) -> None:
    for i, raw in enumerate(results):
        if raw is not None:
            words[i] = np.frombuffer(raw, dtype=np.uint64)
            valid[i] = True


def tanimoto(common: np.ndarray, count_a: np.ndarray, count_b: np.ndarray) -> np.ndarray:
    """``c / (a + b - c)``; 0 where both fingerprints are empty."""
    union = count_a + count_b - common
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(union > 0, common / np.maximum(union, 1), 0.0)


def pair_tanimoto(
    a: Fingerprints, b: Fingerprints, ia: np.ndarray, ib: np.ndarray, *, chunk: int = 1_000_000
) -> np.ndarray:
    """Coefficients of the pairs ``(a[ia[k]], b[ib[k]])``, rounded; NaN where one failed."""
    out = np.empty(len(ia), dtype=np.float64)
    ca, cb = a.counts, b.counts
    for start in range(0, len(ia), chunk):
        x, y = ia[start : start + chunk], ib[start : start + chunk]
        common = np.bitwise_count(a.words[x] & b.words[y]).sum(axis=1, dtype=np.int32)
        out[start : start + chunk] = tanimoto(common, ca[x], cb[y])
    out = np.round(out, DECIMALS)
    out[~(a.valid[ia] & b.valid[ib])] = np.nan
    return out


@dataclass
class Hits:
    """Pairs at or above the floor: indices into the query and target fingerprints."""

    query: np.ndarray
    target: np.ndarray
    tanimoto: np.ndarray

    def __len__(self) -> int:
        return len(self.query)


def search(
    queries: Fingerprints,
    targets: Fingerprints,
    min_tanimoto: float,
    *,
    threads: int | None = None,
    block: int = BLOCK,
) -> Hits:
    """Every (query, target) pair with a coefficient of at least ``min_tanimoto``.

    The coefficient is compared before rounding; the returned values are rounded to
    :data:`DECIMALS`. Pairs with a failed fingerprint are never returned.
    """
    if not 0 < min_tanimoto <= 1:
        raise ValueError(f"min_tanimoto must be in (0, 1], not {min_tanimoto}")
    order = np.argsort(targets.counts, kind="stable")
    sorted_words = targets.words[order]
    sorted_counts = targets.counts[order]
    keep = targets.valid[order]
    q_counts = queries.counts
    q_index = np.flatnonzero(queries.valid)
    # The bounds of the slice each query needs: t*a <= b <= a/t.
    low = np.ceil(q_counts * min_tanimoto - 1e-9).astype(np.int32)
    high = np.floor(q_counts / min_tanimoto + 1e-9).astype(np.int32)

    def task(start: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        stop = min(start + block, len(sorted_words))
        counts = sorted_counts[start:stop]
        found_q, found_t, found_s = [], [], []
        for qi in q_index:
            lo = np.searchsorted(counts, low[qi], side="left")
            hi = np.searchsorted(counts, high[qi], side="right")
            if lo >= hi:
                continue
            words = sorted_words[start + lo : start + hi]
            common = np.bitwise_count(words & queries.words[qi]).sum(axis=1, dtype=np.int32)
            sims = tanimoto(common, counts[lo:hi], q_counts[qi])
            hit = np.flatnonzero((sims >= min_tanimoto) & keep[start + lo : start + hi])
            if len(hit):
                found_q.append(np.full(len(hit), qi, dtype=np.int64))
                found_t.append(order[start + lo + hit])
                found_s.append(sims[hit])
        if not found_q:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, np.empty(0)
        return np.concatenate(found_q), np.concatenate(found_t), np.concatenate(found_s)

    starts = range(0, len(sorted_words), block)
    with ThreadPoolExecutor(threads or default_threads()) as pool:
        parts = list(pool.map(task, starts))
    q = np.concatenate([p[0] for p in parts]) if parts else np.empty(0, dtype=np.int64)
    t = np.concatenate([p[1] for p in parts]) if parts else np.empty(0, dtype=np.int64)
    s = np.concatenate([p[2] for p in parts]) if parts else np.empty(0)
    sort = np.lexsort((t, q))
    return Hits(q[sort], t[sort], np.round(s[sort], DECIMALS))


def default_threads() -> int:
    return max(1, (os.cpu_count() or 2) - 2)


def band(value: float | None, width: float = 0.1) -> float | None:
    """The similarity band of a coefficient (``0.73`` -> ``0.7``), as the ranking uses it."""
    if value is None or math.isnan(value):
        return None
    return math.floor(round(value, DECIMALS) / width + 1e-9) * width


def iter_rows(hits: Hits) -> Iterator[tuple[int, int, float]]:
    """``hits`` as ``(query, target, tanimoto)`` rows for ``COPY``."""
    yield from zip(hits.query.tolist(), hits.target.tolist(), hits.tanimoto.tolist(), strict=True)
