"""Compare a ligand copy's binding site with one activity target (pure: no database).

Input: for every protein chain the copy touches, every linked sequence pair
between that chain's sequence and a sequence of the activity target, with the
alignment and the chain's binding-site residues. Which pairs are used depends
on the target type (D4, decided 2026-12-03; ``linking/selection.py``):

- **Several sequences count** (complexes, ``allows_several_sequences``): each
  chain is compared with its best linked sequence of the target (by bit
  score), so a ligand between two subunits is compared with both.
- **One sequence only** (single proteins, families, selectivity groups): the
  target's sequences are alternatives, so the comparison uses a single
  activity sequence for all chains, the one that fits best: most compared
  binding-site residues, then no mutation, then bit score, then identity.

The chosen pairs are compared residue by residue (``sequences/sites.py``) and
merged into one identity and score (``sequences/merge.py``).
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from bioactivity_linker.sequences.merge import MergedMatch, PairMatch, merge_matches
from bioactivity_linker.sequences.sites import SiteComparison, SiteResidue, compare_site


@dataclass(frozen=True)
class ChainPair:
    """One linked sequence pair on a touched chain, with that chain's binding site."""

    chain: str
    pair: PairMatch
    btop: str
    structure_start: int
    activity_start: int
    residues: tuple[SiteResidue, ...]
    #: How the activity sequence is named in ``compared_pairs`` (its accession).
    label: str


@dataclass(frozen=True)
class TargetMatch:
    site: SiteComparison
    merged: MergedMatch
    #: ``chain:label identity`` per compared chain.
    compared_pairs: str
    n_compared_chains: int

    @property
    def n_compared_residues(self) -> int:
        """Binding-site residues compared: identical, substituted, or gap."""
        return self.site.n_identical + self.site.n_substituted + self.site.n_gaps


def _best_pair_key(candidate: ChainPair) -> tuple:
    return (
        -candidate.pair.bit_score,
        -candidate.pair.identity,
        candidate.pair.activity_sequence_id,
    )


def _evaluate(chosen: Sequence[ChainPair]) -> TargetMatch:
    site = SiteComparison()
    for candidate in chosen:
        site.add(
            compare_site(
                candidate.btop,
                candidate.structure_start,
                candidate.activity_start,
                candidate.residues,
                chain=candidate.chain,
            )
        )
    labels = " ".join(f"{c.chain}:{c.label} {c.pair.identity:.1f}" for c in chosen)
    return TargetMatch(site, merge_matches(c.pair for c in chosen), labels, len(chosen))


def _fit_key(match: TargetMatch) -> tuple:
    """Better first: more compared residues, no mutation, bit score, identity."""
    return (
        -match.n_compared_residues,
        match.site.has_mutation,
        -match.merged.bit_score,
        -match.merged.identity,
        match.merged.best.activity_sequence_id,
    )


def match_target(candidates: Iterable[ChainPair], *, several_sequences: bool) -> TargetMatch:
    """The binding-site comparison of a ligand copy with one target (module docstring)."""
    by_chain: dict[str, list[ChainPair]] = defaultdict(list)
    for candidate in candidates:
        by_chain[candidate.chain].append(candidate)
    if not by_chain:
        raise ValueError("No sequence pairs to compare")
    chains = sorted(by_chain)
    if several_sequences:
        return _evaluate([min(by_chain[c], key=_best_pair_key) for c in chains])
    options = []
    for activity_id in sorted(
        {c.pair.activity_sequence_id for cs in by_chain.values() for c in cs}
    ):
        chosen = [
            min(
                (c for c in by_chain[chain] if c.pair.activity_sequence_id == activity_id),
                key=_best_pair_key,
            )
            for chain in chains
            if any(c.pair.activity_sequence_id == activity_id for c in by_chain[chain])
        ]
        options.append(_evaluate(chosen))
    return min(options, key=_fit_key)
