"""The sequence-identity rule behind target links (decision D3), in one place.

Two levels of thresholds, deliberately different:

- **Storage** (:data:`STORE_MIN_IDENTITY`, :data:`STORE_MIN_COVERAGE`): which
  hits are written to ``derived.sequence_alignments``. Lower than the link
  rule, so the rule can be relaxed later without running BLAST again (the
  search itself keeps everything down to :class:`BlastParams.evalue`, and the
  hit files on disk are never filtered).
- **Linking** (:class:`TargetRule`): which sequence pairs count as linked
  (D3: identity ≥ 90 %, the alignment covers ≥ 70 % of the shorter sequence,
  E ≤ 1e-10). Applied over the stored alignments by
  ``bioactivity-linker link targets``, which records the thresholds it used.

Coverage is the alignment's *span* on a sequence (``end - start + 1``) divided
by that sequence's length; the span, not the alignment length, so insertions
in the other sequence cannot push a coverage above 100 %.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

#: Hits below these are not even stored (see the module docstring).
STORE_MIN_IDENTITY = 70.0
STORE_MIN_COVERAGE = 50.0


@dataclass(frozen=True)
class TargetRule:
    """When a structure sequence and an activity sequence count as linked (D3)."""

    min_identity: float = 90.0
    #: Of the shorter of the two sequences.
    min_coverage: float = 70.0
    max_evalue: float = 1e-10

    #: Condition over ``derived.sequence_matches``, for the queries that apply the rule.
    CONDITION = (
        "identity >= :min_identity AND shorter_coverage >= :min_coverage AND evalue <= :max_evalue"
    )

    def params(self) -> dict[str, Any]:
        return asdict(self)
