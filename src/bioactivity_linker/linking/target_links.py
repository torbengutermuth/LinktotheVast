"""Link structure targets to activity targets through their sequences (decision D3).

``bioactivity-linker link targets`` applies the identity rule to the stored
alignments and fills ``derived.target_links``: two targets are linked if at
least one of their sequence pairs passes the rule (identity >= 90 %, the
alignment covers >= 70 % of the shorter sequence, E <= 1e-10;
``sequences/rules.py``). All links are kept, and nothing is ranked (D3,
"keep everything"); each link records the strongest linked sequence pair and
how many sequences of each target are linked, so queries can tell a
single-protein match from a fully matched complex.

Separate from ``link sequences`` on purpose: the thresholds can be changed and
the targets linked again in minutes, without running BLAST once more. The run
also refreshes ``derived.sequence_matches.is_linked``, so that flag always
reflects the thresholds the current target links were made with.

**A linked target does not mean the ligand sits on the matched chain.** A
structure target is every protein chain of the PDB entry (D1), so a structure
of receptor X fused to T4 lysozyme also links to activity targets for
lysozyme. That is why every link names the sequence pair it came from: entry
linking (D4) has to check that the ligand actually touches a chain carrying
the matched sequence (``core.structure_chains`` →
``pdb_staging.ligand_chain_contacts``).
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field

from sqlalchemy import text

from bioactivity_linker.db.engine import CORE_SCHEMA, DERIVED_SCHEMA, make_engine
from bioactivity_linker.linking.sides import (
    MUST_MATCH_SEQUENCES,
    LinkError,
    require_matching_builds,
)
from bioactivity_linker.sequences.rules import TargetRule
from bioactivity_linker.sequences.search import record_run_info

logger = logging.getLogger(__name__)

C, D = CORE_SCHEMA, DERIVED_SCHEMA
WORK_MEM = "512MB"
COMPONENT = "target_links"

#: The rule decides what counts as linked; stored on the matches as well, so
#: the flag and the links can never disagree.
FLAG_MATCHES = f"""
UPDATE {D}.sequence_matches
SET is_linked = {TargetRule.CONDITION}
WHERE is_linked IS DISTINCT FROM ({TargetRule.CONDITION})
"""

#: Every (structure target, activity target) pair a linked sequence pair creates.
#: One sequence can belong to many targets, so this is much larger than the
#: number of linked sequence pairs.
PAIRS = f"""
CREATE TEMP TABLE tmp_pairs AS
SELECT sts.structure_target_id, ats.activity_target_id,
       m.structure_sequence_id, m.activity_sequence_id,
       m.identity, m.shorter_coverage, m.evalue, m.bit_score
FROM {D}.sequence_matches m
JOIN {C}.structure_target_sequences sts USING (structure_sequence_id)
JOIN {C}.activity_target_sequences ats USING (activity_sequence_id)
WHERE m.is_linked
"""

COUNTS = """
CREATE TEMP TABLE tmp_counts AS
SELECT structure_target_id, activity_target_id, COUNT(*) AS n_sequence_pairs,
       COUNT(DISTINCT structure_sequence_id) AS n_linked_structure_sequences,
       COUNT(DISTINCT activity_sequence_id) AS n_linked_activity_sequences
FROM tmp_pairs GROUP BY 1, 2
"""

INSERT_LINKS = f"""
INSERT INTO {D}.target_links
    (structure_target_id, activity_target_id, best_identity, best_coverage, best_evalue,
     best_bit_score, best_structure_sequence_id, best_activity_sequence_id, n_sequence_pairs,
     n_linked_structure_sequences, n_linked_activity_sequences, n_structure_sequences,
     n_activity_sequences)
SELECT DISTINCT ON (p.structure_target_id, p.activity_target_id)
       p.structure_target_id, p.activity_target_id, p.identity, p.shorter_coverage, p.evalue,
       p.bit_score, p.structure_sequence_id, p.activity_sequence_id, c.n_sequence_pairs,
       c.n_linked_structure_sequences, c.n_linked_activity_sequences,
       st.n_sequences, t.n_sequences
FROM tmp_pairs p
JOIN tmp_counts c USING (structure_target_id, activity_target_id)
JOIN {C}.structure_targets st USING (structure_target_id)
JOIN {C}.activity_targets t USING (activity_target_id)
ORDER BY p.structure_target_id, p.activity_target_id, p.bit_score DESC, p.identity DESC,
         p.structure_sequence_id, p.activity_sequence_id
"""


@dataclass
class TargetLinkResult:
    sample: str
    rule: TargetRule
    n_linked_sequence_pairs: int = 0
    n_target_links: int = 0
    n_structure_targets: int = 0
    n_activity_targets: int = 0
    n_linked_structure_targets: int = 0
    n_linked_activity_targets: int = 0
    seconds: dict[str, float] = field(default_factory=dict)


def link_targets(database_url: str, *, rule: TargetRule | None = None) -> TargetLinkResult:
    """Rebuild ``derived.target_links`` from the stored sequence matches."""
    rule = rule or TargetRule()
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            sides = require_matching_builds(conn, MUST_MATCH_SEQUENCES)
            if conn.execute(text(f"SELECT to_regclass('{D}.target_links')")).scalar() is None:
                raise LinkError(
                    f"Table target_links is missing from schema {D}; "
                    "run `alembic upgrade head` first"
                )
            if not conn.execute(
                text(f"SELECT EXISTS (SELECT 1 FROM {D}.sequence_matches)")
            ).scalar_one():
                raise LinkError(
                    "No sequence matches to link targets from; run `link sequences` first"
                )
            result = TargetLinkResult(sides["sample"], rule)
            conn.execute(text(f"SET work_mem = '{WORK_MEM}'"))

            started = time.monotonic()
            conn.execute(text(FLAG_MATCHES), rule.params())
            result.n_linked_sequence_pairs = conn.execute(
                text(f"SELECT COUNT(*) FROM {D}.sequence_matches WHERE is_linked")
            ).scalar_one()
            result.seconds["sequence_matches"] = time.monotonic() - started
            logger.info("%d sequence pairs pass the identity rule", result.n_linked_sequence_pairs)

            started = time.monotonic()
            # is_linked may have changed, so the entry links are stale.
            conn.execute(
                text(f"TRUNCATE {D}.entry_link_details, {D}.entry_links, {D}.target_links")
            )
            conn.execute(text(PAIRS))
            conn.execute(text("ANALYZE tmp_pairs"))
            conn.execute(text(COUNTS))
            conn.execute(
                text("CREATE INDEX ON tmp_counts (structure_target_id, activity_target_id)")
            )
            conn.execute(text("ANALYZE tmp_counts"))
            conn.execute(text(INSERT_LINKS))
            conn.execute(text("DROP TABLE tmp_pairs, tmp_counts"))
            result.seconds["target_links"] = time.monotonic() - started

            (
                result.n_target_links,
                result.n_linked_structure_targets,
                result.n_linked_activity_targets,
            ) = conn.execute(
                text(
                    f"SELECT COUNT(*), COUNT(DISTINCT structure_target_id), "
                    f"COUNT(DISTINCT activity_target_id) FROM {D}.target_links"
                )
            ).one()
            result.n_structure_targets = conn.execute(
                text(f"SELECT COUNT(*) FROM {C}.structure_targets")
            ).scalar_one()
            result.n_activity_targets = conn.execute(
                text(f"SELECT COUNT(*) FROM {C}.activity_targets")
            ).scalar_one()
            record_run_info(
                conn,
                COMPONENT,
                {
                    "sample": sides["sample"],
                    "min_identity": rule.min_identity,
                    "min_coverage": rule.min_coverage,
                    "max_evalue": rule.max_evalue,
                    "n_linked_sequence_pairs": result.n_linked_sequence_pairs,
                    "n_target_links": result.n_target_links,
                    "n_linked_structure_targets": result.n_linked_structure_targets,
                    "n_linked_activity_targets": result.n_linked_activity_targets,
                },
            )
            conn.commit()
            conn.execute(text(f"ANALYZE {D}.target_links"))
            conn.commit()
    finally:
        engine.dispose()
    return result
