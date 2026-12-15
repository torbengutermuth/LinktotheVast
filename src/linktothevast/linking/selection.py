"""Which entry link fits a ligand copy best (decision D4, selection decided 2026-12-03).

Pure: the rules only; ``linking/entry_links.py`` applies them in SQL. For every
ligand copy of a structure entry and **every activity source separately**
(ChEMBL, PDBbind, BindingDB; decided 2026-12-03 with D17), in two steps:

1. **Molecule:** keep the links with the most specific molecule link type
   (``identical`` > ``processed_identical`` > ``stereo_subset`` >
   ``stereo_different`` > ``scaffold`` > ``similar``; the type's ID is its rank).
2. **Within that level** (:data:`LINK_ORDER_SQL`, ranking "B" of 2026-12-15): the
   Tanimoto band first (the coefficient in steps of :data:`BAND_WIDTH`, higher first),
   then the activity target by, in order: higher ``site_coverage``; no binding-site
   mutation; more matched activity sequences; higher merged bit score; higher merged
   identity; the more specific target type (:data:`TARGET_TYPE_ORDER`); then the exact
   coefficient. At levels 1-4 every coefficient is 1, so only the target counts there.

Links that are still equal share the rank, and all of them are best. Every link gets
its rank within its own level (``level_rank``), not only those at the best level, so a
filter on the molecule link type or on the coefficient finds the best remaining link
again: the most specific remaining level, and in it the lowest ``level_rank``. A
filter at a band edge (0.5, 0.6, ...) removes whole bands from the end of the order,
so the remaining order is unchanged. The coefficient is ranked in bands rather than
exactly because a few hundredths say little about a binding mode, while the target
match does; a much more similar molecule still wins over a better target.

Why per source: a PDBbind activity's molecule is the CCD component itself and
its target is the entry's own construct, so on its own complex it is always
``identical`` and aligns with the highest bit score. Ranked together, it would
replace an equally perfect ChEMBL target by construction, not because its data
are better (``docs/reports/pdbbind-integration-report-2026-12-03.md`` §5). A copy
therefore has a best ChEMBL link (the same as without PDBbind) and a best
PDBbind link.

How many sequences may count depends on the ChEMBL target type: a complex is
several sequences present at the same time, so matching several of them is
evidence for it (:data:`SEVERAL_SEQUENCE_TYPES`); a family or a selectivity
group lists alternatives that are not present together, so only a match to
one of its sequences counts, and a single protein has one sequence anyway.
"""

from __future__ import annotations

#: Target types whose sequences are present together, so a match to several of
#: them at once is better than a match to one (decided 2026-12-03).
SEVERAL_SEQUENCE_TYPES = frozenset(
    {
        "PROTEIN COMPLEX",
        "PROTEIN COMPLEX GROUP",
        "PROTEIN-PROTEIN INTERACTION",
        "CHIMERIC PROTEIN",
        "PROTEIN NUCLEIC-ACID COMPLEX",
    }
)

#: Most specific first; breaks ties between otherwise equal matches (decided
#: 2026-12-03, "defined entities before groups of alternatives").
TARGET_TYPE_ORDER = (
    "SINGLE PROTEIN",
    "PROTEIN COMPLEX",
    "CHIMERIC PROTEIN",
    "PROTEIN-PROTEIN INTERACTION",
    "PROTEIN NUCLEIC-ACID COMPLEX",
    "PROTEIN COMPLEX GROUP",
    "PROTEIN FAMILY",
    "SELECTIVITY GROUP",
)
#: Rank of every other type (ORGANISM, UNCHECKED, ...).
OTHER_TYPE_RANK = len(TARGET_TYPE_ORDER) + 1


def allows_several_sequences(target_type: str | None) -> bool:
    """Whether matching several of the target's sequences at once counts (module docstring)."""
    return target_type in SEVERAL_SEQUENCE_TYPES


def target_type_rank(target_type: str | None) -> int:
    """1 for the most specific type; :data:`OTHER_TYPE_RANK` for unlisted ones."""
    try:
        return TARGET_TYPE_ORDER.index(target_type or "") + 1
    except ValueError:
        return OTHER_TYPE_RANK


def target_type_ranks_sql() -> str:
    """``VALUES`` rows (target_type, rank) for joining the order in SQL."""
    return ", ".join(f"('{t}', {i})" for i, t in enumerate(TARGET_TYPE_ORDER, start=1))


#: The target ranking of step 2 as a SQL ``ORDER BY`` over entry link details
#: joined with the type ranks (``type_rank``).
TARGET_ORDER_SQL = (
    "site_coverage DESC NULLS LAST, has_site_mutation, n_matched_activity_sequences DESC, "
    "bit_score DESC, identity DESC, type_rank"
)

#: Width of the Tanimoto bands ranked before the target (ranking B, 2026-12-15); the
#: explorer's slider moves in the same steps.
BAND_WIDTH = 0.1

#: The ranking of step 2 over entry link details with ``tanimoto`` (NULL replaced by
#: -1, so a link without a coefficient comes last) and ``type_rank``.
LINK_ORDER_SQL = f"floor(tanimoto / {BAND_WIDTH}) DESC, {TARGET_ORDER_SQL}, tanimoto DESC"
