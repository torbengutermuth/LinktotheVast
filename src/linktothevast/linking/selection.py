"""Which entry link fits a ligand copy best (decision D4, selection decided 2026-12-03).

Pure: the rules only; ``linking/entry_links.py`` applies them in SQL. For every
ligand copy of a structure entry and **every activity source separately**
(ChEMBL, PDBbind; decided 2026-12-03 with D17), in two steps:

1. **Molecule:** keep the links with the most specific molecule link type
   (``identical`` > ``processed_identical`` > ``stereo_subset`` >
   ``stereo_different`` > ``scaffold``; the type's ID is its rank).
2. **Target:** rank the activity targets those links reach by, in order:
   higher ``site_coverage``; no binding-site mutation; more matched activity
   sequences; higher merged bit score; higher merged identity; the more
   specific target type (:data:`TARGET_TYPE_ORDER`).

Targets that are still equal share the rank, and all of them are best. Every
activity entry (assay, measurement) of a best target at the best molecule
level is a best link.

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
