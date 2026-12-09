"""Link structure molecules to activity molecules (decisions D2, D13 and D19).

Every comparison is an equality in SQL over columns the builds precompute when
they register each molecule and part (``molecules/registration.py``, D19: RDKit's
registration hash over the canonical tautomer). Types, most specific first; each
molecule pair keeps only its most specific type, because the statements run in
this order and ``ON CONFLICT DO NOTHING`` skips pairs that are already linked:

1. ``identical``: whole molecules with the same registration hash (canonical-tautomer
   CXSMILES with stereo groups, salts and isotopes as recorded). Until 2026-12-09:
   the same CXSMILES and standard InChI.
2. ``processed_identical`` (``parent`` until 2026-12-09): a pair of linkable
   parts (split, isotope-free, neutralized) with the same registration hash.
3. ``stereo_subset`` (``set_subset`` until 2026-12-09): linkable parts with the
   same stereo-free SMILES whose enumerated stereoisomers are a subset of the
   other's, in either direction (``subset_direction``: ``structure_in_activity``,
   ``activity_in_structure`` or ``equal``). Parts with too many stereoisomers to
   enumerate (``stereo_capped``) never get this type.
4. ``stereo_different``: linkable parts with the same stereo-free SMILES and
   any other stereo relation. ``tautomeric_stereo_only`` records whether their
   stereo differs only at tautomeric atoms: the same tautomer hash layer (v2)
   of the registration, e.g. bupropion's (R)/(S) (``docs/cases.md`` case 17).
5. ``scaffold``: linkable parts with the same Bemis–Murcko scaffold SMILES,
   if the scaffold has at least ``min_scaffold_atoms`` heavy atoms (default 7)
   or is on the allow-list (sugar rings; ``molecules/scaffolds.py``).

Only linkable parts are compared (D12); a molecule pair is linked if any of
their part pairs is, and the matching parts are stored. ``same_inchi`` records
whether the compared parts (or molecules) have the same standard InChI; it is no
longer part of any condition (tautomers the canonical tautomer merges but InChI
keeps apart are identical, ``docs/cases.md`` case 16).

The links refer to the current builds' keys, so both sides must come from
the same kind of build (full or the same sample, the same tautomer limit and
standardization, :data:`MUST_MATCH`), built with the registration (D19), and a
new build empties the table (``TRUNCATE ... CASCADE``).
"""

from __future__ import annotations

import json
import logging
import time
from dataclasses import dataclass, field

from sqlalchemy import Connection, text

from linktothevast.db.engine import CORE_SCHEMA, DERIVED_SCHEMA, make_engine
from linktothevast.ingestion.entries import copy_rows
from linktothevast.linking.sides import (
    MUST_MATCH,
    LinkError,
    require_matching_builds,
)
from linktothevast.molecules.registration import STANDARDIZATION
from linktothevast.molecules.scaffolds import ScaffoldRule
from linktothevast.sequences.search import record_run_info

logger = logging.getLogger(__name__)

#: Re-exported so callers can catch it without knowing where the check lives.
__all__ = ["LinkError", "LinkResult", "link_molecules"]

C, D = CORE_SCHEMA, DERIVED_SCHEMA
WORK_MEM = "512MB"
#: Component name in ``derived.run_info``.
COMPONENT = "molecule_links"

#: (molecule_link_type_id, name), as seeded by migration 0007 and renamed by 0016.
LINK_TYPES = {
    1: "identical",
    2: "processed_identical",
    3: "stereo_subset",
    4: "stereo_different",
    5: "scaffold",
}

COLUMNS = (
    "structure_molecule_id, activity_molecule_id, molecule_link_type_id, "
    "structure_molecule_part_id, activity_molecule_part_id, subset_direction, same_inchi, "
    "tautomeric_stereo_only"
)

#: Linkable part pairs, as ``ps`` (structure) and ``pa`` (activity).
PART_PAIRS = f"""
FROM {C}.structure_molecule_parts ps
JOIN {C}.activity_molecule_parts pa ON {{join}}
WHERE ps.is_linkable AND pa.is_linkable
"""

#: One row per molecule pair: the first matching part pair.
PER_PAIR = "ORDER BY 1, 2, ps.part_index, pa.part_index"

#: Linkable part pairs with the same stereo-free SMILES, for types 3 and 4.
SAME_SKELETON = f"""
CREATE TEMP TABLE tmp_same_skeleton AS
SELECT ps.structure_molecule_id, pa.activity_molecule_id,
       ps.structure_molecule_part_id, pa.activity_molecule_part_id,
       ps.part_index AS structure_part_index, pa.part_index AS activity_part_index,
       ps.n_stereoisomers AS n_structure, pa.n_stereoisomers AS n_activity,
       ps.inchi = pa.inchi AS same_inchi,
       ps.tautomer_hash = pa.tautomer_hash AS tautomeric_stereo_only
{PART_PAIRS.format(join="pa.smiles_without_stereo = ps.smiles_without_stereo")}
"""

#: Stereoisomers shared by each same-skeleton part pair; both sets fully enumerated.
SHARED_STEREOISOMERS = f"""
CREATE TEMP TABLE tmp_shared AS
SELECT k.structure_molecule_part_id, k.activity_molecule_part_id, COUNT(*) AS n_shared
FROM tmp_same_skeleton k
JOIN {C}.structure_molecule_part_stereoisomers si
  ON si.structure_molecule_part_id = k.structure_molecule_part_id
JOIN {C}.activity_molecule_part_stereoisomers ai
  ON ai.activity_molecule_part_id = k.activity_molecule_part_id
 AND ai.stereo_smiles = si.stereo_smiles
WHERE k.n_structure IS NOT NULL AND k.n_activity IS NOT NULL
GROUP BY 1, 2
"""

STATEMENTS = [
    (
        "identical",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT s.structure_molecule_id, a.activity_molecule_id, 1, NULL, NULL, NULL,
               s.inchi = a.inchi, NULL
        FROM {C}.structure_molecules s
        JOIN {C}.activity_molecules a ON a.registration_hash = s.registration_hash
        ON CONFLICT DO NOTHING
        """,
    ),
    (
        "processed_identical",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT DISTINCT ON (ps.structure_molecule_id, pa.activity_molecule_id)
               ps.structure_molecule_id, pa.activity_molecule_id, 2,
               ps.structure_molecule_part_id, pa.activity_molecule_part_id, NULL,
               ps.inchi = pa.inchi, NULL
        {PART_PAIRS.format(join="pa.registration_hash = ps.registration_hash")}
        {PER_PAIR}
        ON CONFLICT DO NOTHING
        """,
    ),
    ("same skeleton", SAME_SKELETON),
    ("shared stereoisomers", SHARED_STEREOISOMERS),
    (
        "stereo_subset",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT DISTINCT ON (k.structure_molecule_id, k.activity_molecule_id)
               k.structure_molecule_id, k.activity_molecule_id, 3,
               k.structure_molecule_part_id, k.activity_molecule_part_id,
               CASE WHEN x.n_shared = k.n_structure AND x.n_shared = k.n_activity THEN 'equal'
                    WHEN x.n_shared = k.n_structure THEN 'structure_in_activity'
                    ELSE 'activity_in_structure' END,
               k.same_inchi, NULL
        FROM tmp_same_skeleton k
        JOIN tmp_shared x USING (structure_molecule_part_id, activity_molecule_part_id)
        WHERE x.n_shared = k.n_structure OR x.n_shared = k.n_activity
        ORDER BY 1, 2, k.structure_part_index, k.activity_part_index
        ON CONFLICT DO NOTHING
        """,
    ),
    (
        "stereo_different",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT DISTINCT ON (k.structure_molecule_id, k.activity_molecule_id)
               k.structure_molecule_id, k.activity_molecule_id, 4,
               k.structure_molecule_part_id, k.activity_molecule_part_id, NULL, k.same_inchi,
               k.tautomeric_stereo_only
        FROM tmp_same_skeleton k
        ORDER BY 1, 2, k.structure_part_index, k.activity_part_index
        ON CONFLICT DO NOTHING
        """,
    ),
    (
        "scaffold",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT DISTINCT ON (ps.structure_molecule_id, pa.activity_molecule_id)
               ps.structure_molecule_id, pa.activity_molecule_id, 5,
               ps.structure_molecule_part_id, pa.activity_molecule_part_id, NULL,
               ps.inchi = pa.inchi, NULL
        {PART_PAIRS.format(join="pa.scaffold_smiles = ps.scaffold_smiles")}
          AND ps.scaffold_smiles IN (SELECT scaffold_smiles FROM tmp_linked_scaffolds)
        {PER_PAIR}
        ON CONFLICT DO NOTHING
        """,
    ),
]

#: Scaffolds of linkable parts on both sides, the candidates for scaffold links.
SHARED_SCAFFOLDS = f"""
SELECT DISTINCT ps.scaffold_smiles
FROM {C}.structure_molecule_parts ps
WHERE ps.is_linkable AND ps.scaffold_smiles IS NOT NULL
  AND EXISTS (SELECT 1 FROM {C}.activity_molecule_parts pa
              WHERE pa.is_linkable AND pa.scaffold_smiles = ps.scaffold_smiles)
ORDER BY 1
"""


@dataclass
class LinkResult:
    sample: str
    max_tautomers: str | None = None
    min_scaffold_atoms: int = 0
    n_shared_scaffolds: int = 0
    n_linked_scaffolds: int = 0
    counts: dict[str, int] = field(default_factory=dict)
    seconds: dict[str, float] = field(default_factory=dict)


def _linked_scaffolds(conn: Connection, rule: ScaffoldRule, result: LinkResult) -> None:
    """Fill ``tmp_linked_scaffolds`` with the shared scaffolds that ``rule`` links."""
    shared = conn.execute(text(SHARED_SCAFFOLDS)).scalars().all()
    linked = rule.linked(shared)
    conn.execute(text("CREATE TEMP TABLE tmp_linked_scaffolds (scaffold_smiles text PRIMARY KEY)"))
    copy_rows(conn, "tmp_linked_scaffolds", ("scaffold_smiles",), ((s,) for s in linked))
    conn.execute(text("ANALYZE tmp_linked_scaffolds"))
    result.n_shared_scaffolds, result.n_linked_scaffolds = len(shared), len(linked)
    logger.info("%d of %d shared scaffolds are linked", len(linked), len(shared))


def link_molecules(database_url: str, *, scaffold_rule: ScaffoldRule | None = None) -> LinkResult:
    """Rebuild ``derived.molecule_links`` from the current core tables.

    ``scaffold_rule`` decides which scaffolds get scaffold links (default: at
    least 7 heavy atoms, or on the packaged allow-list).
    """
    rule = scaffold_rule or ScaffoldRule.load()
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            structure = require_matching_builds(conn, MUST_MATCH)
            if structure.get("standardization") != STANDARDIZATION:
                raise LinkError(
                    "The core tables were not built with the current registration "
                    f"({STANDARDIZATION}, D19); run build structure and build activity again."
                )
            result = LinkResult(
                structure["sample"],
                max_tautomers=structure.get("max_tautomers"),
                min_scaffold_atoms=rule.min_atoms,
            )
            conn.execute(text(f"SET work_mem = '{WORK_MEM}'"))
            # The entry links are built on the molecule links: stale from here on.
            conn.execute(
                text(f"TRUNCATE {D}.entry_link_details, {D}.entry_links, {D}.molecule_links")
            )
            _linked_scaffolds(conn, rule, result)
            for name, statement in STATEMENTS:
                started = time.monotonic()
                conn.execute(text(statement))
                result.seconds[name] = time.monotonic() - started
                logger.info("%s (%.0f s)", name, result.seconds[name])
                if name in ("same skeleton", "shared stereoisomers"):
                    table = "tmp_same_skeleton" if name == "same skeleton" else "tmp_shared"
                    conn.execute(text(f"ANALYZE {table}"))
            counts = dict(
                conn.execute(
                    text(
                        f"SELECT t.name, COUNT(l.molecule_link_type_id) "
                        f"FROM {D}.molecule_link_types t "
                        f"LEFT JOIN {D}.molecule_links l USING (molecule_link_type_id) "
                        f"GROUP BY t.molecule_link_type_id, t.name "
                        f"ORDER BY t.molecule_link_type_id"
                    )
                ).all()
            )
            counts["tautomeric_stereo_only"] = conn.execute(
                text(f"SELECT COUNT(*) FROM {D}.molecule_links WHERE tautomeric_stereo_only")
            ).scalar_one()
            result.counts = counts
            record_run_info(
                conn,
                COMPONENT,
                {
                    "sample": structure["sample"],
                    "max_tautomers": structure.get("max_tautomers"),
                    "min_scaffold_atoms": rule.min_atoms,
                    "scaffold_allow_list": json.dumps(sorted(rule.allowed)),
                    "n_shared_scaffolds": result.n_shared_scaffolds,
                    "n_linked_scaffolds": result.n_linked_scaffolds,
                    **{f"n_{name}": n for name, n in counts.items()},
                },
            )
            conn.commit()
            conn.execute(text(f"ANALYZE {D}.molecule_links"))
            conn.commit()
    finally:
        engine.dispose()
    return result
