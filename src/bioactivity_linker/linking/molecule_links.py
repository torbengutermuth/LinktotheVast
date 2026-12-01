"""Link structure molecules to activity molecules (decisions D2 and D13).

Every comparison is a string comparison in SQL over columns the builds
precompute from the canonical tautomer (``molecules/representations.py``).
Types, most specific first; each molecule pair keeps only its most specific
type, because the statements run in this order and ``ON CONFLICT DO NOTHING``
skips pairs that are already linked:

1. ``identical``: whole molecules with the same CXSMILES and standard InChI
   (salts and isotopes as recorded).
2. ``parent``: a pair of linkable parts (split, isotope-free, neutralized)
   with the same CXSMILES and InChI.
3. ``set_subset``: linkable parts with the same stereo-free SMILES whose
   enumerated stereoisomers are a subset of the other's, in either direction
   (``subset_direction``). Parts with too many stereoisomers to enumerate
   (``stereo_capped``) never get this type.
4. ``stereo_different``: linkable parts with the same stereo-free SMILES and
   any other stereo relation.
5. ``scaffold``: linkable parts with the same Bemis–Murcko scaffold SMILES.

Only linkable parts are compared (D12); a molecule pair is linked if any of
their part pairs is, and the matching parts are stored. ``same_inchi`` records
whether the compared parts (or molecules) have the same standard InChI.

The links refer to the current builds' keys, so both sides must come from
the same kind of build (full or the same sample, and the same tautomer limit,
:data:`MUST_MATCH`) and a new build empties the table (``TRUNCATE ... CASCADE``).
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field

from sqlalchemy import Connection, bindparam, text

from bioactivity_linker.db.engine import CORE_SCHEMA, DERIVED_SCHEMA, make_engine

logger = logging.getLogger(__name__)

C, D = CORE_SCHEMA, DERIVED_SCHEMA
WORK_MEM = "512MB"

#: (molecule_link_type_id, name), as seeded by migration 0007.
LINK_TYPES = {
    1: "identical",
    2: "parent",
    3: "set_subset",
    4: "stereo_different",
    5: "scaffold",
}

COLUMNS = (
    "structure_molecule_id, activity_molecule_id, molecule_link_type_id, "
    "structure_molecule_part_id, activity_molecule_part_id, subset_direction, same_inchi"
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
       ps.inchi = pa.inchi AS same_inchi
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
        SELECT s.structure_molecule_id, a.activity_molecule_id, 1, NULL, NULL, NULL, true
        FROM {C}.structure_molecules s
        JOIN {C}.activity_molecules a ON a.smiles = s.smiles AND a.inchi = s.inchi
        ON CONFLICT DO NOTHING
        """,
    ),
    (
        "parent",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT DISTINCT ON (ps.structure_molecule_id, pa.activity_molecule_id)
               ps.structure_molecule_id, pa.activity_molecule_id, 2,
               ps.structure_molecule_part_id, pa.activity_molecule_part_id, NULL, true
        {PART_PAIRS.format(join="pa.smiles = ps.smiles AND pa.inchi = ps.inchi")}
        {PER_PAIR}
        ON CONFLICT DO NOTHING
        """,
    ),
    ("same skeleton", SAME_SKELETON),
    ("shared stereoisomers", SHARED_STEREOISOMERS),
    (
        "set_subset",
        f"""
        INSERT INTO {D}.molecule_links ({COLUMNS})
        SELECT DISTINCT ON (k.structure_molecule_id, k.activity_molecule_id)
               k.structure_molecule_id, k.activity_molecule_id, 3,
               k.structure_molecule_part_id, k.activity_molecule_part_id,
               CASE WHEN x.n_shared = k.n_structure AND x.n_shared = k.n_activity THEN 'equal'
                    WHEN x.n_shared = k.n_structure THEN 'structure_in_activity'
                    ELSE 'activity_in_structure' END,
               k.same_inchi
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
               k.structure_molecule_part_id, k.activity_molecule_part_id, NULL, k.same_inchi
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
               ps.inchi = pa.inchi
        {PART_PAIRS.format(join="pa.scaffold_smiles = ps.scaffold_smiles")}
        {PER_PAIR}
        ON CONFLICT DO NOTHING
        """,
    ),
]


class LinkError(RuntimeError):
    """The two sides cannot be linked (not built, or built from different samples)."""


@dataclass
class LinkResult:
    sample: str
    max_tautomers: str | None = None
    counts: dict[str, int] = field(default_factory=dict)
    seconds: dict[str, float] = field(default_factory=dict)


#: ``build_info`` keys that must be equal on both sides: the same sample (D14),
#: and the same canonical-tautomer search, or equal molecules could get different SMILES.
MUST_MATCH = ("sample", "max_tautomers")


def _sides(conn: Connection) -> dict[str, dict[str, str]]:
    """The :data:`MUST_MATCH` settings of each built side (``build_info``)."""
    sides: dict[str, dict[str, str]] = {}
    for side, key, value in conn.execute(
        text(f"SELECT side, key, value FROM {C}.build_info WHERE key IN :keys").bindparams(
            bindparam("keys", expanding=True)
        ),
        {"keys": list(MUST_MATCH)},
    ):
        sides.setdefault(side, {})[key] = value
    return sides


def link_molecules(database_url: str) -> LinkResult:
    """Rebuild ``derived.molecule_links`` from the current core tables."""
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            sides = _sides(conn)
            missing = {"structure", "activity"} - {s for s, i in sides.items() if "sample" in i}
            if missing:
                raise LinkError(
                    f"No {' or '.join(sorted(missing))} build with representations; "
                    "run `build structure` and `build activity` first"
                )
            structure, activity = sides["structure"], sides["activity"]
            for key in MUST_MATCH:
                if structure.get(key) != activity.get(key):
                    raise LinkError(
                        f"The sides were built with different {key}: structure "
                        f"{structure.get(key)}, activity {activity.get(key)}; rebuild one of "
                        "them with the other's setting"
                    )
            result = LinkResult(structure["sample"], max_tautomers=structure.get("max_tautomers"))
            conn.execute(text(f"SET work_mem = '{WORK_MEM}'"))
            conn.execute(text(f"TRUNCATE {D}.molecule_links"))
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
            result.counts = counts
            conn.commit()
            conn.execute(text(f"ANALYZE {D}.molecule_links"))
            conn.commit()
    finally:
        engine.dispose()
    return result
