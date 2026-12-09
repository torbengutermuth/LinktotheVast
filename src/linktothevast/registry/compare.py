"""Molecule links from the registry, compared with ``derived.molecule_links`` (2026-12-09).

Computed in temporary tables only: nothing in ``core``, ``derived`` or ``registry``
changes. The core molecules are mapped to their registered whole molecules through
``registry.source_molecules``; each (structure molecule, activity molecule) pair then
gets the most specific registry level:

1. ``identical``: the same registered whole molecule (canonical tautomer, salts and
   isotopes as recorded, stereo groups included);
2. ``processed_identical``: a shared registered linkable part;
3. ``tautomer``: linkable parts with the same tautomer hash (v2) but different
   stereo-free canonical-tautomer SMILES: tautomers the canonical tautomer does not
   merge. The hash drops the stereo of every atom and bond in a tautomeric system
   (bupropion's (R) and (S), the E/Z isomers of an enone), so parts with the same
   skeleton are left to ``stereo_subset`` and ``stereo_different``;
4. ``stereo_subset`` and 5. ``stereo_different``: as D2, over the parts' stereo-free
   SMILES layer and enumerated stereoisomers;
6. ``scaffold``: the same registered part scaffold, with D2's scaffold rule.

The result is a table of current type × registry level per activity source, and the
part of the changes that comes from the stereo rule (ChEMBL drawn stereo read as
absolute instead of the molfile's chiral flag).
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field

from sqlalchemy import Connection, text

from linktothevast.db.engine import make_engine
from linktothevast.ingestion.entries import copy_rows
from linktothevast.molecules.scaffolds import ScaffoldRule

logger = logging.getLogger(__name__)

R = "registry"
LEVELS = {
    1: "identical",
    2: "processed_identical",
    3: "tautomer",
    4: "stereo_subset",
    5: "stereo_different",
    6: "scaffold",
}

MOLECULES = [
    f"""CREATE TEMP TABLE tmp_cmp_s AS
        SELECT DISTINCT s.structure_molecule_id, m.molregno
        FROM core.structure_molecule_sources s
        JOIN {R}.source_molecules m ON m.side = 'structure' AND m.source_id = s.comp_id
        WHERE m.molregno IS NOT NULL""",
    f"""CREATE TEMP TABLE tmp_cmp_a AS
        SELECT DISTINCT a.activity_molecule_id, m.molregno
        FROM core.activity_molecule_sources a
        JOIN {R}.source_molecules m ON m.side = 'activity' AND m.source_id = CASE a.source
            WHEN 'chembl' THEN a.chembl_molregno::text
            WHEN 'bindingdb' THEN 'bindingdb:' || a.bindingdb_monomer_id
            WHEN 'pdbbind' THEN 'pdbbind:' || a.comp_id END
        WHERE m.molregno IS NOT NULL""",
]
PARTS = """
CREATE TEMP TABLE tmp_cmp_{side}p AS
SELECT DISTINCT x.{side_id}, p.part_molregno, sp.skeleton_tautomer_hash AS tautomer_hash,
       sp.skeleton_smiles AS no_stereo_smiles, sc.scaffold_molregno, sp.n_stereoisomers
FROM tmp_cmp_{side} x
JOIN {R}.mixture_parts p ON p.mixture_molregno = x.molregno AND p.is_linkable
LEFT JOIN {R}.scaffolds sc ON sc.molregno = p.part_molregno AND sc.kind = 'part'
JOIN {R}.structure_properties sp ON sp.molregno = p.part_molregno
"""
SHARED_SCAFFOLDS = f"""
SELECT DISTINCT sp.scaffold_molregno, pr.smiles
FROM tmp_cmp_sp sp JOIN {R}.structure_properties pr ON pr.molregno = sp.scaffold_molregno
WHERE EXISTS (SELECT 1 FROM tmp_cmp_ap ap WHERE ap.scaffold_molregno = sp.scaffold_molregno)
"""

PAIR = "INSERT INTO tmp_cmp_links SELECT DISTINCT {select} ON CONFLICT DO NOTHING"
LINKS = [
    """CREATE TEMP TABLE tmp_cmp_links (structure_molecule_id bigint,
        activity_molecule_id bigint, level integer,
        PRIMARY KEY (structure_molecule_id, activity_molecule_id))""",
    PAIR.format(
        select="s.structure_molecule_id, a.activity_molecule_id, 1 "
        "FROM tmp_cmp_s s JOIN tmp_cmp_a a USING (molregno)"
    ),
    PAIR.format(
        select="s.structure_molecule_id, a.activity_molecule_id, 2 "
        "FROM tmp_cmp_sp s JOIN tmp_cmp_ap a USING (part_molregno)"
    ),
    PAIR.format(
        select="s.structure_molecule_id, a.activity_molecule_id, 3 "
        "FROM tmp_cmp_sp s JOIN tmp_cmp_ap a USING (tautomer_hash) "
        "WHERE s.no_stereo_smiles <> a.no_stereo_smiles"
    ),
    """CREATE TEMP TABLE tmp_cmp_skeleton AS
        SELECT DISTINCT s.structure_molecule_id, a.activity_molecule_id,
               s.part_molregno AS s_part, a.part_molregno AS a_part,
               s.n_stereoisomers AS n_s, a.n_stereoisomers AS n_a
        FROM tmp_cmp_sp s JOIN tmp_cmp_ap a USING (no_stereo_smiles)""",
    "ANALYZE tmp_cmp_skeleton",
    f"""CREATE TEMP TABLE tmp_cmp_shared AS
        SELECT k.s_part, k.a_part, COUNT(*) AS n_shared
        FROM (SELECT DISTINCT s_part, a_part FROM tmp_cmp_skeleton
              WHERE n_s IS NOT NULL AND n_a IS NOT NULL) k
        JOIN {R}.part_stereoisomers si ON si.molregno = k.s_part
        JOIN {R}.part_stereoisomers ai ON ai.molregno = k.a_part
         AND ai.stereo_smiles = si.stereo_smiles
        GROUP BY 1, 2""",
    PAIR.format(
        select="k.structure_molecule_id, k.activity_molecule_id, 4 FROM tmp_cmp_skeleton k "
        "JOIN tmp_cmp_shared x USING (s_part, a_part) "
        "WHERE x.n_shared = k.n_s OR x.n_shared = k.n_a"
    ),
    PAIR.format(
        select="k.structure_molecule_id, k.activity_molecule_id, 5 FROM tmp_cmp_skeleton k"
    ),
    PAIR.format(
        select="s.structure_molecule_id, a.activity_molecule_id, 6 "
        "FROM tmp_cmp_sp s JOIN tmp_cmp_ap a USING (scaffold_molregno) "
        "WHERE s.scaffold_molregno IN (SELECT scaffold_molregno FROM tmp_cmp_linked_scaffolds)"
    ),
]

LEVEL_NAMES = "(VALUES " + ", ".join(f"({k}, '{v}')" for k, v in LEVELS.items()) + ")"

#: Current type × registry level per activity source, over the union of both link sets.
CROSSTAB = f"""
WITH pairs AS (
    SELECT structure_molecule_id, activity_molecule_id FROM derived.molecule_links
    UNION
    SELECT structure_molecule_id, activity_molecule_id FROM tmp_cmp_links
)
SELECT am.source, COALESCE(lt.name, 'none') AS current, COALESCE(n.name, 'none') AS registry,
       COUNT(*) AS n
FROM pairs p
JOIN core.activity_molecules am USING (activity_molecule_id)
LEFT JOIN derived.molecule_links l USING (structure_molecule_id, activity_molecule_id)
LEFT JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
LEFT JOIN tmp_cmp_links r USING (structure_molecule_id, activity_molecule_id)
LEFT JOIN {LEVEL_NAMES} AS n (level, name) ON n.level = r.level
GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
"""

#: ChEMBL pairs that move from stereo_subset to identical/processed_identical: their flag
#: and curated chirality were (flag 0 read as racemic before; absolute now).
STEREO_RULE = f"""
SELECT n.name AS registry, sm.chembl_chiral_flag AS flag, sm.chembl_chirality AS chirality,
       COUNT(DISTINCT (l.structure_molecule_id, l.activity_molecule_id)) AS n
FROM derived.molecule_links l
JOIN tmp_cmp_links r USING (structure_molecule_id, activity_molecule_id)
JOIN {LEVEL_NAMES} AS n (level, name) ON n.level = r.level
JOIN core.activity_molecule_sources a ON a.activity_molecule_id = l.activity_molecule_id
    AND a.source = 'chembl'
JOIN {R}.source_molecules sm ON sm.side = 'activity'
    AND sm.source_id = a.chembl_molregno::text
WHERE l.molecule_link_type_id = 3 AND r.level IN (1, 2)
GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
"""


#: ``stereo_different`` pairs (registry) with a part pair of the same tautomer hash: their
#: stereo differs only at tautomeric atoms (``molecule_links.tautomeric_stereo_only``).
TAUTOMERIC_STEREO = """
SELECT COUNT(*) FROM tmp_cmp_links r
WHERE r.level = 5 AND EXISTS (
    SELECT 1 FROM tmp_cmp_sp s JOIN tmp_cmp_ap a USING (no_stereo_smiles, tautomer_hash)
    WHERE s.structure_molecule_id = r.structure_molecule_id
      AND a.activity_molecule_id = r.activity_molecule_id)
"""


@dataclass
class Comparison:
    crosstab: list[tuple[str, str, str, int]] = field(default_factory=list)
    stereo_rule: list[tuple[str, int | None, int | None, int]] = field(default_factory=list)
    n_shared_scaffolds: int = 0
    n_linked_scaffolds: int = 0
    n_tautomeric_stereo_only: int = 0
    seconds: dict[str, float] = field(default_factory=dict)


def _linked_scaffolds(conn: Connection, rule: ScaffoldRule, result: Comparison) -> None:
    shared = conn.execute(text(SHARED_SCAFFOLDS)).all()
    linked = [molregno for molregno, smiles in shared if smiles and rule.links(smiles)]
    conn.execute(text("CREATE TEMP TABLE tmp_cmp_linked_scaffolds (scaffold_molregno integer)"))
    copy_rows(conn, "tmp_cmp_linked_scaffolds", ("scaffold_molregno",), ((m,) for m in linked))
    result.n_shared_scaffolds, result.n_linked_scaffolds = len(shared), len(linked)


def compare_links(database_url: str, *, scaffold_rule: ScaffoldRule | None = None) -> Comparison:
    rule = scaffold_rule or ScaffoldRule.load()
    result = Comparison()
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            conn.execute(text("SET work_mem = '512MB'"))
            started = time.monotonic()
            for statement in MOLECULES:
                conn.execute(text(statement))
            for side, side_id in (("s", "structure_molecule_id"), ("a", "activity_molecule_id")):
                conn.execute(text(PARTS.format(side=side, side_id=side_id, R=R)))
                conn.execute(text(f"ANALYZE tmp_cmp_{side}p"))
            _linked_scaffolds(conn, rule, result)
            result.seconds["prepare"] = time.monotonic() - started
            for statement in LINKS:
                step = time.monotonic()
                conn.execute(text(statement))
                logger.debug("%.1f s: %s", time.monotonic() - step, statement.split("\n")[0])
            result.seconds["links"] = time.monotonic() - started - result.seconds["prepare"]
            result.crosstab = [tuple(r) for r in conn.execute(text(CROSSTAB)).all()]
            result.stereo_rule = [tuple(r) for r in conn.execute(text(STEREO_RULE)).all()]
            result.n_tautomeric_stereo_only = conn.execute(text(TAUTOMERIC_STEREO)).scalar_one()
            conn.rollback()
    finally:
        engine.dispose()
    return result
