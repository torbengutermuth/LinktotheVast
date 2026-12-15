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
6. ``similar`` (2026-12-15): linkable parts whose Morgan fingerprints have a Tanimoto
   coefficient of at least ``min_tanimoto`` (default 0.5; ``molecules/similarity.py``).
   The fingerprints are computed here from the parts' stereo-free canonical tautomer,
   so a change of the floor or of the fingerprint needs no rebuild. A molecule pair
   keeps its most similar part pair.

Every link records ``tanimoto``: 1.000 at levels 1-4 (the same skeleton gives the same
fingerprint), the compared parts' coefficient for ``scaffold``, the highest of any part
pair for ``similar``. The explorer's slider and the best-link ranking within a level
(``linking/selection.py``) use it.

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

import numpy as np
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
from linktothevast.molecules.similarity import (
    DEFAULT_MIN_TANIMOTO,
    FINGERPRINT,
    Fingerprints,
    default_threads,
    fingerprints,
    iter_rows,
    pair_tanimoto,
    search,
)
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
    6: "similar",
}

COLUMNS = (
    "structure_molecule_id, activity_molecule_id, molecule_link_type_id, "
    "structure_molecule_part_id, activity_molecule_part_id, subset_direction, same_inchi, "
    "tautomeric_stereo_only, tanimoto"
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
               s.inchi = a.inchi, NULL, 1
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
               ps.inchi = pa.inchi, NULL, 1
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
               k.same_inchi, NULL, 1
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
               k.tautomeric_stereo_only, 1
        FROM tmp_same_skeleton k
        ORDER BY 1, 2, k.structure_part_index, k.activity_part_index
        ON CONFLICT DO NOTHING
        """,
    ),
]

#: The distinct stereo-free SMILES of each side's linkable parts, numbered from 0: the
#: fingerprints are computed once per entry and found again by ``idx``.
FINGERPRINT_TABLE = f"""
CREATE TEMP TABLE tmp_fp_{{side}} AS
SELECT (row_number() OVER (ORDER BY smiles_without_stereo) - 1)::integer AS idx,
       smiles_without_stereo
FROM (SELECT DISTINCT smiles_without_stereo FROM {C}.{{side}}_molecule_parts
      WHERE is_linkable AND smiles_without_stereo IS NOT NULL) x
"""

#: Scaffold candidates (level 5): one part pair per molecule pair, with the fingerprint
#: entries of both parts for the coefficient.
SCAFFOLD_CANDIDATES = f"""
CREATE TEMP TABLE tmp_scaffold AS
SELECT DISTINCT ON (ps.structure_molecule_id, pa.activity_molecule_id)
       ps.structure_molecule_id, pa.activity_molecule_id,
       ps.structure_molecule_part_id, pa.activity_molecule_part_id,
       ps.inchi = pa.inchi AS same_inchi, fs.idx AS structure_idx, fa.idx AS activity_idx
FROM {C}.structure_molecule_parts ps
JOIN {C}.activity_molecule_parts pa ON pa.scaffold_smiles = ps.scaffold_smiles
LEFT JOIN tmp_fp_structure fs ON fs.smiles_without_stereo = ps.smiles_without_stereo
LEFT JOIN tmp_fp_activity fa ON fa.smiles_without_stereo = pa.smiles_without_stereo
WHERE ps.is_linkable AND pa.is_linkable
  AND ps.scaffold_smiles IN (SELECT scaffold_smiles FROM tmp_linked_scaffolds)
  AND NOT EXISTS (SELECT 1 FROM {D}.molecule_links l
                  WHERE l.structure_molecule_id = ps.structure_molecule_id
                    AND l.activity_molecule_id = pa.activity_molecule_id)
{PER_PAIR}
"""
SCAFFOLD = f"""
INSERT INTO {D}.molecule_links ({COLUMNS})
SELECT k.structure_molecule_id, k.activity_molecule_id, 5, k.structure_molecule_part_id,
       k.activity_molecule_part_id, NULL, k.same_inchi, NULL, t.tanimoto
FROM tmp_scaffold k
LEFT JOIN tmp_pair_tanimoto t USING (structure_idx, activity_idx)
ON CONFLICT DO NOTHING
"""

#: Level 6: every molecule pair with a part pair at or above the floor and no more
#: specific link, with its most similar part pair.
SIMILAR = f"""
INSERT INTO {D}.molecule_links ({COLUMNS})
SELECT DISTINCT ON (ps.structure_molecule_id, pa.activity_molecule_id)
       ps.structure_molecule_id, pa.activity_molecule_id, 6,
       ps.structure_molecule_part_id, pa.activity_molecule_part_id, NULL,
       ps.inchi = pa.inchi, NULL, x.tanimoto
FROM tmp_similar x
JOIN tmp_fp_structure fs ON fs.idx = x.structure_idx
JOIN tmp_fp_activity fa ON fa.idx = x.activity_idx
JOIN {C}.structure_molecule_parts ps
  ON ps.smiles_without_stereo = fs.smiles_without_stereo AND ps.is_linkable
JOIN {C}.activity_molecule_parts pa
  ON pa.smiles_without_stereo = fa.smiles_without_stereo AND pa.is_linkable
ORDER BY ps.structure_molecule_id, pa.activity_molecule_id, x.tanimoto DESC,
         ps.part_index, pa.part_index
ON CONFLICT DO NOTHING
"""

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
    min_tanimoto: float = DEFAULT_MIN_TANIMOTO
    #: Distinct stereo-free parts fingerprinted per side, and part pairs at or above
    #: the floor (before the more specific levels take theirs).
    n_fingerprints: dict[str, int] = field(default_factory=dict)
    n_similar_pairs: int = 0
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


def _fingerprints(conn: Connection, side: str, workers: int) -> Fingerprints:
    """Number the side's distinct stereo-free parts (``tmp_fp_<side>``) and fingerprint them."""
    conn.execute(text(FINGERPRINT_TABLE.format(side=side)))
    conn.execute(text(f"ALTER TABLE tmp_fp_{side} ADD PRIMARY KEY (idx)"))
    conn.execute(text(f"CREATE INDEX ON tmp_fp_{side} (smiles_without_stereo)"))
    conn.execute(text(f"ANALYZE tmp_fp_{side}"))
    smiles = conn.execute(
        text(f"SELECT smiles_without_stereo FROM tmp_fp_{side} ORDER BY idx")
    ).scalars()
    return fingerprints(list(smiles), workers=workers)


#: Header and trailer of PostgreSQL's binary COPY format, and one row of two ``integer``
#: columns (field count, then length and value per field, big-endian).
_COPY_HEADER, _COPY_TRAILER = 19, 2
_INT_PAIR = np.dtype([("n", ">i2"), ("l1", ">i4"), ("a", ">i4"), ("l2", ">i4"), ("b", ">i4")])


def _int_pairs(conn: Connection, query: str) -> tuple[np.ndarray, np.ndarray]:
    """Two non-NULL ``integer`` columns of ``query`` as arrays, read with binary COPY."""
    chunks = []
    with (
        conn.connection.driver_connection.cursor() as cursor,
        cursor.copy(f"COPY ({query}) TO STDOUT (FORMAT BINARY)") as copy,
    ):
        for block in copy:
            chunks.append(bytes(block))
    data = b"".join(chunks)[_COPY_HEADER:-_COPY_TRAILER]
    rows = np.frombuffer(data, dtype=_INT_PAIR)
    return rows["a"].astype(np.int64), rows["b"].astype(np.int64)


def _scaffold_links(
    conn: Connection, structure: Fingerprints, activity: Fingerprints, result: LinkResult
) -> None:
    """Level 5 with the coefficient of each link's compared parts."""
    conn.execute(text(SCAFFOLD_CANDIDATES))
    s_idx, a_idx = _int_pairs(
        conn,
        "SELECT DISTINCT structure_idx, activity_idx FROM tmp_scaffold "
        "WHERE structure_idx IS NOT NULL AND activity_idx IS NOT NULL",
    )
    values = pair_tanimoto(structure, activity, s_idx, a_idx)
    conn.execute(
        text(
            "CREATE TEMP TABLE tmp_pair_tanimoto (structure_idx integer, activity_idx integer, "
            "tanimoto numeric(4,3), PRIMARY KEY (structure_idx, activity_idx))"
        )
    )
    copy_rows(
        conn,
        "tmp_pair_tanimoto",
        ("structure_idx", "activity_idx", "tanimoto"),
        (
            (s, a, None if np.isnan(v) else v)
            for s, a, v in zip(s_idx.tolist(), a_idx.tolist(), values.tolist(), strict=True)
        ),
    )
    conn.execute(text("ANALYZE tmp_pair_tanimoto"))
    conn.execute(text(SCAFFOLD))


def _similar_links(
    conn: Connection,
    structure: Fingerprints,
    activity: Fingerprints,
    min_tanimoto: float,
    threads: int,
    result: LinkResult,
) -> None:
    """Level 6: the Tanimoto search, then one link per molecule pair without a better one."""
    started = time.monotonic()
    hits = search(structure, activity, min_tanimoto, threads=threads)
    result.n_similar_pairs = len(hits)
    result.seconds["tanimoto search"] = time.monotonic() - started
    logger.info(
        "%d part pairs with Tanimoto >= %s (%.0f s)",
        len(hits),
        min_tanimoto,
        result.seconds["tanimoto search"],
    )
    conn.execute(
        text(
            "CREATE TEMP TABLE tmp_similar (structure_idx integer, activity_idx integer, "
            "tanimoto numeric(4,3))"
        )
    )
    copy_rows(conn, "tmp_similar", ("structure_idx", "activity_idx", "tanimoto"), iter_rows(hits))
    conn.execute(text("ANALYZE tmp_similar"))
    conn.execute(text(SIMILAR))


def link_molecules(
    database_url: str,
    *,
    scaffold_rule: ScaffoldRule | None = None,
    min_tanimoto: float = DEFAULT_MIN_TANIMOTO,
    workers: int | None = None,
) -> LinkResult:
    """Rebuild ``derived.molecule_links`` from the current core tables.

    ``scaffold_rule`` decides which scaffolds get scaffold links (default: at
    least 7 heavy atoms, or on the packaged allow-list); ``min_tanimoto`` is the
    floor of ``similar`` links. ``workers`` processes compute the fingerprints and
    as many threads search them (default: all CPUs but two).
    """
    if not 0 < min_tanimoto <= 1:
        raise LinkError(f"--min-tanimoto must be in (0, 1], not {min_tanimoto}")
    rule = scaffold_rule or ScaffoldRule.load()
    workers = workers or default_threads()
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
                min_tanimoto=min_tanimoto,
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
            started = time.monotonic()
            prints = {
                side: _fingerprints(conn, side, workers) for side in ("structure", "activity")
            }
            result.n_fingerprints = {side: len(fp) for side, fp in prints.items()}
            result.seconds["fingerprints"] = time.monotonic() - started
            logger.info(
                "Fingerprints: %s (%.0f s)", result.n_fingerprints, result.seconds["fingerprints"]
            )
            for name, step in (
                ("scaffold", lambda: _scaffold_links(conn, *prints.values(), result)),
                (
                    "similar",
                    lambda: _similar_links(conn, *prints.values(), min_tanimoto, workers, result),
                ),
            ):
                started = time.monotonic()
                step()
                result.seconds[name] = time.monotonic() - started
                logger.info("%s (%.0f s)", name, result.seconds[name])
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
                    "min_tanimoto": min_tanimoto,
                    "fingerprint": FINGERPRINT,
                    **{f"n_fingerprints_{k}": v for k, v in result.n_fingerprints.items()},
                    "n_similar_part_pairs": result.n_similar_pairs,
                    **{f"n_{name}": n for name, n in counts.items()},
                },
            )
            conn.commit()
            conn.execute(text(f"ANALYZE {D}.molecule_links"))
            conn.commit()
    finally:
        engine.dispose()
    return result
