"""Allocate the stable public IDs of one side's ``core`` rows (decision D20).

The core builds truncate and refill ``core``, so its keys change with every build. The
public IDs live in schema ``ids``, which no build truncates; each build only adds the
identities it has not seen and points its rows to them:

- ``VASTMOL``: one per registration hash (D19), for whole molecules and parts alike and
  shared by both sides and all sources, so an ``identical`` link joins two rows with the
  same ``VASTMOL``;
- ``VASTTAR``: one per set of distinct protein sequences (MD5 of the sorted,
  comma-joined sequence MD5s, as ``structure_targets.sequence_set_md5``), shared by
  structure and activity targets of every source;
- ``VASTACT``: one per source measurement (ChEMBL activity ID, PDBbind complex,
  BindingDB reactant set and measurement type).

New identities are numbered in a fixed order (by hash, MD5, or source key), so two
builds of the same data on empty ``ids`` tables give the same numbers. Molecule IDs
also follow their source molecules: when a source molecule's ``VASTMOL`` changes
(a new standardization gives it another hash), the change is recorded in
``ids.public_molecule_changes``, and an ID that no row uses any more gets
``replaced_by`` if all its source molecules moved to one new ID (cleared again if a
later build uses it again).

Each build also replaces its side's rows of ``ids.public_target_accessions`` (D21): the
UniProt accessions annotated to a ``VASTTAR``'s sequences by ChEMBL and BindingDB
(activity side) and by SIFTS for the PDB chains with the sequence (structure side).

:func:`allocate` runs inside the build transaction, after the fill, so a failed build
leaves ``ids`` unchanged.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

from sqlalchemy import Connection, text

from linktothevast.db.engine import CORE_SCHEMA, IDS_SCHEMA, PDB_STAGING_SCHEMA
from linktothevast.molecules import registration as reg

logger = logging.getLogger(__name__)

C = CORE_SCHEMA
I = IDS_SCHEMA  # noqa: E741

#: Display prefixes; the number follows without padding (``VASTMOL12345``).
PREFIXES = {"molecule": "VASTMOL", "target": "VASTTAR", "activity": "VASTACT"}


def public_id(kind: str, number: int | None) -> str | None:
    """``public_id("molecule", 12)`` → ``"VASTMOL12"``; None stays None."""
    return None if number is None else f"{PREFIXES[kind]}{number}"


#: Per side: the source molecules with their whole molecule (side, source, source_id).
SOURCES = {
    "structure": f"""
        SELECT 'structure' AS side, 'pdb' AS source, trim(s.comp_id) AS source_id,
               m.public_molecule_id
        FROM {C}.structure_molecule_sources s
        JOIN {C}.structure_molecules m USING (structure_molecule_id)""",
    "activity": f"""
        SELECT 'activity' AS side, s.source,
               COALESCE(s.chembl_id, trim(s.comp_id), s.bindingdb_monomer_id::text) AS source_id,
               m.public_molecule_id
        FROM {C}.activity_molecule_sources s
        JOIN {C}.activity_molecules m USING (activity_molecule_id)""",
}

#: Per side: each target's sequence-set MD5 and size, from its distinct sequences.
TARGET_SETS = {
    side: f"""
        CREATE TEMP TABLE tmp_public_target_sets ON COMMIT DROP AS
        SELECT ts.{side}_target_id AS target_id,
               md5(string_agg(DISTINCT s.sequence_md5, ',' ORDER BY s.sequence_md5))
                   AS sequence_set_md5,
               COUNT(DISTINCT s.sequence_md5) AS n_sequences
        FROM {C}.{side}_target_sequences ts
        JOIN {C}.{side}_sequences s USING ({side}_sequence_id)
        GROUP BY ts.{side}_target_id"""
    for side in ("structure", "activity")
}

#: Per side: the UniProt accessions annotated to each target's sequences (D21), as
#: (public_target_id, sequence_md5, accession, side, source, is_variant). Activity side:
#: ChEMBL's component and BindingDB's chain accessions, as ``core`` stores them (BindingDB
#: lists several separated by spaces). Structure side: SIFTS' accessions of every PDB chain
#: with the sequence, for the chains ``core.structure_chains`` holds.
TARGET_ACCESSIONS = {
    "activity": f"""
        SELECT t.public_target_id, s.sequence_md5, a.accession, 'activity', t.source,
               bool_or(ts.is_variant)
        FROM {C}.activity_target_sequences ts
        JOIN {C}.activity_targets t USING (activity_target_id)
        JOIN {C}.activity_sequences s USING (activity_sequence_id)
        CROSS JOIN LATERAL regexp_split_to_table(btrim(ts.accession), '\s+') AS a(accession)
        WHERE ts.accession IS NOT NULL AND a.accession <> ''
        GROUP BY 1, 2, 3, 5""",
    "structure": f"""
        SELECT DISTINCT t.public_target_id, s.sequence_md5, u.accession, 'structure', 'sifts',
               NULL::boolean
        FROM {C}.structure_target_sequences ts
        JOIN {C}.structure_targets t USING (structure_target_id)
        JOIN {C}.structure_sequences s USING (structure_sequence_id)
        JOIN {C}.structure_chains ch USING (structure_sequence_id)
        JOIN {PDB_STAGING_SCHEMA}.sifts_chain_uniprot u
          ON u.entry_id = ch.pdb_id AND u.auth_asym_id = ch.auth_asym_id""",
}

#: The activity entries' source keys (unique per source, D20).
ACTIVITY_KEYS = f"""
    CREATE TEMP TABLE tmp_public_activity_keys ON COMMIT DROP AS
    SELECT e.activity_entry_id, e.source,
           CASE e.source
               WHEN 'chembl' THEN e.chembl_activity_id::text
               WHEN 'pdbbind' THEN e.pdbbind_pdb_id
               ELSE e.bindingdb_reactant_set_id::text || ':' || COALESCE(d.type, '')
           END AS source_key
    FROM {C}.activity_entries e
    LEFT JOIN {C}.activity_entry_details d USING (activity_entry_id)"""


@dataclass
class Allocation:
    """What one :func:`allocate` call did, for the build log and ``build_info``."""

    counts: dict[str, int] = field(default_factory=dict)

    def info(self) -> dict[str, int]:
        return {f"public_ids_{k}": v for k, v in self.counts.items()}


def _execute(conn: Connection, sql: str, **params: object) -> int:
    return conn.execute(text(sql), params).rowcount


def _scalar(conn: Connection, sql: str) -> int:
    return int(conn.execute(text(sql)).scalar_one())


def _molecules(conn: Connection, side: str, result: Allocation) -> None:
    tables = (f"{side}_molecules", f"{side}_molecule_parts")
    hashes = " UNION ".join(
        f"SELECT registration_hash FROM {C}.{t} WHERE registration_hash IS NOT NULL" for t in tables
    )
    result.counts["new_molecules"] = _execute(
        conn,
        f"""INSERT INTO {I}.public_molecules (registration_hash, standardization)
            SELECT registration_hash, :standardization FROM ({hashes}) h
            ORDER BY registration_hash
            ON CONFLICT (registration_hash) DO NOTHING""",
        standardization=reg.STANDARDIZATION,
    )
    for table in tables:
        _execute(
            conn,
            f"""UPDATE {C}.{table} t SET public_molecule_id = p.public_molecule_id
                FROM {I}.public_molecules p WHERE p.registration_hash = t.registration_hash""",
        )
        missing = _scalar(
            conn,
            f"SELECT COUNT(*) FROM {C}.{table} "
            "WHERE registration_hash IS NOT NULL AND public_molecule_id IS NULL",
        )
        if missing:
            raise RuntimeError(f"{missing} rows of {C}.{table} got no public molecule ID")

    # Follow the source molecules: record changed IDs, then replace the side's sources.
    conn.execute(text(f"CREATE TEMP TABLE tmp_public_sources ON COMMIT DROP AS {SOURCES[side]}"))
    result.counts["changed_molecules"] = _execute(
        conn,
        f"""INSERT INTO {I}.public_molecule_changes
                (side, source, source_id, old_public_molecule_id, new_public_molecule_id)
            SELECT n.side, n.source, n.source_id, o.public_molecule_id, n.public_molecule_id
            FROM tmp_public_sources n
            JOIN {I}.public_molecule_sources o USING (side, source, source_id)
            WHERE o.public_molecule_id <> n.public_molecule_id
            ORDER BY n.source, n.source_id""",
    )
    _execute(conn, f"DELETE FROM {I}.public_molecule_sources WHERE side = :side", side=side)
    _execute(
        conn,
        f"""INSERT INTO {I}.public_molecule_sources (side, source, source_id, public_molecule_id)
            SELECT side, source, source_id, public_molecule_id FROM tmp_public_sources""",
    )
    # An ID that a row of this side uses again (a standardization change undone) is no
    # longer replaced.
    reused = " OR ".join(
        f"EXISTS (SELECT 1 FROM {C}.{t} u WHERE u.public_molecule_id = p.public_molecule_id)"
        for t in tables
    )
    result.counts["reinstated_molecules"] = _execute(
        conn,
        f"UPDATE {I}.public_molecules p SET replaced_by = NULL "
        f"WHERE replaced_by IS NOT NULL AND ({reused})",
    )
    # An ID none of whose source molecules has it any more, and that no part uses,
    # is replaced by the one ID all of them moved to (changes of this transaction:
    # now() is the transaction's start time).
    in_use = " OR ".join(
        f"EXISTS (SELECT 1 FROM {C}.{t} u WHERE u.public_molecule_id = p.public_molecule_id)"
        for s in ("structure", "activity")
        for t in (f"{s}_molecules", f"{s}_molecule_parts")
    )
    result.counts["replaced_molecules"] = _execute(
        conn,
        f"""UPDATE {I}.public_molecules p SET replaced_by = c.new_id
            FROM (SELECT old_public_molecule_id AS old_id,
                         min(new_public_molecule_id) AS new_id,
                         COUNT(DISTINCT new_public_molecule_id) AS n_new
                  FROM {I}.public_molecule_changes WHERE changed_at = now()
                  GROUP BY old_public_molecule_id) c
            WHERE p.public_molecule_id = c.old_id AND c.n_new = 1 AND p.replaced_by IS NULL
              AND NOT EXISTS (SELECT 1 FROM {I}.public_molecule_sources s
                              WHERE s.public_molecule_id = p.public_molecule_id)
              AND NOT ({in_use})""",
    )


def _targets(conn: Connection, side: str, result: Allocation) -> None:
    conn.execute(text(TARGET_SETS[side]))
    # Where a source stored its own sequence-set MD5, it must follow the same definition.
    mismatches = _scalar(
        conn,
        f"""SELECT COUNT(*) FROM {C}.{side}_targets t
            JOIN tmp_public_target_sets s ON s.target_id = t.{side}_target_id
            WHERE t.sequence_set_md5 IS NOT NULL AND t.sequence_set_md5 <> s.sequence_set_md5""",
    )
    if mismatches:
        raise RuntimeError(f"{mismatches} {side} targets have another sequence-set MD5")
    result.counts["new_targets"] = _execute(
        conn,
        f"""INSERT INTO {I}.public_targets (sequence_set_md5, n_sequences)
            SELECT sequence_set_md5, min(n_sequences) FROM tmp_public_target_sets
            GROUP BY sequence_set_md5 ORDER BY sequence_set_md5
            ON CONFLICT (sequence_set_md5) DO NOTHING""",
    )
    _execute(
        conn,
        f"""UPDATE {C}.{side}_targets t SET public_target_id = p.public_target_id
            FROM tmp_public_target_sets s
            JOIN {I}.public_targets p USING (sequence_set_md5)
            WHERE s.target_id = t.{side}_target_id""",
    )
    missing = _scalar(
        conn, f"SELECT COUNT(*) FROM {C}.{side}_targets WHERE public_target_id IS NULL"
    )
    if missing:
        raise RuntimeError(f"{missing} {side} targets got no public target ID (no sequences?)")
    conn.execute(text("DROP TABLE tmp_public_target_sets"))


def _target_accessions(conn: Connection, side: str, result: Allocation) -> None:
    """Replace the side's rows of ``ids.public_target_accessions``."""
    _execute(conn, f"DELETE FROM {I}.public_target_accessions WHERE side = :side", side=side)
    if (
        side == "structure"
        and conn.execute(
            text(f"SELECT to_regclass('{PDB_STAGING_SCHEMA}.sifts_chain_uniprot')")
        ).scalar()
        is None
    ):
        logger.warning(
            "No %s.sifts_chain_uniprot: structure targets get no accessions "
            "(download pdb --part sifts, then load pdb)",
            PDB_STAGING_SCHEMA,
        )
        result.counts["target_accessions"] = 0
        return
    result.counts["target_accessions"] = _execute(
        conn,
        f"""INSERT INTO {I}.public_target_accessions
                (public_target_id, sequence_md5, accession, side, source, is_variant)
            {TARGET_ACCESSIONS[side]}""",
    )


def _activities(conn: Connection, result: Allocation) -> None:
    conn.execute(text(ACTIVITY_KEYS))
    result.counts["new_activities"] = _execute(
        conn,
        f"""INSERT INTO {I}.public_activities (source, source_key)
            SELECT source, source_key FROM tmp_public_activity_keys
            ORDER BY source, source_key
            ON CONFLICT (source, source_key) DO NOTHING""",
    )
    _execute(
        conn,
        f"""UPDATE {C}.activity_entries e SET public_activity_id = p.public_activity_id
            FROM tmp_public_activity_keys k
            JOIN {I}.public_activities p USING (source, source_key)
            WHERE k.activity_entry_id = e.activity_entry_id""",
    )
    missing, shared = conn.execute(
        text(
            f"""SELECT COUNT(*) FILTER (WHERE public_activity_id IS NULL),
                       COUNT(public_activity_id) - COUNT(DISTINCT public_activity_id)
                FROM {C}.activity_entries"""
        )
    ).one()
    if missing or shared:
        raise RuntimeError(
            f"Public activity IDs: {missing} entries without one, {shared} shared by two entries"
        )


def allocate(conn: Connection, side: str) -> Allocation:
    """Allocate and assign the public IDs of ``side`` (inside the build transaction)."""
    if side not in SOURCES:
        raise ValueError(f"Unknown side: {side!r}")
    result = Allocation()
    _molecules(conn, side, result)
    _targets(conn, side, result)
    _target_accessions(conn, side, result)
    if side == "activity":
        _activities(conn, result)
    logger.info(
        "Public IDs (%s): %s",
        side,
        ", ".join(f"{k} {v}" for k, v in result.counts.items()),
    )
    return result
