"""Which ``core`` builds the ``derived`` tables may be computed from.

Every ``derived`` table refers to the generated keys of the current structure
and activity builds, so both sides must come from builds that can be compared
at all: the same sample (decision D14) and, where molecule representations are
compared, the same canonical-tautomer limit (D13). ``core.build_info`` records
both, and the checks here refuse to link mismatched sides instead of producing
links that mean nothing.
"""

from __future__ import annotations

from collections.abc import Sequence

from sqlalchemy import Connection, bindparam, text

from linktothevast.db.engine import CORE_SCHEMA

SIDES = ("structure", "activity")
#: ``build_info`` keys that must be equal on both sides for molecule linking:
#: the same sample (D14), the same canonical-tautomer search (D13) and the same
#: standardization (D19), or equal molecules could get different hashes.
MUST_MATCH = ("sample", "sample_extras", "max_tautomers", "standardization")
#: For sequence comparison, only the sample (and its extras) matters: sequences
#: are copied from the source, not computed from a tautomer.
MUST_MATCH_SEQUENCES = ("sample", "sample_extras")
#: PDBbind's activities take their ligands and targets from ``pdb_staging`` (D17), so
#: an activity build with PDBbind must be from the PDB release of the structure build.
PDB_RELEASE, PDBBIND_RELEASE = "pdb_release", "pdbbind_release"


class LinkError(RuntimeError):
    """The two sides cannot be linked (not built, or built from different samples)."""


def build_settings(conn: Connection, keys: Sequence[str]) -> dict[str, dict[str, str]]:
    """The requested ``core.build_info`` settings of each built side."""
    settings: dict[str, dict[str, str]] = {}
    for side, key, value in conn.execute(
        text(
            f"SELECT side, key, value FROM {CORE_SCHEMA}.build_info WHERE key IN :keys"
        ).bindparams(bindparam("keys", expanding=True)),
        {"keys": list(keys)},
    ):
        settings.setdefault(side, {})[key] = value
    return settings


def require_matching_builds(conn: Connection, keys: Sequence[str] = MUST_MATCH) -> dict[str, str]:
    """Check that both sides are built and agree on ``keys``; returns their shared settings.

    Raises :class:`LinkError` otherwise.
    """
    settings = build_settings(conn, keys)
    missing = set(SIDES) - {side for side, info in settings.items() if "sample" in info}
    if missing:
        raise LinkError(
            f"No {' or '.join(sorted(missing))} build with representations; "
            "run `build structure` and `build activity` first"
        )
    structure, activity = settings["structure"], settings["activity"]
    for key in keys:
        if structure.get(key) != activity.get(key):
            raise LinkError(
                f"The sides were built with different {key}: structure "
                f"{structure.get(key)}, activity {activity.get(key)}; rebuild one of "
                "them with the other's setting"
            )
    releases = build_settings(conn, (PDB_RELEASE, PDBBIND_RELEASE))
    with_pdbbind = releases.get("activity", {}).get(PDBBIND_RELEASE) not in (None, "none")
    pdb = {side: releases.get(side, {}).get(PDB_RELEASE) for side in SIDES}
    if with_pdbbind and pdb["structure"] != pdb["activity"]:
        raise LinkError(
            f"The activity side's PDBbind rows are from PDB release {pdb['activity']}, the "
            f"structure side from {pdb['structure']}; rebuild the activity side"
        )
    return structure
