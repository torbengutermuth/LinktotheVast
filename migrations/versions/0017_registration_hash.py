"""Molecules and parts identified by RDKit's registration hash (D19, 2026-12-09).

The core builds register molecules (``molecules/registration.py``) instead of running
the ChEMBL structure pipeline, and deduplicate them by registration hash instead of
InChIKey, so

- ``*_molecules.registration_hash`` is new and unique per side (per source on the
  activity side); the InChIKey is no longer unique (tautomers that standard InChI
  keeps apart share a hash, and stereo groups that it ignores give different ones);
- ``*_molecule_parts.registration_hash`` (indexed) and ``tautomer_hash`` are new;
- ``registered_drawn_form`` on both: the canonical tautomer lost defined stereo, so
  the drawn form was registered;
- the descriptions of the link types ``identical`` and ``processed_identical`` name
  the hash instead of CXSMILES and InChI.

Existing rows keep NULL until the next ``build structure|activity``; ``link
molecules`` refuses core tables without the hashes. The downgrade empties a side whose
molecules share an InChIKey (see :func:`downgrade`).

Revision ID: 0017
Revises: 0016
Create Date: 2026-12-09 15:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0017"
down_revision: str | Sequence[str] | None = "0016"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

CORE = "core"
DERIVED = "derived"
SIDES = ("structure", "activity")

#: molecule_link_type_id -> (description with the hash, description before).
DESCRIPTIONS = {
    1: (
        "Same registration hash of the whole molecule (salts and isotopes as recorded)",
        "Same canonical CXSMILES and standard InChI of the whole molecule",
    ),
    2: (
        "A pair of linkable parts (salts split, isotopes removed, neutralized) "
        "with the same registration hash",
        "A pair of linkable parts (salts split, isotopes removed, neutralized) "
        "with the same CXSMILES and InChI",
    ),
}


def _describe(index: int) -> None:
    for type_id, texts in DESCRIPTIONS.items():
        op.execute(
            sa.text(
                f"UPDATE {DERIVED}.molecule_link_types SET description = :d "
                "WHERE molecule_link_type_id = :i"
            ).bindparams(d=texts[index], i=type_id)
        )


def upgrade() -> None:
    _describe(0)
    for side in SIDES:
        parts = f"{side}_molecule_parts"
        for table in (f"{side}_molecules", parts):
            op.add_column(table, sa.Column("registration_hash", sa.Text()), schema=CORE)
            op.add_column(table, sa.Column("registered_drawn_form", sa.Boolean()), schema=CORE)
        op.add_column(parts, sa.Column("tautomer_hash", sa.Text()), schema=CORE)
        op.create_index(
            f"ix_core_{parts}_registration_hash", parts, ["registration_hash"], schema=CORE
        )
    op.drop_constraint(
        "uq_structure_molecules_inchikey", "structure_molecules", schema=CORE, type_="unique"
    )
    op.create_index(
        "ix_core_structure_molecules_inchikey", "structure_molecules", ["inchikey"], schema=CORE
    )
    op.create_unique_constraint(
        "uq_structure_molecules_registration_hash",
        "structure_molecules",
        ["registration_hash"],
        schema=CORE,
    )
    op.drop_constraint(
        "uq_activity_molecules_source", "activity_molecules", schema=CORE, type_="unique"
    )
    op.create_unique_constraint(
        "uq_activity_molecules_source",
        "activity_molecules",
        ["source", "registration_hash"],
        schema=CORE,
    )


#: Per side: the old unique key, and whether rows share it.
OLD_KEYS = {
    "structure": "inchikey",
    "activity": "source, inchikey",
}


def downgrade() -> None:
    # A registration build can store two molecules with one InChIKey (a racemate and
    # one enantiomer; standard InChI ignores stereo groups), which the old unique keys
    # forbid. Such a side is emptied (TRUNCATE ... CASCADE, as a build does): rebuild
    # it with the previous code.
    for side, key in OLD_KEYS.items():
        duplicated = op.get_bind().execute(
            sa.text(
                f"SELECT EXISTS (SELECT 1 FROM {CORE}.{side}_molecules "
                f"GROUP BY {key} HAVING COUNT(*) > 1)"
            )
        )
        if duplicated.scalar():
            op.execute(f"TRUNCATE {CORE}.{side}_molecules CASCADE")
    op.drop_constraint(
        "uq_activity_molecules_source", "activity_molecules", schema=CORE, type_="unique"
    )
    op.create_unique_constraint(
        "uq_activity_molecules_source", "activity_molecules", ["source", "inchikey"], schema=CORE
    )
    op.drop_constraint(
        "uq_structure_molecules_registration_hash",
        "structure_molecules",
        schema=CORE,
        type_="unique",
    )
    op.drop_index(
        "ix_core_structure_molecules_inchikey", table_name="structure_molecules", schema=CORE
    )
    op.create_unique_constraint(
        "uq_structure_molecules_inchikey", "structure_molecules", ["inchikey"], schema=CORE
    )
    for side in SIDES:
        parts = f"{side}_molecule_parts"
        op.drop_index(f"ix_core_{parts}_registration_hash", table_name=parts, schema=CORE)
        op.drop_column(parts, "tautomer_hash", schema=CORE)
        for table in (f"{side}_molecules", parts):
            op.drop_column(table, "registered_drawn_form", schema=CORE)
            op.drop_column(table, "registration_hash", schema=CORE)
    _describe(1)
