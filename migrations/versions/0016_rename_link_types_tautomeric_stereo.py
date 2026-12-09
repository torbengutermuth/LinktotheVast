"""Rename two molecule link types; flag stereo differences at tautomeric atoms (D2, 2026-12-09).

- ``parent`` -> ``processed_identical`` (2) and ``set_subset`` -> ``stereo_subset`` (3),
  decided by the project owner on 2026-12-09 (type 2 was first named
  ``partially_identical``, renamed the same day before reaching the full data). IDs
  and ranks are unchanged.
- ``derived.molecule_links.tautomeric_stereo_only``: for ``stereo_different`` links,
  whether the compared parts have the same RDKit tautomer hash (v2), i.e. their
  stereo differs only on atoms and bonds a tautomer shift could invert (bupropion's
  (R)/(S); ``docs/cases.md`` case 17). NULL for the other types. Filled by
  ``link molecules``; existing rows stay NULL until it runs again.

Revision ID: 0016
Revises: 0015
Create Date: 2026-12-09 12:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0016"
down_revision: str | Sequence[str] | None = "0015"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

DERIVED = "derived"

#: (id, old name, new name, new description); the old description is in migration 0007.
RENAMED = (
    (
        2,
        "parent",
        "processed_identical",
        "A pair of linkable parts (salts split, isotopes removed, neutralized) "
        "with the same CXSMILES and InChI",
    ),
    (
        3,
        "set_subset",
        "stereo_subset",
        "Linkable parts with the same stereo-free SMILES whose enumerated "
        "stereoisomers are a subset of the other's (direction in subset_direction)",
    ),
)
OLD_DESCRIPTION_3 = (
    "Linkable parts with the same stereo-free SMILES whose enumerated "
    "stereoisomers are a subset of the other's (either direction)"
)


def _rename(type_id: int, name: str, description: str) -> None:
    op.execute(
        sa.text(
            f"UPDATE {DERIVED}.molecule_link_types SET name = :name, description = :description "
            "WHERE molecule_link_type_id = :id"
        ).bindparams(id=type_id, name=name, description=description)
    )


def upgrade() -> None:
    for type_id, _old, new, description in RENAMED:
        _rename(type_id, new, description)
    op.add_column(
        "molecule_links",
        sa.Column("tautomeric_stereo_only", sa.Boolean(), nullable=True),
        schema=DERIVED,
    )


def downgrade() -> None:
    op.drop_column("molecule_links", "tautomeric_stereo_only", schema=DERIVED)
    _rename(2, "parent", RENAMED[0][3])
    _rename(3, "set_subset", OLD_DESCRIPTION_3)
