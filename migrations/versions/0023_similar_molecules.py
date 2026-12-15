"""Similar molecules by Tanimoto, below the scaffold level (2026-12-15, D2, D4).

- ``derived.molecule_link_types`` gets type 6 ``similar``: linkable parts whose Morgan
  fingerprints (radius 2, 2,048 bits, of the stereo-free canonical tautomer) have a
  Tanimoto coefficient of at least the stored floor (``link molecules --min-tanimoto``,
  default 0.5), and no more specific link.
- ``derived.molecule_links.tanimoto`` and ``derived.entry_link_details.tanimoto``: the
  Tanimoto coefficient of the compared parts on every link (1.000 at levels 1-4).
- ``derived.entry_link_details.level_rank``: the link's rank within its ligand copy,
  activity source and molecule link type, at every level, so that a filter on
  ``tanimoto`` can find the best remaining link (``linking/selection.py``), and an index
  over (ligand copy, activity source, molecule link type) for that lookup.

Empty until the next ``link molecules`` and ``link entries``.

Revision ID: 0023
Revises: 0022
Create Date: 2026-12-15 12:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0023"
down_revision: str | Sequence[str] | None = "0022"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

DERIVED = "derived"
INDEX = "ix_derived_entry_link_details_copy_level"
SIMILAR = (
    "Linkable parts whose Morgan fingerprints (radius 2, 2048 bits, stereo-free canonical "
    "tautomer) have a Tanimoto coefficient of at least the stored floor"
)


def upgrade() -> None:
    op.execute(
        sa.text(
            f"INSERT INTO {DERIVED}.molecule_link_types (molecule_link_type_id, name, description) "
            "VALUES (6, 'similar', :d)"
        ).bindparams(d=SIMILAR)
    )
    op.add_column("molecule_links", sa.Column("tanimoto", sa.Numeric(4, 3)), schema=DERIVED)
    op.add_column("entry_link_details", sa.Column("tanimoto", sa.Numeric(4, 3)), schema=DERIVED)
    op.add_column("entry_link_details", sa.Column("level_rank", sa.Integer()), schema=DERIVED)
    op.create_index(
        INDEX,
        "entry_link_details",
        ["structure_ligand_instance_id", "activity_source", "molecule_link_type_id"],
        schema=DERIVED,
    )


def downgrade() -> None:
    op.drop_index(INDEX, table_name="entry_link_details", schema=DERIVED)
    op.drop_column("entry_link_details", "level_rank", schema=DERIVED)
    op.drop_column("entry_link_details", "tanimoto", schema=DERIVED)
    op.drop_column("molecule_links", "tanimoto", schema=DERIVED)
    op.execute(
        sa.text(
            f"WITH d AS (DELETE FROM {DERIVED}.entry_link_details "
            "WHERE molecule_link_type_id = 6 RETURNING entry_link_id) "
            f"DELETE FROM {DERIVED}.entry_links "
            "WHERE entry_link_id IN (SELECT entry_link_id FROM d)"
        )
    )
    op.execute(sa.text(f"DELETE FROM {DERIVED}.molecule_links WHERE molecule_link_type_id = 6"))
    op.execute(
        sa.text(f"DELETE FROM {DERIVED}.molecule_link_types WHERE molecule_link_type_id = 6")
    )
