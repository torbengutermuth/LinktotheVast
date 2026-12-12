"""Every PDB entry with a protein chain on the structure side (D23, 2026-12-12).

- ``core.structure_pdb_entries``: one row per PDB entry with a protein chain, its structure
  target, and how many usable ligand molecules it has (``n_structure_entries``, 0 for an
  entry without one). From now on the structure build keeps the chains, sequences and
  target of every such entry, so entries without a usable ligand get target links too.

Empty until the next ``build structure``.

Revision ID: 0022
Revises: 0021
Create Date: 2026-12-12 10:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0022"
down_revision: str | Sequence[str] | None = "0021"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None


def upgrade() -> None:
    op.create_table(
        "structure_pdb_entries",
        sa.Column("pdb_id", sa.String(length=12), nullable=False),
        sa.Column("structure_target_id", sa.BigInteger(), nullable=False),
        sa.Column("n_structure_entries", sa.Integer(), nullable=False),
        sa.ForeignKeyConstraint(
            ["structure_target_id"],
            ["core.structure_targets.structure_target_id"],
            name=op.f("fk_structure_pdb_entries_structure_target_id_structure_targets"),
        ),
        sa.PrimaryKeyConstraint("pdb_id", name=op.f("pk_structure_pdb_entries")),
        schema="core",
    )
    op.create_index(
        op.f("ix_core_structure_pdb_entries_structure_target_id"),
        "structure_pdb_entries",
        ["structure_target_id"],
        unique=False,
        schema="core",
    )


def downgrade() -> None:
    op.drop_index(
        op.f("ix_core_structure_pdb_entries_structure_target_id"),
        table_name="structure_pdb_entries",
        schema="core",
    )
    op.drop_table("structure_pdb_entries", schema="core")
