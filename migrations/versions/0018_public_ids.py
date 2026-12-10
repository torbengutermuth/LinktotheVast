"""Stable public IDs (D20, 2026-12-10): schema ``ids`` and ``public_*_id`` columns in ``core``.

``VASTMOL<n>`` (molecules and parts, one per registration hash), ``VASTTAR<n>`` (one per
protein sequence set) and ``VASTACT<n>`` (one per source measurement) are allocated by
the core builds (``ingestion/public_ids.py``) into tables of the new schema ``ids``,
which the builds never truncate. ``core`` rows point to them; existing rows keep NULL
until the next ``build structure|activity``.

Revision ID: 0018
Revises: 0017
Create Date: 2026-12-10 10:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0018"
down_revision: str | Sequence[str] | None = "0017"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

CORE = "core"
IDS = "ids"

#: core table -> (public ID column, ids table).
COLUMNS = {
    "structure_molecules": ("public_molecule_id", "public_molecules"),
    "structure_molecule_parts": ("public_molecule_id", "public_molecules"),
    "activity_molecules": ("public_molecule_id", "public_molecules"),
    "activity_molecule_parts": ("public_molecule_id", "public_molecules"),
    "structure_targets": ("public_target_id", "public_targets"),
    "activity_targets": ("public_target_id", "public_targets"),
    "activity_entries": ("public_activity_id", "public_activities"),
}


def _now() -> sa.Column:
    return sa.Column(
        "first_seen", sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False
    )


def _molecule_fk(name: str, *, nullable: bool) -> sa.Column:
    return sa.Column(
        name,
        sa.BigInteger(),
        sa.ForeignKey(f"{IDS}.public_molecules.public_molecule_id"),
        nullable=nullable,
    )


def upgrade() -> None:
    op.execute(f"CREATE SCHEMA IF NOT EXISTS {IDS}")
    op.create_table(
        "public_molecules",
        sa.Column("public_molecule_id", sa.BigInteger(), sa.Identity(), primary_key=True),
        sa.Column("registration_hash", sa.Text(), nullable=False, unique=True),
        sa.Column("standardization", sa.Text()),
        _now(),
        _molecule_fk("replaced_by", nullable=True),
        schema=IDS,
    )
    op.create_table(
        "public_molecule_sources",
        sa.Column("side", sa.Text(), primary_key=True),
        sa.Column("source", sa.Text(), primary_key=True),
        sa.Column("source_id", sa.Text(), primary_key=True),
        _molecule_fk("public_molecule_id", nullable=False),
        schema=IDS,
    )
    op.create_index(
        "ix_ids_public_molecule_sources_public_molecule_id",
        "public_molecule_sources",
        ["public_molecule_id"],
        schema=IDS,
    )
    op.create_table(
        "public_molecule_changes",
        sa.Column("public_molecule_change_id", sa.BigInteger(), sa.Identity(), primary_key=True),
        sa.Column("side", sa.Text(), nullable=False),
        sa.Column("source", sa.Text(), nullable=False),
        sa.Column("source_id", sa.Text(), nullable=False),
        _molecule_fk("old_public_molecule_id", nullable=False),
        _molecule_fk("new_public_molecule_id", nullable=False),
        sa.Column(
            "changed_at", sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False
        ),
        schema=IDS,
    )
    op.create_table(
        "public_targets",
        sa.Column("public_target_id", sa.BigInteger(), sa.Identity(), primary_key=True),
        sa.Column("sequence_set_md5", sa.String(32), nullable=False, unique=True),
        sa.Column("n_sequences", sa.Integer(), nullable=False),
        _now(),
        schema=IDS,
    )
    op.create_table(
        "public_activities",
        sa.Column("public_activity_id", sa.BigInteger(), sa.Identity(), primary_key=True),
        sa.Column("source", sa.Text(), nullable=False),
        sa.Column("source_key", sa.Text(), nullable=False),
        _now(),
        sa.UniqueConstraint("source", "source_key"),
        schema=IDS,
    )
    for table, (column, target) in COLUMNS.items():
        op.add_column(
            table,
            sa.Column(column, sa.BigInteger(), sa.ForeignKey(f"{IDS}.{target}.{column}")),
            schema=CORE,
        )
        op.create_index(f"ix_core_{table}_{column}", table, [column], schema=CORE)


def downgrade() -> None:
    for table, (column, _target) in COLUMNS.items():
        op.drop_index(f"ix_core_{table}_{column}", table, schema=CORE)
        op.drop_column(table, column, schema=CORE)
    for table in (
        "public_activities",
        "public_targets",
        "public_molecule_changes",
        "public_molecule_sources",
        "public_molecules",
    ):
        op.drop_table(table, schema=IDS)
    op.execute(f"DROP SCHEMA IF EXISTS {IDS}")
