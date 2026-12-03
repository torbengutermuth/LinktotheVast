"""Best entry link per ligand copy: target type, target rank, best-link flag (D4).

Revision ID: 0012
Revises: 0011
Create Date: 2026-12-03 14:00:00.000000
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0012"
down_revision: str | Sequence[str] | None = "0011"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

SCHEMA = "derived"
TABLE = "entry_link_details"
INDEX = "ix_derived_entry_link_details_best"


def upgrade() -> None:
    # Derived data, rebuilt by `link entries`.
    op.execute(f"TRUNCATE {SCHEMA}.entry_link_details, {SCHEMA}.entry_links")
    op.add_column(TABLE, sa.Column("target_type", sa.Text(), nullable=True), schema=SCHEMA)
    op.add_column(TABLE, sa.Column("target_rank", sa.SmallInteger(), nullable=True), schema=SCHEMA)
    op.add_column(
        TABLE,
        sa.Column("is_best_link", sa.Boolean(), server_default="false", nullable=False),
        schema=SCHEMA,
    )
    op.add_column(
        TABLE, sa.Column("n_best_targets", sa.SmallInteger(), nullable=True), schema=SCHEMA
    )
    op.create_index(
        INDEX,
        TABLE,
        ["structure_ligand_instance_id"],
        schema=SCHEMA,
        postgresql_where=sa.text("is_best_link"),
    )


def downgrade() -> None:
    op.drop_index(INDEX, table_name=TABLE, schema=SCHEMA)
    for name in ("n_best_targets", "is_best_link", "target_rank", "target_type"):
        op.drop_column(TABLE, name, schema=SCHEMA)
