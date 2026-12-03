"""Variant targets: name and variant number (D16).

Revision ID: 0009
Revises: 0008
Create Date: 2026-12-03 09:00:00.000000
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0009"
down_revision: str | Sequence[str] | None = "0008"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

SCHEMA = "core"
TABLE = "activity_targets"


def upgrade() -> None:
    op.add_column(TABLE, sa.Column("name", sa.Text(), nullable=True), schema=SCHEMA)
    op.add_column(
        TABLE, sa.Column("variant_number", sa.SmallInteger(), nullable=True), schema=SCHEMA
    )
    # Existing rows until the next `build activity`: ChEMBL's name for every target.
    op.execute(f"UPDATE {SCHEMA}.{TABLE} SET name = pref_name")


def downgrade() -> None:
    op.drop_column(TABLE, "variant_number", schema=SCHEMA)
    op.drop_column(TABLE, "name", schema=SCHEMA)
