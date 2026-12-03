"""Entry link details: the ligand copy's ligand-of-interest and covalent flags.

Revision ID: 0013
Revises: 0012
Create Date: 2026-12-03 16:00:00.000000
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0013"
down_revision: str | Sequence[str] | None = "0012"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

SCHEMA = "derived"
TABLE = "entry_link_details"
COLUMNS = ("is_subject_of_investigation", "is_covalent")


def upgrade() -> None:
    for name in COLUMNS:
        op.add_column(TABLE, sa.Column(name, sa.Boolean(), nullable=True), schema=SCHEMA)
    # Existing links: copy the flags from their ligand copy (no new `link entries` needed).
    op.execute(
        f"UPDATE {SCHEMA}.{TABLE} d "
        "SET is_subject_of_investigation = i.is_subject_of_investigation, "
        "is_covalent = i.is_covalent "
        "FROM core.structure_ligand_instances i "
        "WHERE i.structure_ligand_instance_id = d.structure_ligand_instance_id"
    )


def downgrade() -> None:
    for name in reversed(COLUMNS):
        op.drop_column(TABLE, name, schema=SCHEMA)
