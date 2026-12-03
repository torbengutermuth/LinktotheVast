"""Entry link details: merged identity and bit score, completeness, site coverage (D4).

Revision ID: 0011
Revises: 0010
Create Date: 2026-12-03 12:00:00.000000
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0011"
down_revision: str | Sequence[str] | None = "0010"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

SCHEMA = "derived"
TABLE = "entry_link_details"
#: (name, type, nullable)
COLUMNS = [
    ("best_pair_identity", sa.Numeric(6, 3), False),
    ("bit_score", sa.Float(), False),
    ("n_matched_structure_sequences", sa.SmallInteger(), False),
    ("n_structure_sequences", sa.SmallInteger(), False),
    ("n_matched_activity_sequences", sa.SmallInteger(), False),
    ("n_activity_sequences", sa.SmallInteger(), False),
    ("compared_pairs", sa.Text(), False),
    ("site_coverage", sa.Numeric(4, 3), True),
]


def upgrade() -> None:
    # The entry links are derived data, rebuilt by `link entries`; empty them so the
    # new columns can be NOT NULL.
    op.execute(f"TRUNCATE {SCHEMA}.entry_link_details, {SCHEMA}.entry_links")
    for name, type_, nullable in COLUMNS:
        op.add_column(TABLE, sa.Column(name, type_, nullable=nullable), schema=SCHEMA)


def downgrade() -> None:
    for name, _type, _nullable in reversed(COLUMNS):
        op.drop_column(TABLE, name, schema=SCHEMA)
