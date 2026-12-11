"""Chained HSPs (D3 amendment, 2026-12-11) and the flag for sites outside the match.

- ``derived.sequence_alignments.is_chained``: the HSP is part of its pair's chain of
  collinear HSPs (``sequences/hsp_chain.py``).
- ``derived.sequence_matches``: ``n_identical``, ``n_chained_hsps``,
  ``best_hsp_identity``, ``best_hsp_shorter_coverage``; identity and coverage are now
  the chain's.
- ``derived.entry_link_details.site_outside_match``: ``site_coverage`` is 0.

The new columns stay empty until ``link sequences --reload-only``, ``link targets`` and
``link entries`` run again.

Revision ID: 0020
Revises: 0019
Create Date: 2026-12-11 12:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0020"
down_revision: str | Sequence[str] | None = "0019"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

DERIVED = "derived"


def upgrade() -> None:
    op.add_column(
        "sequence_alignments",
        sa.Column("is_chained", sa.Boolean(), server_default="false", nullable=False),
        schema=DERIVED,
    )
    for name, type_ in (
        ("n_identical", sa.Integer()),
        ("n_chained_hsps", sa.SmallInteger()),
        ("best_hsp_identity", sa.Numeric(6, 3)),
        ("best_hsp_shorter_coverage", sa.Numeric(6, 3)),
    ):
        op.add_column("sequence_matches", sa.Column(name, type_, nullable=True), schema=DERIVED)
    op.add_column(
        "entry_link_details",
        sa.Column("site_outside_match", sa.Boolean(), nullable=True),
        schema=DERIVED,
    )


def downgrade() -> None:
    op.drop_column("entry_link_details", "site_outside_match", schema=DERIVED)
    for name in ("best_hsp_shorter_coverage", "best_hsp_identity", "n_chained_hsps", "n_identical"):
        op.drop_column("sequence_matches", name, schema=DERIVED)
    op.drop_column("sequence_alignments", "is_chained", schema=DERIVED)
