"""UniProt accessions per public target (D21, 2026-12-10): ``ids.public_target_accessions``.

One row per (``VASTTAR``, sequence MD5, accession, side, source): the accessions
ChEMBL and BindingDB annotate to the activity targets' sequences, and SIFTS' mapping
of the PDB chains with a structure sequence. Filled by the core builds
(``ingestion/public_ids.py``); empty until the next ``build structure|activity``.

Revision ID: 0019
Revises: 0018
Create Date: 2026-12-10 12:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0019"
down_revision: str | Sequence[str] | None = "0018"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

IDS = "ids"
TABLE = "public_target_accessions"


def upgrade() -> None:
    op.create_table(
        TABLE,
        sa.Column("public_target_id", sa.BigInteger(), nullable=False),
        sa.Column("sequence_md5", sa.String(length=32), nullable=False),
        sa.Column("accession", sa.Text(), nullable=False),
        sa.Column("side", sa.Text(), nullable=False),
        sa.Column("source", sa.Text(), nullable=False),
        sa.Column("is_variant", sa.Boolean(), nullable=True),
        sa.ForeignKeyConstraint(
            ["public_target_id"],
            [f"{IDS}.public_targets.public_target_id"],
            name=op.f(f"fk_{TABLE}_public_target_id_public_targets"),
        ),
        sa.PrimaryKeyConstraint(
            "public_target_id",
            "sequence_md5",
            "accession",
            "side",
            "source",
            name=op.f(f"pk_{TABLE}"),
        ),
        schema=IDS,
    )
    op.create_index(f"ix_{IDS}_{TABLE}_accession", TABLE, ["accession"], schema=IDS)


def downgrade() -> None:
    op.drop_index(f"ix_{IDS}_{TABLE}_accession", table_name=TABLE, schema=IDS)
    op.drop_table(TABLE, schema=IDS)
