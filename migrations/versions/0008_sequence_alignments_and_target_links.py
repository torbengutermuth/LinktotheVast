"""Sequence alignments, sequence matches, target links (D3), run info, structure chains.

Revision ID: 0008
Revises: 0007
Create Date: 2026-12-02
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0008"
down_revision: str | Sequence[str] | None = "0007"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None


def upgrade() -> None:
    op.create_table(
        "structure_chains",
        sa.Column("pdb_id", sa.String(length=12), nullable=False),
        sa.Column("asym_id", sa.Text(), nullable=False),
        sa.Column("auth_asym_id", sa.Text(), nullable=False),
        sa.Column("entity_id", sa.Text(), nullable=True),
        sa.Column("polymer_type", sa.Text(), nullable=True),
        sa.Column("structure_sequence_id", sa.BigInteger(), nullable=True),
        sa.Column("organisms", sa.Text(), nullable=True),
        sa.Column("taxonomy_ids", sa.Text(), nullable=True),
        sa.ForeignKeyConstraint(
            ["structure_sequence_id"],
            ["core.structure_sequences.structure_sequence_id"],
            name=op.f("fk_structure_chains_structure_sequence_id_structure_sequences"),
        ),
        sa.PrimaryKeyConstraint("pdb_id", "asym_id", name=op.f("pk_structure_chains")),
        sa.UniqueConstraint("pdb_id", "auth_asym_id", name=op.f("uq_structure_chains_pdb_id")),
        schema="core",
    )
    op.create_index(
        op.f("ix_core_structure_chains_structure_sequence_id"),
        "structure_chains",
        ["structure_sequence_id"],
        unique=False,
        schema="core",
    )
    op.create_table(
        "run_info",
        sa.Column("component", sa.Text(), nullable=False),
        sa.Column("key", sa.Text(), nullable=False),
        sa.Column("value", sa.Text(), nullable=True),
        sa.PrimaryKeyConstraint("component", "key", name=op.f("pk_run_info")),
        schema="derived",
    )
    op.create_table(
        "sequence_alignments",
        sa.Column("structure_sequence_id", sa.BigInteger(), nullable=False),
        sa.Column("activity_sequence_id", sa.BigInteger(), nullable=False),
        sa.Column("hsp_index", sa.SmallInteger(), nullable=False),
        sa.Column("identity", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("n_identical", sa.Integer(), nullable=False),
        sa.Column("alignment_length", sa.Integer(), nullable=False),
        sa.Column("n_mismatches", sa.Integer(), nullable=False),
        sa.Column("n_gap_opens", sa.Integer(), nullable=False),
        sa.Column("n_gaps", sa.Integer(), nullable=False),
        sa.Column("structure_start", sa.Integer(), nullable=False),
        sa.Column("structure_end", sa.Integer(), nullable=False),
        sa.Column("activity_start", sa.Integer(), nullable=False),
        sa.Column("activity_end", sa.Integer(), nullable=False),
        sa.Column("evalue", sa.Float(), nullable=False),
        sa.Column("bit_score", sa.Float(), nullable=False),
        sa.Column("score", sa.Integer(), nullable=False),
        sa.Column("btop", sa.Text(), nullable=True),
        sa.ForeignKeyConstraint(
            ["activity_sequence_id"],
            ["core.activity_sequences.activity_sequence_id"],
            name=op.f("fk_sequence_alignments_activity_sequence_id_activity_sequences"),
        ),
        sa.ForeignKeyConstraint(
            ["structure_sequence_id"],
            ["core.structure_sequences.structure_sequence_id"],
            name=op.f("fk_sequence_alignments_structure_sequence_id_structure__ad35"),
        ),
        sa.PrimaryKeyConstraint(
            "structure_sequence_id",
            "activity_sequence_id",
            "hsp_index",
            name=op.f("pk_sequence_alignments"),
        ),
        schema="derived",
    )
    op.create_index(
        "ix_derived_sequence_alignments_activity_sequence_id",
        "sequence_alignments",
        ["activity_sequence_id"],
        unique=False,
        schema="derived",
    )
    op.create_table(
        "sequence_matches",
        sa.Column("structure_sequence_id", sa.BigInteger(), nullable=False),
        sa.Column("activity_sequence_id", sa.BigInteger(), nullable=False),
        sa.Column("identity", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("alignment_length", sa.Integer(), nullable=False),
        sa.Column("n_mismatches", sa.Integer(), nullable=False),
        sa.Column("n_gaps", sa.Integer(), nullable=False),
        sa.Column("structure_coverage", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("activity_coverage", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("shorter_coverage", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("evalue", sa.Float(), nullable=False),
        sa.Column("bit_score", sa.Float(), nullable=False),
        sa.Column("n_hsps", sa.SmallInteger(), nullable=False),
        sa.Column("is_linked", sa.Boolean(), server_default="false", nullable=False),
        sa.Column("is_best_for_structure", sa.Boolean(), server_default="false", nullable=False),
        sa.Column("is_best_for_activity", sa.Boolean(), server_default="false", nullable=False),
        sa.ForeignKeyConstraint(
            ["activity_sequence_id"],
            ["core.activity_sequences.activity_sequence_id"],
            name=op.f("fk_sequence_matches_activity_sequence_id_activity_sequences"),
        ),
        sa.ForeignKeyConstraint(
            ["structure_sequence_id"],
            ["core.structure_sequences.structure_sequence_id"],
            name=op.f("fk_sequence_matches_structure_sequence_id_structure_sequences"),
        ),
        sa.PrimaryKeyConstraint(
            "structure_sequence_id", "activity_sequence_id", name=op.f("pk_sequence_matches")
        ),
        schema="derived",
    )
    op.create_index(
        "ix_derived_sequence_matches_activity_sequence_id",
        "sequence_matches",
        ["activity_sequence_id"],
        unique=False,
        schema="derived",
    )
    op.create_index(
        "ix_derived_sequence_matches_linked",
        "sequence_matches",
        ["structure_sequence_id", "activity_sequence_id"],
        unique=False,
        schema="derived",
        postgresql_where=sa.text("is_linked"),
    )
    op.create_table(
        "target_links",
        sa.Column("structure_target_id", sa.BigInteger(), nullable=False),
        sa.Column("activity_target_id", sa.BigInteger(), nullable=False),
        sa.Column("best_identity", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("best_coverage", sa.Numeric(precision=6, scale=3), nullable=False),
        sa.Column("best_evalue", sa.Float(), nullable=False),
        sa.Column("best_bit_score", sa.Float(), nullable=False),
        sa.Column("best_structure_sequence_id", sa.BigInteger(), nullable=False),
        sa.Column("best_activity_sequence_id", sa.BigInteger(), nullable=False),
        sa.Column("n_sequence_pairs", sa.Integer(), nullable=False),
        sa.Column("n_linked_structure_sequences", sa.Integer(), nullable=False),
        sa.Column("n_linked_activity_sequences", sa.Integer(), nullable=False),
        sa.Column("n_structure_sequences", sa.Integer(), nullable=False),
        sa.Column("n_activity_sequences", sa.Integer(), nullable=False),
        sa.ForeignKeyConstraint(
            ["activity_target_id"],
            ["core.activity_targets.activity_target_id"],
            name=op.f("fk_target_links_activity_target_id_activity_targets"),
        ),
        sa.ForeignKeyConstraint(
            ["best_activity_sequence_id"],
            ["core.activity_sequences.activity_sequence_id"],
            name=op.f("fk_target_links_best_activity_sequence_id_activity_sequences"),
        ),
        sa.ForeignKeyConstraint(
            ["best_structure_sequence_id"],
            ["core.structure_sequences.structure_sequence_id"],
            name=op.f("fk_target_links_best_structure_sequence_id_structure_sequences"),
        ),
        sa.ForeignKeyConstraint(
            ["structure_target_id"],
            ["core.structure_targets.structure_target_id"],
            name=op.f("fk_target_links_structure_target_id_structure_targets"),
        ),
        sa.PrimaryKeyConstraint(
            "structure_target_id", "activity_target_id", name=op.f("pk_target_links")
        ),
        schema="derived",
    )
    op.create_index(
        "ix_derived_target_links_activity_target_id",
        "target_links",
        ["activity_target_id"],
        unique=False,
        schema="derived",
    )


def downgrade() -> None:
    op.drop_index(
        "ix_derived_target_links_activity_target_id", table_name="target_links", schema="derived"
    )
    op.drop_table("target_links", schema="derived")
    op.drop_index(
        "ix_derived_sequence_matches_linked",
        table_name="sequence_matches",
        schema="derived",
        postgresql_where=sa.text("is_linked"),
    )
    op.drop_index(
        "ix_derived_sequence_matches_activity_sequence_id",
        table_name="sequence_matches",
        schema="derived",
    )
    op.drop_table("sequence_matches", schema="derived")
    op.drop_index(
        "ix_derived_sequence_alignments_activity_sequence_id",
        table_name="sequence_alignments",
        schema="derived",
    )
    op.drop_table("sequence_alignments", schema="derived")
    op.drop_table("run_info", schema="derived")
    op.drop_index(
        op.f("ix_core_structure_chains_structure_sequence_id"),
        table_name="structure_chains",
        schema="core",
    )
    op.drop_table("structure_chains", schema="core")
