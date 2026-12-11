"""ChEMBL compounds and names for the explorer (2026-12-11).

- ``core.activity_chembl_molecules``: the ChEMBL family (parent and all its forms) of
  each kept ChEMBL source molecule, with name, type, phase, weight, SMILES, InChIKey.
- ``core.activity_molecule_names``: their preferred names and synonyms.

Filled by ``build activity``, so the explorer needs no ChEMBL database. Empty until the
next ``build activity``.

Revision ID: 0021
Revises: 0020
Create Date: 2026-12-11 11:00:00
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0021"
down_revision: str | Sequence[str] | None = "0020"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None


def upgrade() -> None:
    op.create_table(
        "activity_chembl_molecules",
        sa.Column(
            "activity_chembl_molecule_id", sa.BigInteger(), autoincrement=False, nullable=False
        ),
        sa.Column("chembl_molregno", sa.BigInteger(), nullable=False),
        sa.Column("chembl_id", sa.Text(), nullable=False),
        sa.Column("pref_name", sa.Text(), nullable=True),
        sa.Column("parent_molregno", sa.BigInteger(), nullable=True),
        sa.Column("molecule_type", sa.Text(), nullable=True),
        sa.Column("max_phase", sa.Numeric(), nullable=True),
        sa.Column("full_mwt", sa.Numeric(), nullable=True),
        sa.Column("smiles", sa.Text(), nullable=True),
        sa.Column("inchikey", sa.Text(), nullable=True),
        sa.PrimaryKeyConstraint(
            "activity_chembl_molecule_id", name=op.f("pk_activity_chembl_molecules")
        ),
        sa.UniqueConstraint(
            "chembl_molregno", name=op.f("uq_activity_chembl_molecules_chembl_molregno")
        ),
        schema="core",
    )
    op.create_index(
        op.f("ix_core_activity_chembl_molecules_parent_molregno"),
        "activity_chembl_molecules",
        ["parent_molregno"],
        unique=False,
        schema="core",
    )
    op.create_table(
        "activity_molecule_names",
        sa.Column(
            "activity_molecule_name_id", sa.BigInteger(), autoincrement=False, nullable=False
        ),
        sa.Column("activity_chembl_molecule_id", sa.BigInteger(), nullable=False),
        sa.Column("name", sa.Text(), nullable=False),
        sa.Column("name_type", sa.Text(), nullable=False),
        sa.ForeignKeyConstraint(
            ["activity_chembl_molecule_id"],
            ["core.activity_chembl_molecules.activity_chembl_molecule_id"],
            name=op.f(
                "fk_activity_molecule_names_activity_chembl_molecule_id_activity_chembl_molecules"
            ),
        ),
        sa.PrimaryKeyConstraint(
            "activity_molecule_name_id", name=op.f("pk_activity_molecule_names")
        ),
        schema="core",
    )
    op.create_index(
        op.f("ix_core_activity_molecule_names_activity_chembl_molecule_id"),
        "activity_molecule_names",
        ["activity_chembl_molecule_id"],
        unique=False,
        schema="core",
    )


def downgrade() -> None:
    op.drop_index(
        op.f("ix_core_activity_molecule_names_activity_chembl_molecule_id"),
        table_name="activity_molecule_names",
        schema="core",
    )
    op.drop_table("activity_molecule_names", schema="core")
    op.drop_index(
        op.f("ix_core_activity_chembl_molecules_parent_molregno"),
        table_name="activity_chembl_molecules",
        schema="core",
    )
    op.drop_table("activity_chembl_molecules", schema="core")
