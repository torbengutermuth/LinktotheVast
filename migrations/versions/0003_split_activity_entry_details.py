"""Split activity_entries into activity_entries and activity_entry_details.

``activity_entries`` keeps only what linking needs (id, ChEMBL activity ID,
molecule, target); everything else moves to ``activity_entry_details`` (1:1 by
``entry_id``). Existing rows are moved, not dropped.

Also removes the sequence that 0002 attached to
``activity_molecule_sources.chembl_molregno``: it holds ChEMBL's IDs, which must
never be generated.

Revision ID: 0003
Revises: 0002
Create Date: 2026-12-01
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0003"
down_revision: str | Sequence[str] | None = "0002"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

SCHEMA = "core"

#: Columns moving from activity_entries to activity_entry_details, in order.
DETAIL_COLUMNS: list[tuple[str, sa.types.TypeEngine, bool]] = [
    ("assay_id", sa.BigInteger(), False),
    ("document_id", sa.BigInteger(), True),
    ("chembl_molregno", sa.BigInteger(), False),
    ("chembl_record_id", sa.BigInteger(), True),
    ("type", sa.Text(), True),
    ("relation", sa.Text(), True),
    ("value", sa.Numeric(), True),
    ("upper_value", sa.Numeric(), True),
    ("units", sa.Text(), True),
    ("text_value", sa.Text(), True),
    ("standard_type", sa.Text(), True),
    ("standard_relation", sa.Text(), True),
    ("standard_value", sa.Numeric(), True),
    ("standard_upper_value", sa.Numeric(), True),
    ("standard_units", sa.Text(), True),
    ("standard_text_value", sa.Text(), True),
    ("standard_flag", sa.SmallInteger(), True),
    ("pchembl_value", sa.Numeric(), True),
    ("uo_units", sa.Text(), True),
    ("qudt_units", sa.Text(), True),
    ("bao_endpoint", sa.Text(), True),
    ("activity_comment", sa.Text(), True),
    ("data_validity_comment", sa.Text(), True),
    ("data_validity_description", sa.Text(), True),
    ("potential_duplicate", sa.SmallInteger(), True),
    ("action_type", sa.Text(), True),
    ("modality", sa.Text(), True),
    ("toid", sa.Integer(), True),
    ("src_id", sa.Integer(), True),
]
NAMES = ", ".join(name for name, _type, _nullable in DETAIL_COLUMNS)
#: (index column, referenced table) for the indexed/foreign-key detail columns.
FOREIGN_KEYS = [("assay_id", "activity_assays"), ("document_id", "activity_documents")]
INDEXED = ["assay_id", "document_id", "standard_type"]
MOLREGNO_SEQUENCE = "activity_molecule_sources_chembl_molregno_seq"


def upgrade() -> None:
    op.create_table(
        "activity_entry_details",
        sa.Column("entry_id", sa.BigInteger(), nullable=False),
        *(sa.Column(name, type_, nullable=nullable) for name, type_, nullable in DETAIL_COLUMNS),
        sa.ForeignKeyConstraint(
            ["entry_id"],
            [f"{SCHEMA}.activity_entries.id"],
            name=op.f("fk_activity_entry_details_entry_id_activity_entries"),
        ),
        *(
            sa.ForeignKeyConstraint(
                [column],
                [f"{SCHEMA}.{table}.id"],
                name=op.f(f"fk_activity_entry_details_{column}_{table}"),
            )
            for column, table in FOREIGN_KEYS
        ),
        sa.PrimaryKeyConstraint("entry_id", name=op.f("pk_activity_entry_details")),
        schema=SCHEMA,
    )
    op.execute(
        f"INSERT INTO {SCHEMA}.activity_entry_details (entry_id, {NAMES}) "
        f"SELECT id, {NAMES} FROM {SCHEMA}.activity_entries"
    )
    for column in INDEXED:
        op.create_index(
            op.f(f"ix_core_activity_entry_details_{column}"),
            "activity_entry_details",
            [column],
            unique=False,
            schema=SCHEMA,
        )
        op.drop_index(
            op.f(f"ix_core_activity_entries_{column}"),
            table_name="activity_entries",
            schema=SCHEMA,
        )
    for column, table in FOREIGN_KEYS:
        op.drop_constraint(
            op.f(f"fk_activity_entries_{column}_{table}"),
            "activity_entries",
            schema=SCHEMA,
            type_="foreignkey",
        )
    for name, _type, _nullable in DETAIL_COLUMNS:
        op.drop_column("activity_entries", name, schema=SCHEMA)

    op.execute(
        f"ALTER TABLE {SCHEMA}.activity_molecule_sources ALTER COLUMN chembl_molregno DROP DEFAULT"
    )
    op.execute(f"DROP SEQUENCE IF EXISTS {SCHEMA}.{MOLREGNO_SEQUENCE}")


def downgrade() -> None:
    # The molregno sequence of 0002 was a mistake and is not recreated.
    for name, type_, _nullable in DETAIL_COLUMNS:
        op.add_column("activity_entries", sa.Column(name, type_, nullable=True), schema=SCHEMA)
    assignments = ", ".join(f"{name} = d.{name}" for name, _t, _n in DETAIL_COLUMNS)
    op.execute(
        f"UPDATE {SCHEMA}.activity_entries e SET {assignments} "
        f"FROM {SCHEMA}.activity_entry_details d WHERE d.entry_id = e.id"
    )
    for name, _type, nullable in DETAIL_COLUMNS:
        if not nullable:
            op.alter_column("activity_entries", name, nullable=False, schema=SCHEMA)
    for column, table in FOREIGN_KEYS:
        op.create_foreign_key(
            op.f(f"fk_activity_entries_{column}_{table}"),
            "activity_entries",
            table,
            [column],
            ["id"],
            source_schema=SCHEMA,
            referent_schema=SCHEMA,
        )
    for column in INDEXED:
        op.create_index(
            op.f(f"ix_core_activity_entries_{column}"),
            "activity_entries",
            [column],
            unique=False,
            schema=SCHEMA,
        )
    op.drop_table("activity_entry_details", schema=SCHEMA)
