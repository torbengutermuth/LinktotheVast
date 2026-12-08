"""BindingDB as a third activity source (D18).

- ``activity_documents``: ``source``, ``bindingdb_entry_doi`` (a BindingDB
  curation set, unique), ``chembl_doc_id`` nullable.
- ``activity_entries.bindingdb_reactant_set_id`` (indexed, not unique: one entry
  per measurement type of a reactant set); exactly one of the three source IDs
  is set.
- ``activity_entry_details.bindingdb_monomer_id``,
  ``activity_molecule_sources.bindingdb_monomer_id`` (unique).
- ``activity_targets``: one unique constraint over (source, ChEMBL target,
  variant, sequence set, name) replaces the ChEMBL one and the unique sequence
  set, which BindingDB targets share with PDBbind's and with each other (one
  BindingDB target per name and sequence set).
- ``derived.entry_link_details.bindingdb_reactant_set_id``.

Existing rows keep their values. Downgrading deletes the BindingDB rows (the
activity build must then run again).

Revision ID: 0015
Revises: 0014
Create Date: 2026-12-08 07:01:45.744227
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0015"
down_revision: str | Sequence[str] | None = "0014"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

CORE, DERIVED = "core", "derived"
#: (schema, table, column) added as nullable BIGINT.
ADDED = (
    (CORE, "activity_entries", "bindingdb_reactant_set_id"),
    (CORE, "activity_entry_details", "bindingdb_monomer_id"),
    (CORE, "activity_molecule_sources", "bindingdb_monomer_id"),
    (DERIVED, "entry_link_details", "bindingdb_reactant_set_id"),
)
TWO_SOURCES = "(chembl_activity_id IS NULL) <> (pdbbind_pdb_id IS NULL)"
THREE_SOURCES = "num_nonnulls(chembl_activity_id, pdbbind_pdb_id, bindingdb_reactant_set_id) = 1"


def upgrade() -> None:
    op.add_column(
        "activity_documents",
        sa.Column("source", sa.Text(), server_default="chembl", nullable=False),
        schema=CORE,
    )
    op.add_column("activity_documents", sa.Column("bindingdb_entry_doi", sa.Text()), schema=CORE)
    op.alter_column(
        "activity_documents", "chembl_doc_id", existing_type=sa.BigInteger(), nullable=True,
        schema=CORE,
    )  # fmt: skip
    op.create_unique_constraint(
        op.f("uq_activity_documents_bindingdb_entry_doi"), "activity_documents",
        ["bindingdb_entry_doi"], schema=CORE,
    )  # fmt: skip
    for schema, table, column in ADDED:
        op.add_column(table, sa.Column(column, sa.BigInteger()), schema=schema)
    op.create_index(
        op.f("ix_core_activity_entries_bindingdb_reactant_set_id"), "activity_entries",
        ["bindingdb_reactant_set_id"], schema=CORE,
    )  # fmt: skip
    op.create_unique_constraint(
        op.f("uq_activity_molecule_sources_bindingdb_monomer_id"), "activity_molecule_sources",
        ["bindingdb_monomer_id"], schema=CORE,
    )  # fmt: skip
    op.drop_constraint(
        op.f("ck_activity_entries_one_source_id"), "activity_entries", schema=CORE, type_="check"
    )
    op.create_check_constraint(
        op.f("ck_activity_entries_one_source_id"), "activity_entries", THREE_SOURCES, schema=CORE
    )

    op.drop_constraint(
        op.f("uq_activity_targets_chembl_tid"), "activity_targets", schema=CORE, type_="unique"
    )
    op.drop_constraint(
        op.f("uq_activity_targets_sequence_set_md5"), "activity_targets", schema=CORE,
        type_="unique",
    )  # fmt: skip
    op.create_index(
        op.f("ix_core_activity_targets_sequence_set_md5"), "activity_targets",
        ["sequence_set_md5"], schema=CORE,
    )  # fmt: skip
    op.create_unique_constraint(
        op.f("uq_activity_targets_source"),
        "activity_targets",
        ["source", "chembl_tid", "chembl_variant_id", "sequence_set_md5", "name"],
        schema=CORE,
        postgresql_nulls_not_distinct=True,
    )
    op.create_index(
        "ix_derived_entry_link_details_bindingdb_reactant_set_id", "entry_link_details",
        ["bindingdb_reactant_set_id"], schema=DERIVED,
    )  # fmt: skip


def downgrade() -> None:
    # The BindingDB rows can't satisfy the older constraints; the links depend on them.
    op.execute(f"DELETE FROM {DERIVED}.entry_link_details WHERE activity_source = 'bindingdb'")
    op.execute(
        f"DELETE FROM {DERIVED}.entry_links WHERE entry_link_id NOT IN "
        f"(SELECT entry_link_id FROM {DERIVED}.entry_link_details)"
    )
    op.execute(
        f"TRUNCATE {DERIVED}.molecule_links, {DERIVED}.sequence_alignments, "
        f"{DERIVED}.sequence_matches, {DERIVED}.target_links"
    )
    entries = f"SELECT activity_entry_id FROM {CORE}.activity_entries WHERE source = 'bindingdb'"
    op.execute(f"DELETE FROM {CORE}.activity_entry_details WHERE activity_entry_id IN ({entries})")
    for table in ("activity_entries", "activity_molecule_sources", "activity_documents"):
        op.execute(f"DELETE FROM {CORE}.{table} WHERE source = 'bindingdb'")
    op.execute(
        f"DELETE FROM {CORE}.activity_target_sequences WHERE activity_target_id IN "
        f"(SELECT activity_target_id FROM {CORE}.activity_targets WHERE source = 'bindingdb')"
    )
    op.execute(f"DELETE FROM {CORE}.activity_targets WHERE source = 'bindingdb'")
    molecules = (
        f"SELECT activity_molecule_id FROM {CORE}.activity_molecules WHERE source = 'bindingdb'"
    )
    op.execute(
        f"DELETE FROM {CORE}.activity_molecule_part_stereoisomers WHERE activity_molecule_part_id "
        f"IN (SELECT activity_molecule_part_id FROM {CORE}.activity_molecule_parts "
        f"    WHERE activity_molecule_id IN ({molecules}))"
    )
    op.execute(
        f"DELETE FROM {CORE}.activity_molecule_parts WHERE activity_molecule_id IN ({molecules})"
    )
    op.execute(f"DELETE FROM {CORE}.activity_molecules WHERE source = 'bindingdb'")

    op.drop_index(
        "ix_derived_entry_link_details_bindingdb_reactant_set_id", table_name="entry_link_details",
        schema=DERIVED,
    )  # fmt: skip
    op.drop_constraint(
        op.f("uq_activity_targets_source"), "activity_targets", schema=CORE, type_="unique"
    )
    op.drop_index(
        op.f("ix_core_activity_targets_sequence_set_md5"), table_name="activity_targets",
        schema=CORE,
    )  # fmt: skip
    op.create_unique_constraint(
        op.f("uq_activity_targets_sequence_set_md5"), "activity_targets", ["sequence_set_md5"],
        schema=CORE,
    )  # fmt: skip
    op.create_unique_constraint(
        op.f("uq_activity_targets_chembl_tid"),
        "activity_targets",
        ["chembl_tid", "chembl_variant_id", "sequence_set_md5"],
        schema=CORE,
        postgresql_nulls_not_distinct=True,
    )
    op.drop_constraint(
        op.f("ck_activity_entries_one_source_id"), "activity_entries", schema=CORE, type_="check"
    )
    op.create_check_constraint(
        op.f("ck_activity_entries_one_source_id"), "activity_entries", TWO_SOURCES, schema=CORE
    )
    op.drop_constraint(
        op.f("uq_activity_molecule_sources_bindingdb_monomer_id"), "activity_molecule_sources",
        schema=CORE, type_="unique",
    )  # fmt: skip
    op.drop_index(
        op.f("ix_core_activity_entries_bindingdb_reactant_set_id"), table_name="activity_entries",
        schema=CORE,
    )  # fmt: skip
    for schema, table, column in reversed(ADDED):
        op.drop_column(table, column, schema=schema)
    op.drop_constraint(
        op.f("uq_activity_documents_bindingdb_entry_doi"), "activity_documents", schema=CORE,
        type_="unique",
    )  # fmt: skip
    op.alter_column(
        "activity_documents", "chembl_doc_id", existing_type=sa.BigInteger(), nullable=False,
        schema=CORE,
    )  # fmt: skip
    op.drop_column("activity_documents", "bindingdb_entry_doi", schema=CORE)
    op.drop_column("activity_documents", "source", schema=CORE)
