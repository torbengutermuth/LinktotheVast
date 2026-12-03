"""PDBbind as a second activity source (D17): source columns, PDBbind IDs, nullable ChEMBL IDs.

- ``source`` (``chembl`` | ``pdbbind``, default ``chembl``) on activity
  molecules, molecule sources, targets, and entries, and as ``activity_source``
  on ``derived.entry_link_details``.
- Molecules are unique per (source, InChIKey), not per InChIKey.
- ``activity_molecule_sources`` gets its own key (``chembl_molregno`` becomes
  nullable and unique) and ``comp_id`` for PDBbind ligands.
- PDBbind targets have no ChEMBL target ID; ``sequence_set_md5`` identifies them.
- ``activity_entries.pdbbind_pdb_id``; exactly one of it and
  ``chembl_activity_id`` is set. Details without assay or molregno, with ``comp_id``.

Existing rows are all ChEMBL's and keep their values. Downgrading deletes the
PDBbind rows (the activity build must then run again).

Revision ID: 0014
Revises: 0013
Create Date: 2026-12-03 15:50:15.859894
"""

from collections.abc import Sequence

import sqlalchemy as sa
from alembic import op

revision: str = "0014"
down_revision: str | Sequence[str] | None = "0013"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

CORE, DERIVED = "core", "derived"
SOURCE_TABLES = (
    "activity_molecules",
    "activity_molecule_sources",
    "activity_targets",
    "activity_entries",
)
#: (schema, table, column) that become nullable.
NULLABLE = (
    (CORE, "activity_entries", "chembl_activity_id"),
    (CORE, "activity_entry_details", "activity_assay_id"),
    (CORE, "activity_entry_details", "chembl_molregno"),
    (CORE, "activity_molecule_sources", "chembl_molregno"),
    (CORE, "activity_targets", "chembl_tid"),
    (DERIVED, "entry_link_details", "chembl_activity_id"),
)
#: (schema, table, column, type) added without further constraints.
ADDED = (
    (CORE, "activity_entries", "pdbbind_pdb_id", sa.String(12)),
    (CORE, "activity_entry_details", "comp_id", sa.String(5)),
    (CORE, "activity_molecule_sources", "comp_id", sa.String(5)),
    (CORE, "activity_targets", "sequence_set_md5", sa.String(32)),
    (DERIVED, "entry_link_details", "pdbbind_pdb_id", sa.String(12)),
)
#: (table, columns) of new unique constraints in core (default names).
UNIQUE = (
    ("activity_entries", ["pdbbind_pdb_id"]),
    ("activity_molecule_sources", ["chembl_molregno"]),
    ("activity_molecule_sources", ["comp_id"]),
    ("activity_targets", ["sequence_set_md5"]),
)


def _source_column(name: str = "source") -> sa.Column:
    return sa.Column(name, sa.Text(), server_default="chembl", nullable=False)


def upgrade() -> None:
    for table in SOURCE_TABLES:
        op.add_column(table, _source_column(), schema=CORE)
    op.add_column("entry_link_details", _source_column("activity_source"), schema=DERIVED)
    for schema, table, column, type_ in ADDED:
        op.add_column(table, sa.Column(column, type_, nullable=True), schema=schema)

    # activity_molecule_sources: a key of its own instead of chembl_molregno.
    table = "activity_molecule_sources"
    op.add_column(
        table,
        sa.Column("activity_molecule_source_id", sa.BigInteger(), autoincrement=False),
        schema=CORE,
    )
    op.execute(
        f"UPDATE {CORE}.{table} t SET activity_molecule_source_id = n.id "
        f"FROM (SELECT chembl_molregno, row_number() OVER (ORDER BY chembl_molregno) AS id "
        f"      FROM {CORE}.{table}) n WHERE n.chembl_molregno = t.chembl_molregno"
    )
    op.alter_column(
        table, "activity_molecule_source_id", existing_type=sa.BigInteger(), nullable=False,
        schema=CORE,
    )  # fmt: skip
    op.drop_constraint(f"pk_{table}", table, schema=CORE, type_="primary")
    op.create_primary_key(f"pk_{table}", table, ["activity_molecule_source_id"], schema=CORE)
    # Only now: a primary key column cannot be nullable.
    for schema, table, column in NULLABLE:
        op.alter_column(table, column, existing_type=sa.BigInteger(), nullable=True, schema=schema)

    for table, columns in UNIQUE:
        op.create_unique_constraint(op.f(f"uq_{table}_{columns[0]}"), table, columns, schema=CORE)
    op.drop_constraint(
        op.f("uq_activity_molecules_inchikey"), "activity_molecules", schema=CORE, type_="unique"
    )
    op.create_index(
        op.f("ix_core_activity_molecules_inchikey"), "activity_molecules", ["inchikey"],
        schema=CORE,
    )  # fmt: skip
    op.create_unique_constraint(
        op.f("uq_activity_molecules_source"), "activity_molecules", ["source", "inchikey"],
        schema=CORE,
    )  # fmt: skip
    op.drop_constraint(
        op.f("uq_activity_targets_chembl_tid"), "activity_targets", schema=CORE, type_="unique"
    )
    op.create_unique_constraint(
        op.f("uq_activity_targets_chembl_tid"),
        "activity_targets",
        ["chembl_tid", "chembl_variant_id", "sequence_set_md5"],
        schema=CORE,
        postgresql_nulls_not_distinct=True,
    )
    op.create_check_constraint(
        op.f("ck_activity_entries_one_source_id"),
        "activity_entries",
        "(chembl_activity_id IS NULL) <> (pdbbind_pdb_id IS NULL)",
        schema=CORE,
    )
    op.create_index(
        "ix_derived_entry_link_details_pdbbind_pdb_id", "entry_link_details",
        ["pdbbind_pdb_id"], schema=DERIVED,
    )  # fmt: skip


def downgrade() -> None:
    # The PDBbind rows can't satisfy the ChEMBL-only constraints; the links depend on them.
    op.execute(f"DELETE FROM {DERIVED}.entry_link_details WHERE activity_source <> 'chembl'")
    op.execute(
        f"DELETE FROM {DERIVED}.entry_links WHERE entry_link_id NOT IN "
        f"(SELECT entry_link_id FROM {DERIVED}.entry_link_details)"
    )
    op.execute(
        f"TRUNCATE {DERIVED}.molecule_links, {DERIVED}.sequence_alignments, "
        f"{DERIVED}.sequence_matches, {DERIVED}.target_links"
    )
    op.execute(
        f"DELETE FROM {CORE}.activity_entry_details WHERE activity_entry_id IN "
        f"(SELECT activity_entry_id FROM {CORE}.activity_entries WHERE source <> 'chembl')"
    )
    for table in ("activity_entries", "activity_molecule_sources"):
        op.execute(f"DELETE FROM {CORE}.{table} WHERE source <> 'chembl'")
    op.execute(
        f"DELETE FROM {CORE}.activity_target_sequences WHERE activity_target_id IN "
        f"(SELECT activity_target_id FROM {CORE}.activity_targets WHERE source <> 'chembl')"
    )
    op.execute(f"DELETE FROM {CORE}.activity_targets WHERE source <> 'chembl'")
    pdbbind_molecules = (
        f"SELECT activity_molecule_id FROM {CORE}.activity_molecules WHERE source <> 'chembl'"
    )
    op.execute(
        f"DELETE FROM {CORE}.activity_molecule_part_stereoisomers WHERE activity_molecule_part_id "
        f"IN (SELECT activity_molecule_part_id FROM {CORE}.activity_molecule_parts "
        f"    WHERE activity_molecule_id IN ({pdbbind_molecules}))"
    )
    op.execute(
        f"DELETE FROM {CORE}.activity_molecule_parts "
        f"WHERE activity_molecule_id IN ({pdbbind_molecules})"
    )
    op.execute(f"DELETE FROM {CORE}.activity_molecules WHERE source <> 'chembl'")

    op.drop_index(
        "ix_derived_entry_link_details_pdbbind_pdb_id", table_name="entry_link_details",
        schema=DERIVED,
    )  # fmt: skip
    op.drop_constraint(
        op.f("ck_activity_entries_one_source_id"), "activity_entries", schema=CORE, type_="check"
    )
    op.drop_constraint(
        op.f("uq_activity_targets_chembl_tid"), "activity_targets", schema=CORE, type_="unique"
    )
    op.create_unique_constraint(
        op.f("uq_activity_targets_chembl_tid"),
        "activity_targets",
        ["chembl_tid", "chembl_variant_id"],
        schema=CORE,
        postgresql_nulls_not_distinct=True,
    )
    op.drop_constraint(
        op.f("uq_activity_molecules_source"), "activity_molecules", schema=CORE, type_="unique"
    )
    op.drop_index(
        op.f("ix_core_activity_molecules_inchikey"), table_name="activity_molecules", schema=CORE
    )
    op.create_unique_constraint(
        op.f("uq_activity_molecules_inchikey"), "activity_molecules", ["inchikey"], schema=CORE
    )
    for table, columns in UNIQUE:
        op.drop_constraint(op.f(f"uq_{table}_{columns[0]}"), table, schema=CORE, type_="unique")

    table = "activity_molecule_sources"
    op.drop_constraint(f"pk_{table}", table, schema=CORE, type_="primary")
    op.create_primary_key(f"pk_{table}", table, ["chembl_molregno"], schema=CORE)
    op.drop_column(table, "activity_molecule_source_id", schema=CORE)

    for schema, table, column in NULLABLE:
        op.alter_column(table, column, existing_type=sa.BigInteger(), nullable=False, schema=schema)
    for schema, table, column, _type in reversed(ADDED):
        op.drop_column(table, column, schema=schema)
    op.drop_column("entry_link_details", "activity_source", schema=DERIVED)
    for table in reversed(SOURCE_TABLES):
        op.drop_column(table, "source", schema=CORE)
