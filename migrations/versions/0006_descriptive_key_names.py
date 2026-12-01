"""Descriptive key names: every key column is <table singular>_id, everywhere.

Primary keys called ``id`` become e.g. ``structure_molecule_id``, and foreign
keys take the name of the key they point to (``structure_entries.molecule_id``
becomes ``structure_molecule_id``), so a column always says which table it
belongs to. Indexes and constraints are renamed to match the naming
convention. Only names change: no data is rewritten.

Revision ID: 0006
Revises: 0005
Create Date: 2026-12-01
"""

from collections.abc import Sequence

from alembic import op

revision: str = "0006"
down_revision: str | Sequence[str] | None = "0005"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None

SCHEMA = "core"

#: table → {old column: new column}
COLUMNS: dict[str, dict[str, str]] = {
    "structure_molecules": {"id": "structure_molecule_id"},
    "structure_molecule_parts": {
        "id": "structure_molecule_part_id",
        "molecule_id": "structure_molecule_id",
    },
    "structure_molecule_sources": {"molecule_id": "structure_molecule_id"},
    "structure_sequences": {"id": "structure_sequence_id"},
    "structure_targets": {"id": "structure_target_id"},
    "structure_target_sequences": {
        "target_id": "structure_target_id",
        "sequence_id": "structure_sequence_id",
    },
    "structure_entries": {
        "id": "structure_entry_id",
        "molecule_id": "structure_molecule_id",
        "target_id": "structure_target_id",
    },
    "activity_molecules": {"id": "activity_molecule_id"},
    "activity_molecule_parts": {
        "id": "activity_molecule_part_id",
        "molecule_id": "activity_molecule_id",
    },
    "activity_molecule_sources": {"molecule_id": "activity_molecule_id"},
    "activity_sequences": {"id": "activity_sequence_id"},
    "activity_targets": {"id": "activity_target_id"},
    "activity_target_sequences": {
        "target_id": "activity_target_id",
        "sequence_id": "activity_sequence_id",
    },
    "activity_documents": {"id": "activity_document_id"},
    "activity_assays": {
        "id": "activity_assay_id",
        "document_id": "activity_document_id",
        "target_id": "activity_target_id",
    },
    "activity_entries": {
        "id": "activity_entry_id",
        "molecule_id": "activity_molecule_id",
        "target_id": "activity_target_id",
    },
    "activity_entry_details": {
        "entry_id": "activity_entry_id",
        "assay_id": "activity_assay_id",
        "document_id": "activity_document_id",
    },
}
#: (old index name, new index name)
INDEXES = [
    ("ix_core_activity_assays_document_id", "ix_core_activity_assays_activity_document_id"),
    ("ix_core_activity_assays_target_id", "ix_core_activity_assays_activity_target_id"),
    ("ix_core_activity_entries_molecule_id", "ix_core_activity_entries_activity_molecule_id"),
    ("ix_core_activity_entries_target_id", "ix_core_activity_entries_activity_target_id"),
    ("ix_core_activity_entry_details_assay_id", "ix_core_activity_entry_details_activity_assay_id"),
    (
        "ix_core_activity_entry_details_document_id",
        "ix_core_activity_entry_details_activity_document_id",
    ),
    (
        "ix_core_activity_molecule_parts_molecule_id",
        "ix_core_activity_molecule_parts_activity_molecule_id",
    ),
    (
        "ix_core_activity_molecule_sources_molecule_id",
        "ix_core_activity_molecule_sources_activity_molecule_id",
    ),
    (
        "ix_core_activity_target_sequences_sequence_id",
        "ix_core_activity_target_sequences_activity_sequence_id",
    ),
    ("ix_core_structure_entries_molecule_id", "ix_core_structure_entries_structure_molecule_id"),
    ("ix_core_structure_entries_target_id", "ix_core_structure_entries_structure_target_id"),
    (
        "ix_core_structure_molecule_parts_molecule_id",
        "ix_core_structure_molecule_parts_structure_molecule_id",
    ),
    (
        "ix_core_structure_molecule_sources_molecule_id",
        "ix_core_structure_molecule_sources_structure_molecule_id",
    ),
    (
        "ix_core_structure_target_sequences_sequence_id",
        "ix_core_structure_target_sequences_structure_sequence_id",
    ),
]
#: (table, old constraint name, new constraint name): unique constraints and foreign keys
CONSTRAINTS = [
    (
        "activity_molecule_parts",
        "uq_activity_molecule_parts_molecule_id",
        "uq_activity_molecule_parts_activity_molecule_id",
    ),
    (
        "structure_molecule_parts",
        "uq_structure_molecule_parts_molecule_id",
        "uq_structure_molecule_parts_structure_molecule_id",
    ),
    (
        "activity_assays",
        "fk_activity_assays_document_id_activity_documents",
        "fk_activity_assays_activity_document_id_activity_documents",
    ),
    (
        "activity_assays",
        "fk_activity_assays_target_id_activity_targets",
        "fk_activity_assays_activity_target_id_activity_targets",
    ),
    (
        "activity_entries",
        "fk_activity_entries_molecule_id_activity_molecules",
        "fk_activity_entries_activity_molecule_id_activity_molecules",
    ),
    (
        "activity_entries",
        "fk_activity_entries_target_id_activity_targets",
        "fk_activity_entries_activity_target_id_activity_targets",
    ),
    (
        "activity_entry_details",
        "fk_activity_entry_details_assay_id_activity_assays",
        "fk_activity_entry_details_activity_assay_id_activity_assays",
    ),
    (
        "activity_entry_details",
        "fk_activity_entry_details_document_id_activity_documents",
        "fk_activity_entry_details_activity_document_id_activity_3854",
    ),
    (
        "activity_entry_details",
        "fk_activity_entry_details_entry_id_activity_entries",
        "fk_activity_entry_details_activity_entry_id_activity_entries",
    ),
    (
        "activity_molecule_parts",
        "fk_activity_molecule_parts_molecule_id_activity_molecules",
        "fk_activity_molecule_parts_activity_molecule_id_activit_9c9d",
    ),
    (
        "activity_molecule_sources",
        "fk_activity_molecule_sources_molecule_id_activity_molecules",
        "fk_activity_molecule_sources_activity_molecule_id_activ_b3ed",
    ),
    (
        "activity_target_sequences",
        "fk_activity_target_sequences_sequence_id_activity_sequences",
        "fk_activity_target_sequences_activity_sequence_id_activ_253f",
    ),
    (
        "activity_target_sequences",
        "fk_activity_target_sequences_target_id_activity_targets",
        "fk_activity_target_sequences_activity_target_id_activit_f1a4",
    ),
    (
        "structure_entries",
        "fk_structure_entries_molecule_id_structure_molecules",
        "fk_structure_entries_structure_molecule_id_structure_molecules",
    ),
    (
        "structure_entries",
        "fk_structure_entries_target_id_structure_targets",
        "fk_structure_entries_structure_target_id_structure_targets",
    ),
    (
        "structure_molecule_parts",
        "fk_structure_molecule_parts_molecule_id_structure_molecules",
        "fk_structure_molecule_parts_structure_molecule_id_struc_27d6",
    ),
    (
        "structure_molecule_sources",
        "fk_structure_molecule_sources_molecule_id_structure_molecules",
        "fk_structure_molecule_sources_structure_molecule_id_str_18bf",
    ),
    (
        "structure_target_sequences",
        "fk_structure_target_sequences_sequence_id_structure_sequences",
        "fk_structure_target_sequences_structure_sequence_id_str_4e5d",
    ),
    (
        "structure_target_sequences",
        "fk_structure_target_sequences_target_id_structure_targets",
        "fk_structure_target_sequences_structure_target_id_struc_60a2",
    ),
]


def _rename(*, forward: bool) -> None:
    for table, columns in COLUMNS.items():
        for old, new in columns.items():
            source, target = (old, new) if forward else (new, old)
            op.execute(f"ALTER TABLE {SCHEMA}.{table} RENAME COLUMN {source} TO {target}")
    for old, new in INDEXES:
        source, target = (old, new) if forward else (new, old)
        op.execute(f"ALTER INDEX {SCHEMA}.{source} RENAME TO {target}")
    for table, old, new in CONSTRAINTS:
        source, target = (old, new) if forward else (new, old)
        op.execute(f"ALTER TABLE {SCHEMA}.{table} RENAME CONSTRAINT {source} TO {target}")


def upgrade() -> None:
    _rename(forward=True)


def downgrade() -> None:
    _rename(forward=False)
