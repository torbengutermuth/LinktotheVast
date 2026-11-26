# Database layer

This package will own PostgreSQL connectivity, SQLAlchemy models, and shared
persistence helpers. The initial schema is expected to include activities,
targets, sequences, and molecules, with supporting structures, provenance,
molecule relationships, sequence alignments/mutations, and link-evidence
tables. See [`../../../docs/data-model.md`](../../../docs/data-model.md).

Schema changes will be managed through Alembic revisions in the repository's
`migrations/` directory. Models, connection setup, and migrations are not
implemented yet.
