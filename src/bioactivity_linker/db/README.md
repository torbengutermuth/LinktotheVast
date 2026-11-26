# Database layer

This package will own PostgreSQL connectivity, SQLAlchemy models, and shared
persistence helpers. The schema covers:

- source records;
- registered molecules and their links;
- unique sequences, targets, and their links;
- activity entries and structure entries;
- entry links;
- provenance (`source_releases`, `pipeline_runs`).

See [`../../../docs/data-model.md`](../../../docs/data-model.md).

SQLAlchemy models define the schema and back Alembic migrations in the
repository's `migrations/` directory. Bulk loads use `COPY` into per-source
staging schemas rather than ORM inserts. Models, connection setup, and
migrations are not implemented yet.
