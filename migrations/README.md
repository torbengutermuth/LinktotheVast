# Database migrations

Alembic migrations for the `core` and `derived` schemas of the `linker`
database. The URL comes from `DATABASE_URL` (`.env`); `alembic.ini` stores none.

```bash
uv run alembic upgrade head
uv run alembic revision --autogenerate -m "add molecules"
```

Staging schemas and the ChEMBL databases are rebuilt by the loaders and are
excluded from autogenerate (see `env.py`). See
[`../src/bioactivity_linker/db/README.md`](../src/bioactivity_linker/db/README.md).
