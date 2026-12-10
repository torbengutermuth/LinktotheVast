# Database layer

PostgreSQL connectivity, URL helpers, and the declarative base for the
`core` and `derived` schemas. The layout is decision D6a in
[`../../../docs/decisions.md`](../../../docs/decisions.md):

| Database / schema | Managed by |
| --- | --- |
| `linker.pdb_staging` | `load pdb` (rebuilt per load, not migrated) |
| `linker.pdbbind_staging`, `linker.bindingdb_staging`, `linker.uniprot_staging` | `load pdbbind`, `load bindingdb`, `load uniprot` (rebuilt per load, not migrated) |
| `linker.core`, `linker.derived`, `linker.ids` | Alembic, from the models in `models.py` |
| `chembl_<version>` | `load chembl` (restored from EBI's dump, tables in topic schemas `molecule`, `target`, `assay`, `activity`, `drug`, `document`, `meta`) |

- [`engine.py`](engine.py): `make_engine(url, search_path=...)` points
  unqualified table names at one schema, so the same table definitions load
  into SQLite or any PostgreSQL schema. `with_database`, `redact`, and
  `admin_engine` handle per-release databases and keep passwords out of logs
  and manifests.
- [`models.py`](models.py): `Base` with a naming convention for constraints,
  and the `core` tables (`structure_*`, `activity_*`, `build_info`; see
  [`docs/data-model.md`](../../../docs/data-model.md)), each with an explicit
  schema. Migrations `0002` and `0003` create them; `linktothevast build
  structure|activity` fills them.

## Migrations

```bash
uv run alembic upgrade head                        # apply
uv run alembic revision --autogenerate -m "..."    # new migration from models.py
uv run alembic upgrade head --sql                  # print SQL without connecting
```

Autogenerate only looks at the `core` and `derived` schemas
([`migrations/env.py`](../../../migrations/env.py)), so it never proposes
dropping staging tables. Review generated migrations before applying them.

Bulk loads use `COPY` rather than ORM inserts.
