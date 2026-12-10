"""Engines and URL helpers for the project's PostgreSQL databases.

Layout (decision D6a in ``docs/decisions.md``):

- ``linker``: one database for everything that is joined, split into schemas:
  ``pdb_staging`` (built by ``load pdb``), ``core`` and ``derived`` (Alembic).
- ``chembl_<version>``: one database per ChEMBL release, restored from the
  official dump, with its tables in topic schemas (``molecule``, ``target``, ...).
  It is only read while loading, so it may live on another server
  (``CHEMBL_DATABASE_URL``).

PostgreSQL cannot join across databases, so anything that must be joined in
SQL belongs in a schema of ``linker``, not in a database of its own.
"""

from __future__ import annotations

from typing import Any

from sqlalchemy import Engine, create_engine, text
from sqlalchemy.engine import make_url

PDB_STAGING_SCHEMA = "pdb_staging"
PDBBIND_STAGING_SCHEMA = "pdbbind_staging"
BINDINGDB_STAGING_SCHEMA = "bindingdb_staging"
CORE_SCHEMA = "core"
DERIVED_SCHEMA = "derived"
#: Stable public IDs (D20); never truncated by the builds.
IDS_SCHEMA = "ids"
#: UniProt sequences of the annotated accessions (D21).
UNIPROT_STAGING_SCHEMA = "uniprot_staging"

#: Database used for server-level commands (CREATE/DROP/RENAME DATABASE).
MAINTENANCE_DATABASE = "postgres"


class DatabaseNotConfiguredError(RuntimeError):
    """No database URL was given and ``DATABASE_URL`` is not set."""


def require_url(url: str | None) -> str:
    if not url:
        raise DatabaseNotConfiguredError(
            "No database configured: set DATABASE_URL in .env (see .env.example) "
            "or pass --database-url."
        )
    return url


def is_postgres(url: str) -> bool:
    return make_url(url).get_backend_name() == "postgresql"


def redact(url: str) -> str:
    """The URL with its password masked, for logs and manifests."""
    return make_url(url).render_as_string(hide_password=True)


def with_database(url: str, database: str) -> str:
    """``url`` pointing at another database on the same server."""
    return make_url(url).set(database=database).render_as_string(hide_password=False)


def make_engine(url: str, *, search_path: str | None = None, **kwargs: Any) -> Engine:
    """Create an engine; on PostgreSQL, ``search_path`` sets the default schema.

    With a search path, unqualified table names (in Core statements and raw SQL
    alike) resolve to that schema, so the same table definitions can be loaded
    into SQLite or into any PostgreSQL schema.
    """
    if search_path and is_postgres(url):
        connect_args = dict(kwargs.pop("connect_args", {}))
        connect_args["options"] = f"-c search_path={search_path}"
        kwargs["connect_args"] = connect_args
    return create_engine(url, **kwargs)


def admin_engine(url: str) -> Engine:
    """An autocommit engine on the server's maintenance database, for DDL on databases."""
    return create_engine(with_database(url, MAINTENANCE_DATABASE), isolation_level="AUTOCOMMIT")


def database_exists(admin: Engine, name: str) -> bool:
    with admin.connect() as conn:
        found = conn.execute(
            text("SELECT 1 FROM pg_database WHERE datname = :name"), {"name": name}
        ).scalar()
    return found is not None


def quote_ident(name: str) -> str:
    """Quote an SQL identifier (database or schema name)."""
    return '"' + name.replace('"', '""') + '"'
