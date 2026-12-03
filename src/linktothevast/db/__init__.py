"""PostgreSQL connectivity and shared persistence helpers."""

from linktothevast.db.engine import (
    CORE_SCHEMA,
    DERIVED_SCHEMA,
    PDB_STAGING_SCHEMA,
    PDBBIND_STAGING_SCHEMA,
    DatabaseNotConfiguredError,
    admin_engine,
    database_exists,
    is_postgres,
    make_engine,
    redact,
    require_url,
    with_database,
)

__all__ = [
    "CORE_SCHEMA",
    "DERIVED_SCHEMA",
    "PDB_STAGING_SCHEMA",
    "PDBBIND_STAGING_SCHEMA",
    "DatabaseNotConfiguredError",
    "admin_engine",
    "database_exists",
    "is_postgres",
    "make_engine",
    "redact",
    "require_url",
    "with_database",
]
