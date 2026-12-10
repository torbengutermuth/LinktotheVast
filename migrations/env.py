"""Alembic environment for the ``core`` and ``derived`` schemas of the linker database.

Only these schemas are managed by migrations. Staging schemas (``pdb_staging``)
are rebuilt by the loaders and the ChEMBL databases are restored from dumps, so
autogenerate must never see them, or it would propose dropping their tables.
"""

from __future__ import annotations

from logging.config import fileConfig

from alembic import context
from sqlalchemy import pool

from linktothevast.config import get_settings
from linktothevast.db.engine import (
    CORE_SCHEMA,
    DERIVED_SCHEMA,
    IDS_SCHEMA,
    is_postgres,
    make_engine,
    require_url,
)
from linktothevast.db.models import Base

MANAGED_SCHEMAS = {CORE_SCHEMA, DERIVED_SCHEMA, IDS_SCHEMA}

config = context.config
if config.config_file_name is not None:
    # Keep the project's loggers: by default fileConfig silences every logger that
    # already exists, which hides their warnings when migrations run in-process.
    fileConfig(config.config_file_name, disable_existing_loggers=False)

target_metadata = Base.metadata


def _url() -> str:
    url = config.get_main_option("sqlalchemy.url") or require_url(get_settings().database_url)
    if not is_postgres(url):
        raise RuntimeError("Migrations target PostgreSQL; DATABASE_URL is not a postgresql URL")
    return url


def include_name(name: str | None, type_: str, _parent_names: object) -> bool:
    if type_ == "schema":
        return name in MANAGED_SCHEMAS
    return True


def _configure(**kwargs: object) -> None:
    context.configure(
        target_metadata=target_metadata,
        include_schemas=True,
        include_name=include_name,
        compare_type=True,
        **kwargs,
    )


def run_migrations_offline() -> None:
    """Emit SQL to stdout (``alembic upgrade head --sql``) instead of connecting."""
    _configure(url=_url(), literal_binds=True, dialect_opts={"paramstyle": "named"})
    with context.begin_transaction():
        context.run_migrations()


def run_migrations_online() -> None:
    engine = make_engine(_url(), poolclass=pool.NullPool)
    with engine.connect() as connection:
        _configure(connection=connection)
        with context.begin_transaction():
            context.run_migrations()


if context.is_offline_mode():
    run_migrations_offline()
else:
    run_migrations_online()
