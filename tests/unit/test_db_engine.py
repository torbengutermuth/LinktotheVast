"""URL helpers and settings for the PostgreSQL databases (no server needed)."""

import pytest

from bioactivity_linker.config import Settings
from bioactivity_linker.db import (
    DatabaseNotConfiguredError,
    is_postgres,
    make_engine,
    redact,
    require_url,
    with_database,
)

URL = "postgresql+psycopg://linker:s3cret@localhost:5432/linker"


def test_with_database_keeps_credentials():
    assert with_database(URL, "chembl_37") == (
        "postgresql+psycopg://linker:s3cret@localhost:5432/chembl_37"
    )


def test_redact_hides_password():
    assert "s3cret" not in redact(URL)
    assert redact(URL).endswith("@localhost:5432/linker")


def test_is_postgres():
    assert is_postgres(URL)
    assert not is_postgres("sqlite:///x.db")


def test_require_url():
    assert require_url(URL) == URL
    with pytest.raises(DatabaseNotConfiguredError, match="DATABASE_URL"):
        require_url(None)


def test_search_path_only_on_postgres(monkeypatch):
    from bioactivity_linker.db import engine as engine_module

    seen = []
    monkeypatch.setattr(engine_module, "create_engine", lambda url, **kw: seen.append(kw))
    make_engine(URL, search_path="pdb_staging", connect_args={"connect_timeout": 5})
    assert seen[-1]["connect_args"] == {
        "connect_timeout": 5,
        "options": "-c search_path=pdb_staging",
    }
    # SQLite has no schemas; the option is left out rather than breaking the connection.
    make_engine("sqlite://", search_path="pdb_staging")
    assert "connect_args" not in seen[-1]


def test_chembl_server_defaults_to_database_url(monkeypatch):
    monkeypatch.setenv("DATABASE_URL", URL)
    assert Settings().chembl_server_url == URL
    monkeypatch.setenv("CHEMBL_DATABASE_URL", "postgresql+psycopg://u:p@other/postgres")
    assert Settings().chembl_server_url == "postgresql+psycopg://u:p@other/postgres"
