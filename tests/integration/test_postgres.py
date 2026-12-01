"""Checks against a real PostgreSQL server. Run with ``uv run pytest -m postgres``.

Each test gets a throwaway database (``pg_url`` fixture) on the server from
DATABASE_URL, so the real ``linker`` database is never touched.
"""

import sqlite3
from pathlib import Path

import pytest
from alembic import command
from alembic.config import Config
from sqlalchemy import text
from typer.testing import CliRunner

from bioactivity_linker.cli import app
from bioactivity_linker.db import make_engine
from bioactivity_linker.ingestion.http import make_client
from bioactivity_linker.ingestion.sources.pdb import download_pdb, load_pdb

pytestmark = pytest.mark.postgres

REPO = Path(__file__).resolve().parents[2]


def _schemas(url: str) -> set[str]:
    engine = make_engine(url)
    with engine.connect() as conn:
        names = set(conn.execute(text("SELECT nspname FROM pg_namespace")).scalars())
    engine.dispose()
    return names


def test_load_pdb_into_staging_schema(tmp_path, pg_url, pdb_transport, no_sleep_policy):
    with make_client(transport=pdb_transport) as client:
        download_pdb(tmp_path, release="r1", client=client, policy=no_sleep_policy)
    release = tmp_path / "pdb" / "r1"

    _location, counts = load_pdb(release, database_url=pg_url)
    assert counts["ligand_instances"] > 0
    # Reload: the new build replaces the old one via the loading schema.
    _location, again = load_pdb(release, database_url=pg_url)
    assert again == counts

    schemas = _schemas(pg_url)
    assert "pdb_staging" in schemas and "pdb_staging_loading" not in schemas
    engine = make_engine(pg_url, search_path="pdb_staging")
    with engine.connect() as conn:
        sti = conn.execute(
            text(
                "SELECT l.entry_id, c.target_auth_asym_id FROM ligand_instances l "
                "JOIN ligand_chain_contacts c "
                "ON c.entry_id = l.entry_id AND c.ligand_asym_id = l.asym_id "
                "WHERE l.comp_id = 'STI'"
            )
        ).all()
        release_name = conn.execute(
            text("SELECT value FROM load_info WHERE key = 'release'")
        ).scalar()
        view = conn.execute(text("SELECT COUNT(*) FROM entry_ligand_counts")).scalar()
        flags = conn.execute(
            text("SELECT DISTINCT is_covalent_to_polymer FROM ligand_instances")
        ).scalars()
        flags = set(flags)
        constraints = dict(
            conn.execute(
                text(
                    "SELECT conname, convalidated FROM pg_constraint "
                    "WHERE connamespace = 'pdb_staging'::regnamespace AND contype IN ('p', 'f')"
                )
            ).all()
        )
        unvalidated = conn.execute(
            text("SELECT value FROM load_info WHERE key = 'unvalidated_foreign_keys'")
        ).scalar()
    engine.dispose()
    assert sti and all(entry == "1IEP" for entry, _chain in sti)
    assert release_name == "r1"
    assert view > 0
    assert flags <= {True, False}

    assert {"pk_seqres", "pk_polymer_chains", "pk_ligand_instances"} <= constraints.keys()
    assert constraints["fk_polymer_chains_seqres"] is True
    assert constraints["fk_ligand_neighbor_residues_ligand_chain_contacts"] is True
    # The CCD fixture has only 4 components: the key is kept, but not validated.
    assert constraints["fk_ligand_instances_ccd_components"] is False
    assert unvalidated == "fk_ligand_instances_ccd_components"

    # Adding the keys on PostgreSQL must not strip them from later CREATE TABLEs.
    sqlite_location, _ = load_pdb(release)
    con = sqlite3.connect(sqlite_location)
    references = {r[2] for r in con.execute("PRAGMA foreign_key_list(ligand_instances)")}
    con.close()
    assert references == {"entries", "ccd_components"}


def test_migrations_create_core_and_derived(pg_url):
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", pg_url.replace("%", "%%"))
    command.upgrade(config, "head")
    assert {"core", "derived"} <= _schemas(pg_url)
    command.downgrade(config, "base")
    assert not {"core", "derived"} & _schemas(pg_url)


def test_db_check_command(pg_url):
    result = CliRunner().invoke(app, ["db", "check", "--database-url", pg_url])
    assert result.exit_code == 0, result.output
    assert "PostgreSQL" in result.output


def test_chembl_tables_move_into_topic_schemas(pg_url):
    from bioactivity_linker.ingestion.sources.chembl_postgres import (
        organize_schemas,
        verify_chembl_postgres,
    )

    engine = make_engine(pg_url)
    with engine.begin() as conn:
        conn.execute(text("CREATE TABLE docs (doc_id integer PRIMARY KEY)"))
        conn.execute(
            text("CREATE TABLE activities (activity_id integer, doc_id integer REFERENCES docs)")
        )
        conn.execute(text("CREATE TABLE version (name text)"))
        conn.execute(text("CREATE TABLE not_in_chembl (x integer)"))
        conn.execute(text("INSERT INTO docs VALUES (1)"))
        conn.execute(text("INSERT INTO activities VALUES (10, 1)"))
        conn.execute(text("INSERT INTO version VALUES ('ChEMBL_99')"))
    engine.dispose()

    assert organize_schemas(pg_url) == {"activity": 1, "document": 1, "meta": 1}
    assert organize_schemas(pg_url) == {}, "a second run has nothing left to move"

    # New sessions get the database's search path, so unqualified ChEMBL SQL still works.
    engine = make_engine(pg_url)
    with engine.connect() as conn:
        located = dict(
            conn.execute(
                text(
                    "SELECT tablename, schemaname FROM pg_tables "
                    "WHERE schemaname NOT IN ('pg_catalog', 'information_schema')"
                )
            ).all()
        )
        joined = conn.execute(
            text("SELECT a.activity_id FROM activities a JOIN docs d USING (doc_id)")
        ).scalar()
        foreign_keys = conn.execute(
            text("SELECT confrelid::regclass::text FROM pg_constraint WHERE contype = 'f'")
        ).scalars()
        foreign_keys = list(foreign_keys)
    engine.dispose()
    assert located["activities"] == "activity" and located["docs"] == "document"
    assert located["version"] == "meta" and located["not_in_chembl"] == "public"
    assert joined == 10
    assert foreign_keys == ["docs"], "the foreign key follows its table"

    with pytest.raises(Exception, match="lacks tables"):
        verify_chembl_postgres(pg_url, "99")  # finds tables in any schema, still checks them


def test_server_identity_is_readable(pg_url):
    from bioactivity_linker.db import admin_engine
    from bioactivity_linker.ingestion.sources.chembl_postgres import server_identity

    admin = admin_engine(pg_url)
    try:
        identity = server_identity(admin)
    finally:
        admin.dispose()
    assert identity is not None and identity.isdigit()
