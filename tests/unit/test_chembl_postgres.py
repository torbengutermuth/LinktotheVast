"""ChEMBL restore: pg_restore command lines and the load-verify-rename sequence.

The server side is faked here; ``tests/integration/test_postgres.py`` runs
against a real server.
"""

import json
import subprocess
from contextlib import contextmanager
from pathlib import Path, PurePosixPath

import pytest

from bioactivity_linker.ingestion.sources import chembl_postgres as cp

URL = "postgresql+psycopg://linker:pw@localhost:5432/linker"


def _release(tmp_path: Path, *, dump_done: bool = True) -> Path:
    release = tmp_path / "chembl" / "99"
    release.mkdir(parents=True)
    (release / "chembl_99_postgresql.dmp").write_bytes(b"PGDMP")
    items = {"postgresql_dump": {"status": "complete"}} if dump_done else {}
    (release / "manifest.json").write_text(
        json.dumps({"source": "chembl", "release": "99", "complete": True, "items": items})
    )
    return release


class FakeResult:
    def __init__(self, rows: list) -> None:
        self.rows = rows

    def scalars(self):
        return iter(self.rows)


class FakeAdmin:
    def __init__(self) -> None:
        self.statements: list[str] = []
        #: Tables the fake server reports in ``public``.
        self.public_tables: list[str] = []

    @contextmanager
    def connect(self):
        admin = self

        class Conn:
            def execute(self, statement, *_args):
                admin.statements.append(str(statement))
                if "FROM pg_tables" in str(statement):
                    return FakeResult(admin.public_tables)
                return FakeResult([])

        yield Conn()

    begin = connect  # the loading database's engine (index rebuild) records here too

    def dispose(self) -> None:
        pass


@pytest.fixture
def server(monkeypatch):
    admin = FakeAdmin()
    existing: set[str] = set()
    monkeypatch.setattr(cp, "admin_engine", lambda _url: admin)
    monkeypatch.setattr(cp, "make_engine", lambda _url: admin)
    monkeypatch.setattr(cp, "database_exists", lambda _admin, name: name in existing)
    monkeypatch.setattr(cp, "server_identity", lambda _admin: admin.server_id)
    admin.existing = existing
    admin.server_id = "7300000000000000001"
    return admin


#: Excerpt of ``pg_restore --list`` for ChEMBL 37.
TOC = """\
;
; Archive created at 2026-05-05 14:30:21 UTC
;     Dumped from database version: 10.15
;
2619; 1259 3208997 INDEX public idx_assays_chembl_id user
2620; 1259 3209001 INDEX public idx_assays_desc user
2621; 1259 3209002 INDEX public idx_assays_doc_id user
"""


def _runner(returncode: int = 0, *, list_returncode: int = 0):
    """Fake ``subprocess.run``: ``--list`` prints :data:`TOC`, everything else exits with
    ``returncode``. Records ``(command, kwargs)``."""
    calls: list[tuple[list[str], dict]] = []

    def run(command, **kwargs):
        calls.append((command, kwargs))
        if "--list" in command:
            return subprocess.CompletedProcess(command, list_returncode, TOC, "list failed")
        return subprocess.CompletedProcess(command, returncode)

    return run, calls


def test_local_command_passes_password_via_environment(tmp_path):
    dump = tmp_path / "x.dmp"
    command, env = cp.restore_command(
        dump,
        cp.with_database(URL, "chembl_99_loading"),
        runner="local",
        data_dir=tmp_path,
        jobs=6,
    )
    assert command[0] == "pg_restore"
    assert "--no-owner" in command and "--jobs=6" in command
    assert "--dbname=chembl_99_loading" in command and "--host=localhost" in command
    assert command[-1] == str(dump)
    assert env == {"PGPASSWORD": "pw"}
    assert not any("pw" in part for part in command)


def test_docker_command_uses_container_path(tmp_path):
    dump = tmp_path / "chembl" / "99" / "x.dmp"
    command, env = cp.restore_command(dump, URL, runner="docker", data_dir=tmp_path, jobs=4)
    assert command[:5] == ["docker", "compose", "exec", "-T", "postgres"]
    assert command[-1] == "/data/chembl/99/x.dmp"
    assert env == {}


def test_dump_outside_data_dir_is_rejected(tmp_path):
    with pytest.raises(cp.ChemblRestoreError, match="outside DATA_DIR"):
        cp.container_path(tmp_path / "elsewhere.dmp", tmp_path / "data")
    assert cp.container_path(tmp_path / "a" / "b.dmp", tmp_path) == PurePosixPath("/data/a/b.dmp")


def test_restore_loads_verifies_then_renames(tmp_path, server):
    release = _release(tmp_path)
    run, calls = _runner()
    verified = []
    result = cp.restore_chembl(
        tmp_path,
        "99",
        URL,
        runner="local",
        run=run,
        verify=lambda url, version: verified.append(url) or {"activities": 5},
    )
    assert result.database == "chembl_99" and result.counts == {"activities": 5}
    assert "pw" not in result.server
    dump = str(release / "chembl_99_postgresql.dmp")
    assert calls[0][0] == ["pg_restore", "--list", dump]
    restore, kwargs = calls[1]
    assert restore[0] == "pg_restore" and "--use-list=/dev/stdin" in restore
    assert ";2620; 1259 3209001 INDEX public idx_assays_desc user" in kwargs["input"]
    assert verified == [cp.with_database(URL, "chembl_99_loading")]
    schema_ddl = [s for s in server.statements if "SCHEMA" in s or "search_path" in s]
    assert server.statements == [
        'DROP DATABASE IF EXISTS "chembl_99_loading" WITH (FORCE)',
        'CREATE DATABASE "chembl_99_loading"',
        cp.REPLACED_INDEXES["idx_assays_desc"],
        "SELECT tablename FROM pg_tables WHERE schemaname = 'public'",
        *schema_ddl,
        'ALTER DATABASE "chembl_99_loading" RENAME TO "chembl_99"',
    ]
    assert schema_ddl[-1].startswith('ALTER DATABASE "chembl_99_loading" SET search_path')
    manifest = json.loads((release / "manifest.json").read_text())
    assert manifest["items"]["postgres"]["database"] == "chembl_99"
    assert list(manifest["items"]["postgres"]["replaced_indexes"]) == ["idx_assays_desc"]
    assert manifest["items"]["postgres"]["schemas"] == list(cp.SCHEMAS)
    assert "pw" not in json.dumps(manifest)


def test_failed_restore_keeps_existing_database(tmp_path, server):
    _release(tmp_path)
    server.existing.add("chembl_99")
    run, _ = _runner(returncode=1)
    with pytest.raises(cp.ChemblRestoreError, match="kept for inspection"):
        cp.restore_chembl(
            tmp_path,
            "99",
            URL,
            runner="local",
            replace=True,
            run=run,
            verify=lambda *_: pytest.fail("must not verify a failed restore"),
        )
    assert not any(
        "RENAME" in s or s.startswith('DROP DATABASE "chembl_99"') for s in server.statements
    )


def test_failed_verification_does_not_rename(tmp_path, server):
    _release(tmp_path)
    run, _ = _runner()

    def bad_verify(*_args):
        raise cp.ChemblVerificationError("lacks tables: activities")

    with pytest.raises(cp.ChemblRestoreError, match="failed verification"):
        cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run, verify=bad_verify)
    assert not any("RENAME" in s for s in server.statements)


def test_existing_database_needs_replace(tmp_path, server):
    _release(tmp_path)
    server.existing.add("chembl_99")
    run, calls = _runner()
    with pytest.raises(cp.ChemblRestoreError, match="--replace"):
        cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run)
    assert calls == []


def test_replace_drops_old_database_after_verification(tmp_path, server):
    _release(tmp_path)
    server.existing.add("chembl_99")
    run, _ = _runner()
    cp.restore_chembl(
        tmp_path, "99", URL, runner="local", replace=True, run=run, verify=lambda *_: {}
    )
    assert server.statements[-2:] == [
        'DROP DATABASE "chembl_99" WITH (FORCE)',
        'ALTER DATABASE "chembl_99_loading" RENAME TO "chembl_99"',
    ]


def test_second_run_is_skipped(tmp_path, server):
    _release(tmp_path)
    run, calls = _runner()
    cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run, verify=lambda *_: {"a": 1})
    server.existing.add("chembl_99")
    again = cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run)
    assert again.skipped and again.counts == {"a": 1}
    assert len(calls) == 2, "list and restore once, nothing on the second run"


def test_restore_is_recognised_under_another_host_name(tmp_path, server):
    """Host (localhost) and compose container (postgres) reach the same cluster."""
    release = _release(tmp_path)
    run, calls = _runner()
    cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run, verify=lambda *_: {"a": 1})
    server.existing.add("chembl_99")
    in_container = URL.replace("@localhost:", "@postgres:")
    again = cp.restore_chembl(
        tmp_path, "99", in_container, runner="local", run=run, organize=lambda _: {}
    )
    assert again.skipped and len(calls) == 2
    manifest = json.loads((release / "manifest.json").read_text())
    assert manifest["items"]["postgres"]["server_id"] == server.server_id

    server.server_id = "another cluster"
    with pytest.raises(cp.ChemblRestoreError, match="--replace"):
        cp.restore_chembl(tmp_path, "99", in_container, runner="local", run=run)


def test_old_manifest_without_server_id_falls_back_to_the_url(tmp_path, server):
    release = _release(tmp_path)
    manifest = json.loads((release / "manifest.json").read_text())
    manifest["items"]["postgres"] = {"status": "complete", "server": cp.redact(URL)}
    (release / "manifest.json").write_text(json.dumps(manifest))
    server.existing.add("chembl_99")
    run, _ = _runner()
    again = cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run, organize=lambda _: {})
    assert again.skipped
    recorded = json.loads((release / "manifest.json").read_text())["items"]["postgres"]
    assert recorded["server_id"] == server.server_id, "recorded for the next run"


def test_organize_moves_known_tables_and_keeps_unknown(server, caplog):
    server.public_tables = ["activities", "docs", "new_table_from_chembl_99"]
    moved = cp.organize_schemas(cp.with_database(URL, "chembl_99"))
    assert moved == {"activity": 1, "document": 1}
    assert 'ALTER TABLE public."activities" SET SCHEMA "activity"' in server.statements
    assert 'ALTER TABLE public."docs" SET SCHEMA "document"' in server.statements
    assert not any("new_table_from_chembl_99" in s for s in server.statements[1:])
    assert "new_table_from_chembl_99" in caplog.text
    assert server.statements[-1] == (
        'ALTER DATABASE "chembl_99" SET search_path = '
        '"molecule", "target", "assay", "activity", "drug", "document", "meta", "public"'
    )


def test_skipped_restore_still_organizes_an_old_layout(tmp_path, server):
    release = _release(tmp_path)
    run, _ = _runner()
    cp.restore_chembl(
        tmp_path, "99", URL, runner="local", run=run, verify=lambda *_: {}, organize=lambda _: {}
    )
    server.existing.add("chembl_99")
    organized = []
    again = cp.restore_chembl(
        tmp_path,
        "99",
        URL,
        runner="local",
        run=run,
        organize=lambda url: organized.append(url) or {"activity": 9},
    )
    assert again.skipped and organized == [cp.with_database(URL, "chembl_99")]
    manifest = json.loads((release / "manifest.json").read_text())
    assert manifest["items"]["postgres"]["schemas"] == list(cp.SCHEMAS)


def test_every_table_has_one_schema():
    tables = [t for group in cp.SCHEMAS.values() for t in group]
    assert len(tables) == len(set(tables)) == len(cp.TABLE_SCHEMAS)
    assert {"molecule_dictionary", "activities", "assays", "target_dictionary"} <= set(tables)


def test_docker_preflight_reports_missing_mount(tmp_path, server):
    _release(tmp_path)
    run, calls = _runner(returncode=1)
    with pytest.raises(cp.ChemblRestoreError, match="cannot read /data/chembl/99"):
        cp.restore_chembl(tmp_path, "99", URL, runner="docker", run=run)
    assert calls[0][0][-3:] == ["test", "-r", "/data/chembl/99/chembl_99_postgresql.dmp"]
    assert server.statements == [], "nothing is created before the preflight passes"


def test_failed_list_creates_nothing(tmp_path, server):
    _release(tmp_path)
    run, calls = _runner(list_returncode=1)
    with pytest.raises(cp.ChemblRestoreError, match="--list failed: list failed"):
        cp.restore_chembl(tmp_path, "99", URL, runner="local", run=run)
    assert len(calls) == 1 and server.statements == []


def test_filter_toc_comments_out_replaced_indexes():
    toc, skipped = cp.filter_toc(TOC)
    assert skipped == ["idx_assays_desc"]
    assert toc.splitlines() == [
        line if "idx_assays_desc" not in line else ";" + line for line in TOC.splitlines()
    ]
    # Already commented out, or absent from another release: nothing to do.
    assert cp.filter_toc(toc) == (toc, [])
    assert cp.filter_toc("", skip=["x"]) == ("\n", [])


def test_list_command(tmp_path):
    dump = tmp_path / "chembl" / "99" / "x.dmp"
    assert cp.list_command(dump, runner="local", data_dir=tmp_path) == [
        "pg_restore",
        "--list",
        str(dump),
    ]
    docker = cp.list_command(dump, runner="docker", data_dir=tmp_path)
    assert docker[:5] == ["docker", "compose", "exec", "-T", "postgres"]
    assert docker[-2:] == ["--list", "/data/chembl/99/x.dmp"]


def test_restore_requires_verified_dump(tmp_path, server):
    _release(tmp_path, dump_done=False)
    with pytest.raises(cp.ChemblRestoreError, match="download chembl"):
        cp.restore_chembl(tmp_path, "99", URL, runner="local", run=_runner()[0])


def test_auto_runner(monkeypatch):
    monkeypatch.setattr(cp.shutil, "which", lambda name: f"/usr/bin/{name}")
    assert cp.choose_runner("auto", URL) == "docker"
    assert cp.choose_runner("auto", "postgresql+psycopg://u:p@db.example.org/x") == "local"
    monkeypatch.setattr(cp.shutil, "which", lambda name: None)
    with pytest.raises(cp.ChemblRestoreError, match="Neither Docker nor pg_restore"):
        cp.choose_runner("auto", URL)
