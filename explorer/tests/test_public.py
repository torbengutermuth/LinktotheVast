"""Offline checks for the public mode: the schema rewrite and the accounts (no database)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import auth  # noqa: E402
from common import public_sql  # noqa: E402


@pytest.mark.parametrize(
    ("sql", "expected"),
    [
        ("SELECT * FROM core.activity_entries", "SELECT * FROM pub_core.activity_entries"),
        (
            "FROM derived.entry_link_details d JOIN core.activity_entries e USING (x)",
            "FROM pub_derived.entry_link_details d JOIN pub_core.activity_entries e USING (x)",
        ),
        # Not schemas: other words ending in core, columns, already rewritten names.
        ("SELECT d.score, x.core_id FROM t", "SELECT d.score, x.core_id FROM t"),
        ("SELECT max(bit_score.x) FROM pub_core.t", "SELECT max(bit_score.x) FROM pub_core.t"),
        ("SELECT * FROM pdb_staging.entries", "SELECT * FROM pdb_staging.entries"),
    ],
)
def test_public_sql_rewrites_core_and_derived_only(sql, expected):
    assert public_sql(sql) == expected


def test_password_hash_round_trip():
    stored = auth.hash_password("correct horse battery")
    assert stored.startswith("scrypt$")
    assert auth.verify_password("correct horse battery", stored)
    assert not auth.verify_password("correct horse batterz", stored)
    assert not auth.verify_password("x", "not a hash")


def test_users_file_is_private(tmp_path):
    path = tmp_path / "users.json"
    users: dict = {}
    auth.set_password(users, "alice", "a long password")
    auth.save_users(users, path)
    assert path.stat().st_mode & 0o777 == 0o600
    assert auth.load_users(path)["alice"]["password"] == users["alice"]["password"]
    with pytest.raises(ValueError):
        auth.set_password(users, "bob", "short")


def test_check_login_and_lockout(tmp_path):
    path = tmp_path / "users.json"
    users: dict = {}
    auth.set_password(users, "alice", "a long password")
    auth.save_users(users, path)
    lockout = auth.Lockout(max_failures=3, lock_seconds=60)

    assert auth.check_login(" Alice ", "a long password", lockout, path) == "ok"
    assert auth.check_login("nobody", "a long password", lockout, path) == "wrong"
    for _ in range(3):
        assert auth.check_login("alice", "wrong one", lockout, path) == "wrong"
    assert auth.check_login("alice", "a long password", lockout, path) == "locked"


def test_lockout_expires():
    lockout = auth.Lockout(max_failures=2, lock_seconds=60)
    lockout.failed("a", now=0)
    lockout.failed("a", now=10)
    assert lockout.locked_for("a", now=20) == pytest.approx(50)  # 60 s from the 2nd failure
    assert lockout.locked_for("a", now=71) == 0
    lockout.failed("a", now=200)  # a fresh window after the lock
    assert lockout.locked_for("a", now=201) == 0


def test_target_labels_say_which_sequence():
    from common import target_label, target_sequence_sql

    assert target_label("CHEMBL1862", "ABL1", "E255V", "chembl", 21) == "CHEMBL1862 · variant E255V"
    assert target_label("CHEMBL203", "EGFR", "L858R,T790M", "chembl", 5).endswith(
        "variant L858R + T790M"
    )
    assert target_label("CHEMBL1862", "ABL1", None, "chembl", 20) == "CHEMBL1862 · canonical"
    assert (
        target_label(None, "ABL1 [T315I]", "T315I", "bindingdb", 9)
        == "ABL1 [T315I] · variant T315I"
    )
    assert target_label(float("nan"), float("nan"), None, "pdbbind", 7) == "target 7"
    sql = target_sequence_sql("t", "sequence")
    assert "t.mutation" in sql and sql.endswith("AS sequence")


def test_public_database_map(monkeypatch):
    import common

    assert common.parse_database_map(" linker = linker_public , junk, a=b ") == {
        "linker": "linker_public",
        "a": "b",
    }
    monkeypatch.setattr(
        common, "_env", lambda: {"EXPLORER_PUBLIC_DATABASES": "linker=linker_public"}
    )
    assert common.physical_database("linker", "public") == "linker_public"
    assert common.physical_database("linker", "licensed") == "linker"
    assert common.physical_database("linker_sample", "public") == "linker_sample"


def test_public_timeout_is_short(monkeypatch):
    import common

    monkeypatch.setattr(common, "_env", lambda: {})  # filtering views: the old limit
    assert common._timeout_ms("public") == common.PUBLIC_VIEWS_STATEMENT_TIMEOUT_MS
    monkeypatch.setattr(
        common, "_env", lambda: {"EXPLORER_PUBLIC_DATABASES": "linker=linker_public"}
    )
    assert common._timeout_ms("public") == common.PUBLIC_STATEMENT_TIMEOUT_MS
    assert common._timeout_ms("licensed") == common.STATEMENT_TIMEOUT_MS
    monkeypatch.setattr(common, "_env", lambda: {"EXPLORER_PUBLIC_STATEMENT_TIMEOUT_MS": "5000"})
    assert common._timeout_ms("public") == 5000


def test_in_memory_caches_are_bounded():
    """Unbounded caches grow with every visitor until the process is killed."""
    import ast

    root = Path(__file__).resolve().parent.parent
    unbounded = []
    for path in [root / "common.py", *sorted((root / "views").glob("*.py"))]:
        for node in ast.walk(ast.parse(path.read_text())):
            if not isinstance(node, ast.FunctionDef):
                continue
            for dec in node.decorator_list:
                name = ast.unparse(dec.func if isinstance(dec, ast.Call) else dec)
                if name != "st.cache_data":
                    continue
                keywords = {k.arg for k in dec.keywords} if isinstance(dec, ast.Call) else set()
                if "max_entries" not in keywords:
                    unbounded.append(f"{path.name}:{node.name}")
    assert unbounded == []
