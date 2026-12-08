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
