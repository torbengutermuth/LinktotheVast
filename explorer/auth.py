"""Accounts for the public explorer: who may see PDBbind data.

PDBbind may not be redistributed, so a public explorer shows it only to people who log in.
Accounts live in a small JSON file (``EXPLORER_USERS_FILE``, default ``explorer/users.json``,
gitignored) that ``deploy/manage_users.py`` writes; passwords are stored as scrypt hashes
only. After ``MAX_FAILURES`` wrong passwords an account is locked for ``LOCK_SECONDS``.

This module has no Streamlit code apart from the shared lockout table, so the script and
the tests can use it directly.
"""

from __future__ import annotations

import base64
import hashlib
import hmac
import json
import os
import secrets
import threading
import time
from datetime import UTC, datetime
from pathlib import Path

USERS_FILE_DEFAULT = Path(__file__).resolve().parent / "users.json"
#: scrypt cost; 2**15 * 8 * 128 bytes = 32 MiB of memory per check.
SCRYPT_N, SCRYPT_R, SCRYPT_P = 2**15, 8, 1
MAX_FAILURES = 5
LOCK_SECONDS = 15 * 60
MIN_PASSWORD_LENGTH = 12


def users_file() -> Path:
    return Path(os.environ.get("EXPLORER_USERS_FILE") or USERS_FILE_DEFAULT)


def _scrypt(password: str, salt: bytes, n: int, r: int, p: int) -> bytes:
    return hashlib.scrypt(password.encode(), salt=salt, n=n, r=r, p=p, maxmem=64 * 2**20, dklen=32)


def hash_password(password: str) -> str:
    salt = secrets.token_bytes(16)
    digest = _scrypt(password, salt, SCRYPT_N, SCRYPT_R, SCRYPT_P)
    b64 = base64.b64encode
    return f"scrypt${SCRYPT_N}${SCRYPT_R}${SCRYPT_P}${b64(salt).decode()}${b64(digest).decode()}"


def verify_password(password: str, stored: str) -> bool:
    try:
        scheme, n, r, p, salt, digest = stored.split("$")
        if scheme != "scrypt":
            return False
        actual = _scrypt(password, base64.b64decode(salt), int(n), int(r), int(p))
        return hmac.compare_digest(actual, base64.b64decode(digest))
    except (ValueError, TypeError):
        return False


#: Checked for unknown user names too, so the answer takes as long as for a real account.
_DUMMY_HASH = hash_password(secrets.token_hex(16))


def load_users(path: Path | None = None) -> dict[str, dict]:
    path = path or users_file()
    if not path.exists():
        return {}
    return json.loads(path.read_text())["users"]


def save_users(users: dict[str, dict], path: Path | None = None) -> None:
    """Write atomically, readable by the owner only."""
    path = path or users_file()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w") as f:
        json.dump({"users": users}, f, indent=2, sort_keys=True)
        f.write("\n")
    os.replace(tmp, path)


def set_password(users: dict[str, dict], name: str, password: str) -> None:
    if len(password) < MIN_PASSWORD_LENGTH:
        raise ValueError(f"passwords need at least {MIN_PASSWORD_LENGTH} characters")
    entry = users.setdefault(name, {"created": datetime.now(UTC).isoformat(timespec="seconds")})
    entry["password"] = hash_password(password)
    entry["changed"] = datetime.now(UTC).isoformat(timespec="seconds")


class Lockout:
    """Failed attempts per user name, shared by all sessions of one server process.

    ``max_failures`` failures within ``lock_seconds`` lock the name for ``lock_seconds``,
    counted from the last of them."""

    def __init__(self, max_failures: int = MAX_FAILURES, lock_seconds: float = LOCK_SECONDS):
        self.max_failures = max_failures
        self.lock_seconds = lock_seconds
        self._failures: dict[str, list[float]] = {}
        self._locked_until: dict[str, float] = {}
        self._lock = threading.Lock()

    def locked_for(self, name: str, now: float | None = None) -> float:
        """Seconds until ``name`` may try again (0 when not locked)."""
        now = time.monotonic() if now is None else now
        with self._lock:
            return max(0.0, self._locked_until.get(name, 0.0) - now)

    def failed(self, name: str, now: float | None = None) -> None:
        now = time.monotonic() if now is None else now
        with self._lock:
            recent = [t for t in self._failures.get(name, []) if now - t < self.lock_seconds]
            recent.append(now)
            if len(recent) >= self.max_failures:
                self._locked_until[name] = now + self.lock_seconds
                recent = []
            self._failures[name] = recent

    def succeeded(self, name: str) -> None:
        with self._lock:
            self._failures.pop(name, None)


def check_login(name: str, password: str, lockout: Lockout, path: Path | None = None) -> str:
    """``"ok"``, ``"locked"`` or ``"wrong"``; the user list is read on every attempt, so
    accounts added or removed with manage_users.py count without a restart."""
    name = name.strip().lower()
    if lockout.locked_for(name):
        return "locked"
    entry = load_users(path).get(name)
    ok = verify_password(password, entry["password"] if entry else _DUMMY_HASH) and bool(entry)
    if ok:
        lockout.succeeded(name)
        return "ok"
    lockout.failed(name)
    return "wrong"
