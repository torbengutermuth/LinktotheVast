"""Manage the accounts that may see PDBbind data in the public explorer.

    uv run python deploy/manage_users.py add NAME       # asks for the password twice
    uv run python deploy/manage_users.py passwd NAME
    uv run python deploy/manage_users.py remove NAME
    uv run python deploy/manage_users.py list

The file is EXPLORER_USERS_FILE (default explorer/users.json). A running explorer reads it on
every login, so changes count at once; a removed user stays logged in until the session ends.
Give accounts only to people allowed to use PDBbind (its licence forbids redistribution).
"""

from __future__ import annotations

import argparse
import getpass
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from auth import MIN_PASSWORD_LENGTH, load_users, save_users, set_password, users_file  # noqa: E402


def _password() -> str:
    while True:
        first = getpass.getpass(f"Password (at least {MIN_PASSWORD_LENGTH} characters): ")
        if len(first) < MIN_PASSWORD_LENGTH:
            print("Too short.")
            continue
        if getpass.getpass("Again: ") == first:
            return first
        print("The passwords differ.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=["add", "passwd", "remove", "list"])
    parser.add_argument("name", nargs="?")
    args = parser.parse_args(argv)
    users = load_users()

    if args.command == "list":
        for name, entry in sorted(users.items()):
            print(
                f"{name}\tcreated {entry.get('created', '?')}\tchanged {entry.get('changed', '?')}"
            )
        print(f"({len(users)} in {users_file()})")
        return 0

    if not args.name:
        parser.error("a user name is needed")
    name = args.name.strip().lower()
    if not re.fullmatch(r"[a-z0-9._@-]{2,64}", name):
        parser.error("user names: 2-64 characters of a-z 0-9 . _ @ -")

    if args.command == "add":
        if name in users:
            parser.error(f"{name} exists; use passwd")
        set_password(users, name, _password())
    elif args.command == "passwd":
        if name not in users:
            parser.error(f"no user {name}")
        set_password(users, name, _password())
    else:
        if users.pop(name, None) is None:
            parser.error(f"no user {name}")
    save_users(users)
    print(f"{args.command}: {name} ({users_file()})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
