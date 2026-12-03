"""Shared building blocks for source adapters: release directories and manifests.

Every source release lives in ``DATA_DIR/<source>/<release>/`` and carries a
``manifest.json`` that records what was downloaded (URL, size, SHA-256,
timestamps) and whether each part, and the release as a whole, is complete.
Steps consult the manifest to skip finished work, so every command can be
re-run safely after an interruption.
"""

from __future__ import annotations

import datetime as dt
import json
import logging
import os
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)

MANIFEST_NAME = "manifest.json"
STATUS_COMPLETE = "complete"


def utc_now() -> str:
    """Current UTC time as an ISO-8601 string with second precision."""
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def utc_today() -> str:
    """Current UTC date as ``YYYY-MM-DD``; the default label for date-based releases."""
    return dt.datetime.now(dt.UTC).date().isoformat()


def atomic_write_text(path: Path, text: str) -> None:
    """Write ``text`` to ``path`` so readers never observe a partially written file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def atomic_write_bytes(path: Path, data: bytes) -> None:
    """Binary counterpart of :func:`atomic_write_text`."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


class Manifest:
    """Download record for one source release, persisted as ``manifest.json``."""

    def __init__(self, path: Path, data: dict[str, Any]) -> None:
        self.path = path
        self.data = data

    @classmethod
    def load_or_create(cls, release_dir: Path, *, source: str, release: str) -> Manifest:
        """Open the manifest in ``release_dir``, creating an empty one if necessary."""
        path = release_dir / MANIFEST_NAME
        if path.exists():
            data = json.loads(path.read_text(encoding="utf-8"))
            if data.get("source") != source or data.get("release") != release:
                raise ValueError(
                    f"{path} belongs to {data.get('source')}/{data.get('release')}, "
                    f"not {source}/{release}"
                )
            return cls(path, data)
        manifest = cls(
            path,
            {
                "source": source,
                "release": release,
                "created": utc_now(),
                "complete": False,
                "items": {},
            },
        )
        manifest.save()
        return manifest

    @property
    def items(self) -> dict[str, dict[str, Any]]:
        return self.data["items"]

    @property
    def complete(self) -> bool:
        return bool(self.data.get("complete"))

    def is_done(self, name: str) -> bool:
        """Whether the item ``name`` was recorded with status ``complete``."""
        return self.items.get(name, {}).get("status") == STATUS_COMPLETE

    def record(self, name: str, **info: Any) -> None:
        """Replace the record for item ``name`` and save the manifest."""
        self.items[name] = {**info, "recorded": utc_now()}
        self.save()

    def mark_complete(self, complete: bool = True) -> None:
        self.data["complete"] = complete
        if complete:
            self.data["completed"] = utc_now()
        self.save()

    def save(self) -> None:
        atomic_write_text(self.path, json.dumps(self.data, indent=2, sort_keys=True) + "\n")


def resolve_release(source_dir: Path, release: str | None) -> str:
    """Pick the release label for a date-based source.

    An explicit ``release`` wins. Otherwise the most recent existing release is
    resumed if its manifest is not complete; if it is complete (or none exists),
    today's UTC date starts a new release.
    """
    if release:
        return release
    candidates = sorted(
        p for p in source_dir.glob("*") if p.is_dir() and (p / MANIFEST_NAME).exists()
    )
    if candidates:
        latest = candidates[-1]
        data = json.loads((latest / MANIFEST_NAME).read_text(encoding="utf-8"))
        if not data.get("complete"):
            logger.info("Resuming incomplete release %s", latest.name)
            return latest.name
    return utc_today()
