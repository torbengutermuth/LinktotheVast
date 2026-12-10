"""Shared test fixtures."""

from __future__ import annotations

import gzip
import json
import os
import threading
import uuid
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import httpx
import pytest

from linktothevast.config import Settings
from linktothevast.ingestion.http import RetryPolicy
from linktothevast.ingestion.sources.pdb import ccd, ligands, seqres, sifts

FIXTURES = Path(__file__).parent / "fixtures"

#: The developer's real database, read before tests isolate the settings. Only
#: tests marked ``postgres`` use it, and only through a throwaway database.
REAL_DATABASE_URL = os.environ.get("DATABASE_URL") or Settings().database_url

_SETTINGS_ENV = ("DATA_DIR", "DATABASE_URL", "CHEMBL_DATABASE_URL")


@pytest.fixture(autouse=True)
def isolated_settings(monkeypatch):
    """Keep the developer's ``.env`` and environment out of tests."""
    monkeypatch.setitem(Settings.model_config, "env_file", None)
    for name in _SETTINGS_ENV:
        monkeypatch.delenv(name, raising=False)


@pytest.fixture
def make_pg_database() -> Iterator[Callable[[], str]]:
    """Factory for fresh, empty PostgreSQL databases, all dropped after the test.

    Uses the server from DATABASE_URL (``.env``); start it with ``docker compose up -d``.
    """
    from sqlalchemy import text
    from sqlalchemy.exc import OperationalError

    from linktothevast.db.engine import admin_engine, quote_ident, with_database

    if not REAL_DATABASE_URL:
        pytest.skip("DATABASE_URL is not set")
    admin = admin_engine(REAL_DATABASE_URL)
    created: list[str] = []

    def create() -> str:
        name = f"linker_test_{uuid.uuid4().hex[:12]}"
        try:
            with admin.connect() as conn:
                conn.execute(text(f"CREATE DATABASE {quote_ident(name)}"))
        except OperationalError as exc:
            pytest.fail(f"PostgreSQL not reachable ({exc.orig}); run `docker compose up -d`")
        created.append(name)
        return with_database(REAL_DATABASE_URL, name)

    try:
        yield create
    finally:
        with admin.connect() as conn:
            for name in created:
                conn.execute(text(f"DROP DATABASE IF EXISTS {quote_ident(name)} WITH (FORCE)"))
        admin.dispose()


@pytest.fixture
def pg_url(make_pg_database) -> str:
    """URL of a fresh, empty PostgreSQL database, dropped after the test."""
    return make_pg_database()


@pytest.fixture
def fixtures_dir() -> Path:
    return FIXTURES


@pytest.fixture
def no_sleep_policy() -> RetryPolicy:
    """A retry policy that does not actually wait."""
    return RetryPolicy(attempts=4, base_delay=0.0, max_delay=0.0, sleep=lambda _s: None)


@dataclass
class FileServer:
    """A real HTTP server that serves in-memory files and can inject failures."""

    files: dict[str, bytes] = field(default_factory=dict)
    etags: dict[str, str] = field(default_factory=dict)
    #: Respond 503 to this many requests before serving normally.
    fail_first: int = 0
    #: Close the connection after this many body bytes, once.
    truncate_once_at: int | None = None
    #: Ignore Range headers (always send the full body with 200).
    ignore_range: bool = False
    requests: list[dict[str, str | None]] = field(default_factory=list)
    base_url: str = ""

    def url(self, path: str) -> str:
        return f"{self.base_url}/{path.lstrip('/')}"


@pytest.fixture
def file_server() -> Iterator[FileServer]:
    state = FileServer()

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *_args: object) -> None:  # keep test output quiet
            pass

        def do_GET(self) -> None:  # noqa: N802 (http.server API)
            path = self.path.lstrip("/")
            state.requests.append(
                {
                    "path": path,
                    "range": self.headers.get("Range"),
                    "if_range": self.headers.get("If-Range"),
                }
            )
            if state.fail_first > 0:
                state.fail_first -= 1
                self.send_response(503)
                self.send_header("Retry-After", "0")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            if path not in state.files:
                self.send_response(404)
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            body = state.files[path]
            etag = state.etags.get(path, '"v1"')
            start = 0
            range_header = self.headers.get("Range")
            if_range = self.headers.get("If-Range")
            honour = range_header and not state.ignore_range and (if_range in (None, etag))
            if honour:
                start = int(range_header.removeprefix("bytes=").split("-")[0])
                if start >= len(body):
                    self.send_response(416)
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                self.send_response(206)
                self.send_header("Content-Range", f"bytes {start}-{len(body) - 1}/{len(body)}")
            else:
                self.send_response(200)
            payload = body[start:]
            self.send_header("Content-Length", str(len(payload)))
            self.send_header("ETag", etag)
            self.send_header("Accept-Ranges", "bytes")
            self.end_headers()
            if state.truncate_once_at is not None and state.truncate_once_at < len(payload):
                cut, state.truncate_once_at = state.truncate_once_at, None
                self.wfile.write(payload[:cut])
                self.wfile.flush()
                self.close_connection = True
                return
            self.wfile.write(payload)

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    state.base_url = f"http://127.0.0.1:{server.server_address[1]}"
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield state
    finally:
        server.shutdown()
        server.server_close()


class StreamingBody(httpx.SyncByteStream):
    """A response body that is streamed like a network response (not pre-read)."""

    def __init__(self, data: bytes) -> None:
        self.data = data

    def __iter__(self):
        yield self.data


def streamed(data: bytes) -> httpx.Response:
    return httpx.Response(
        200, stream=StreamingBody(data), headers={"Content-Length": str(len(data)), "ETag": '"x"'}
    )


@pytest.fixture
def pdb_transport(fixtures_dir):
    pdb = fixtures_dir / "pdb"
    payload = json.loads((pdb / "graphql_entries.json").read_text())
    entries = {e["rcsb_id"]: e for e in payload["data"]["entries"]}
    files = {
        ccd.CCD_URL: gzip.compress((pdb / "components_sample.cif").read_bytes()),
        seqres.SEQRES_URL: gzip.compress((pdb / "pdb_seqres_sample.txt").read_bytes()),
        sifts.SIFTS_URL: gzip.compress((pdb / "pdb_chain_uniprot_sample.tsv").read_bytes()),
    }
    calls: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        calls.append(url)
        if url in files:
            return streamed(files[url])
        if url == ligands.ENTRY_IDS_URL:
            return httpx.Response(200, json=["4HHB", "2RH1", "1IEP"])
        if url == ligands.GRAPHQL_URL:
            ids = json.loads(request.content)["variables"]["ids"]
            return httpx.Response(200, json={"data": {"entries": [entries.get(i) for i in ids]}})
        return httpx.Response(404)

    transport = httpx.MockTransport(handler)
    transport.calls = calls
    transport.files = files
    return transport
