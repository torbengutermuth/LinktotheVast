"""ChEMBL download: checksum verification, extraction, validation, idempotence."""

import hashlib
import io
import json
import os
import sqlite3
import tarfile
import types
from pathlib import Path

import httpx
import pytest

from bioactivity_linker.ingestion.http import ChecksumMismatchError, make_client
from bioactivity_linker.ingestion.sources import chembl

VERSION = "99"


class StreamingBody(httpx.SyncByteStream):
    def __init__(self, data: bytes) -> None:
        self.data = data

    def __iter__(self):
        yield self.data


def _make_archive(tmp_path: Path, *, tables=chembl.REQUIRED_TABLES, version_name="ChEMBL_99"):
    db = tmp_path / "build" / "chembl_99.db"
    db.parent.mkdir()
    con = sqlite3.connect(db)
    for table in tables:
        con.execute(f"CREATE TABLE {table} (id INTEGER)")
        con.execute(f"INSERT INTO {table} VALUES (1)")
    con.execute("CREATE TABLE version (name TEXT, creation_date TEXT, comments TEXT)")
    con.execute("INSERT INTO version VALUES (?, '2026-01-01', 'test')", (version_name,))
    con.commit()
    con.close()
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        tar.add(db, arcname="chembl_99/chembl_99_sqlite/chembl_99.db")
    return buffer.getvalue()


def _fake_downloader():
    """Stand-in for chembl_downloader that extracts like the real one (into $CHEMBL_HOME)."""
    calls = {"extract": 0}

    def download_extract_sqlite(version, retain=False):
        calls["extract"] += 1
        home = Path(os.environ["CHEMBL_HOME"]) / str(version)
        target = home / f"chembl_{version}.db"
        if not target.exists():
            archive = home / f"chembl_{version}_sqlite.tar.gz"
            with tarfile.open(archive) as tar:
                member = next(m for m in tar if m.name.endswith(".db"))
                target.write_bytes(tar.extractfile(member).read())
            if not retain:
                archive.unlink()
        return target

    module = types.SimpleNamespace(
        download_extract_sqlite=download_extract_sqlite,
        calls=calls,
    )
    return module


def _transport(archive: bytes, *, checksum: str | None = None):
    checksum = checksum or hashlib.sha256(archive).hexdigest()
    requests: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        requests.append(url)
        if url == chembl.LATEST_README_URL:
            return httpx.Response(200, text="* Release:      chembl_99\n* Date: 01/01/2026\n")
        if url.endswith("/checksums.txt"):
            text = f"SHA256\tfile\n\n{checksum}\tchembl_99_sqlite.tar.gz\n"
            return httpx.Response(200, text=text)
        if url.endswith("/chembl_99_sqlite.tar.gz") and "/archived/" not in url:
            return httpx.Response(200, stream=StreamingBody(archive),
                                  headers={"Content-Length": str(len(archive))})
        return httpx.Response(404)

    transport = httpx.MockTransport(handler)
    transport.requests = requests
    return transport


def test_download_chembl_end_to_end(tmp_path):
    archive = _make_archive(tmp_path)
    transport = _transport(archive)
    downloader = _fake_downloader()
    with make_client(transport=transport) as client:
        release = chembl.download_chembl(tmp_path / "data", client=client, downloader=downloader)

    assert release.version == VERSION
    assert release.database == tmp_path / "data" / "chembl" / "99" / "chembl_99.db"
    manifest = json.loads((release.directory / "manifest.json").read_text())
    assert manifest["complete"]
    assert manifest["items"]["sqlite_archive"]["sha256"] == hashlib.sha256(archive).hexdigest()
    assert manifest["items"]["sqlite"]["table_counts"]["activities"] == 1
    assert not (release.directory / "chembl_99_sqlite.tar.gz").exists()  # not retained
    assert "CHEMBL_HOME" not in os.environ

    # Second run only looks up the latest version, then finds the release complete.
    n_requests = len(transport.requests)
    with make_client(transport=transport) as client:
        chembl.download_chembl(tmp_path / "data", client=client, downloader=downloader)
    assert transport.requests[n_requests:] == [chembl.LATEST_README_URL]
    assert downloader.calls["extract"] == 1


def test_checksum_mismatch_aborts(tmp_path):
    archive = _make_archive(tmp_path)
    with make_client(transport=_transport(archive, checksum="0" * 64)) as client:
        with pytest.raises(ChecksumMismatchError):
            chembl.download_chembl(tmp_path / "data", VERSION, client=client,
                                   downloader=_fake_downloader())
    release_dir = tmp_path / "data" / "chembl" / "99"
    assert not list(release_dir.glob("*.tar.gz*"))
    assert not json.loads((release_dir / "manifest.json").read_text())["complete"]


def test_partial_database_is_replaced(tmp_path):
    archive = _make_archive(tmp_path)
    release_dir = tmp_path / "data" / "chembl" / "99"
    release_dir.mkdir(parents=True)
    (release_dir / "chembl_99.db").write_bytes(b"truncated garbage")
    with make_client(transport=_transport(archive)) as client:
        release = chembl.download_chembl(tmp_path / "data", VERSION, client=client,
                                         downloader=_fake_downloader())
    assert chembl.verify_chembl_sqlite(release.database, VERSION)["docs"] == 1


def test_keep_archive(tmp_path):
    archive = _make_archive(tmp_path)
    with make_client(transport=_transport(archive)) as client:
        release = chembl.download_chembl(tmp_path / "data", VERSION, keep_archive=True,
                                         client=client, downloader=_fake_downloader())
    assert (release.directory / "chembl_99_sqlite.tar.gz").read_bytes() == archive


def test_verification_rejects_incomplete_database(tmp_path):
    archive = _make_archive(tmp_path, tables=("activities", "assays"))
    with make_client(transport=_transport(archive)) as client:
        with pytest.raises(chembl.ChemblVerificationError, match="lacks tables"):
            chembl.download_chembl(tmp_path / "data", VERSION, client=client,
                                   downloader=_fake_downloader())
    manifest = json.loads((tmp_path / "data" / "chembl" / "99" / "manifest.json").read_text())
    assert not manifest["complete"] and "sqlite" not in manifest["items"]


def test_verification_rejects_wrong_version(tmp_path):
    archive = _make_archive(tmp_path, version_name="ChEMBL_98")
    with make_client(transport=_transport(archive)) as client:
        with pytest.raises(chembl.ChemblVerificationError, match="reports version"):
            chembl.download_chembl(tmp_path / "data", VERSION, client=client,
                                   downloader=_fake_downloader())


def test_format_version():
    assert chembl.format_version("37") == "37"
    assert chembl.format_version("24.1") == "24_1"
    assert chembl.format_version("9") == "09"
