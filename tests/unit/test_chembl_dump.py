"""ChEMBL PostgreSQL dump: download, checksum, extraction, idempotence."""

import hashlib
import io
import tarfile

import httpx
import pytest

from bioactivity_linker.ingestion.http import ChecksumMismatchError, make_client
from bioactivity_linker.ingestion.sources import chembl

DUMP = b"PGDMP fake custom-format dump " * 1000


class StreamingBody(httpx.SyncByteStream):
    def __init__(self, data: bytes) -> None:
        self.data = data

    def __iter__(self):
        yield self.data


def _archive(*, member: str = "chembl_99/chembl_99_postgresql/chembl_99_postgresql.dmp") -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        install = b"pg_restore --no-owner ..."
        info = tarfile.TarInfo("chembl_99/chembl_99_postgresql/INSTALL_postgresql")
        info.size = len(install)
        tar.addfile(info, io.BytesIO(install))
        info = tarfile.TarInfo(member)
        info.size = len(DUMP)
        tar.addfile(info, io.BytesIO(DUMP))
    return buffer.getvalue()


def _transport(archive: bytes, *, checksum: str | None = None):
    checksum = checksum or hashlib.sha256(archive).hexdigest()
    requests: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        requests.append(url)
        if url == chembl.LATEST_README_URL:
            return httpx.Response(200, text="* Release:      chembl_99\n")
        if url.endswith("/checksums.txt"):
            return httpx.Response(200, text=f"{checksum}\tchembl_99_postgresql.tar.gz\n")
        if url == chembl.archive_url("99", kind="postgresql"):
            return httpx.Response(
                200, stream=StreamingBody(archive), headers={"Content-Length": str(len(archive))}
            )
        return httpx.Response(404)

    return httpx.MockTransport(handler), requests


def test_download_dump_end_to_end(tmp_path):
    transport, requests = _transport(_archive())
    with make_client(transport=transport) as client:
        result = chembl.download_chembl_dump(tmp_path, client=client)
    assert result.version == "99"
    assert result.dump == tmp_path / "chembl" / "99" / "chembl_99_postgresql.dmp"
    assert result.dump.read_bytes() == DUMP
    assert not list(result.directory.glob("*.tar.gz")), "archive is removed by default"
    assert not list(result.directory.glob("*.part"))

    # A second run is a no-op.
    count = len(requests)
    with make_client(transport=transport) as client:
        again = chembl.download_chembl_dump(tmp_path, "99", client=client)
    assert again.dump == result.dump and len(requests) == count


def test_dump_checksum_mismatch(tmp_path):
    transport, _ = _transport(_archive(), checksum="0" * 64)
    with make_client(transport=transport) as client, pytest.raises(ChecksumMismatchError):
        chembl.download_chembl_dump(tmp_path, "99", client=client)
    assert not (tmp_path / "chembl" / "99" / "chembl_99_postgresql.dmp").exists()


def test_archive_without_dump_is_rejected(tmp_path):
    transport, _ = _transport(_archive(member="chembl_99/other.txt"))
    with (
        make_client(transport=transport) as client,
        pytest.raises(chembl.ChemblVerificationError, match="no \\*_postgresql.dmp"),
    ):
        chembl.download_chembl_dump(tmp_path, "99", client=client)


def test_member_path_cannot_escape_release_dir(tmp_path):
    transport, _ = _transport(_archive(member="../../evil_postgresql.dmp"))
    with make_client(transport=transport) as client:
        result = chembl.download_chembl_dump(tmp_path, "99", client=client)
    assert result.dump.parent == tmp_path / "chembl" / "99"
    assert not (tmp_path / "evil_postgresql.dmp").exists()


def test_keep_archive(tmp_path):
    transport, _ = _transport(_archive())
    with make_client(transport=transport) as client:
        result = chembl.download_chembl_dump(tmp_path, "99", keep_archive=True, client=client)
    assert (result.directory / "chembl_99_postgresql.tar.gz").is_file()


def test_database_name():
    assert chembl.database_name("37") == "chembl_37"
    assert chembl.database_name("24.1") == "chembl_24_1"
