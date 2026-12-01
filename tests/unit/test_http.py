"""Resumable, verified downloads and request retries against a real local server."""

import hashlib
import os

import httpx
import pytest

from bioactivity_linker.ingestion.http import (
    ChecksumMismatchError,
    DownloadError,
    download_file,
    make_client,
    request_with_retry,
    sha256_file,
)

BODY = os.urandom(3 * (1 << 20) + 12345)  # several chunks
DIGEST = hashlib.sha256(BODY).hexdigest()


def test_download_verifies_and_renames(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    dest = tmp_path / "data.bin"
    with make_client() as client:
        result = download_file(
            client,
            file_server.url("data.bin"),
            dest,
            expected_sha256=DIGEST,
            policy=no_sleep_policy,
        )
    assert dest.read_bytes() == BODY
    assert result.sha256 == DIGEST and result.size == len(BODY)
    assert result.etag == '"v1"'
    assert not (tmp_path / "data.bin.part").exists()


def test_interrupted_body_resumes_with_range(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    file_server.truncate_once_at = 1_000_000
    dest = tmp_path / "data.bin"
    with make_client() as client:
        download_file(client, file_server.url("data.bin"), dest, policy=no_sleep_policy)
    assert sha256_file(dest) == DIGEST
    ranges = [r["range"] for r in file_server.requests]
    assert ranges[0] is None
    resumed_at = int(ranges[1].removeprefix("bytes=").rstrip("-"))
    assert 0 < resumed_at <= 1_000_000
    assert file_server.requests[1]["if_range"] == '"v1"'


def test_existing_part_file_is_resumed_on_next_run(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    dest = tmp_path / "data.bin"
    (tmp_path / "data.bin.part").write_bytes(BODY[:5000])
    (tmp_path / "data.bin.part.etag").write_text('"v1"')
    with make_client() as client:
        download_file(client, file_server.url("data.bin"), dest, policy=no_sleep_policy)
    assert dest.read_bytes() == BODY
    assert file_server.requests[0]["range"] == "bytes=5000-"


def test_changed_upstream_file_restarts_instead_of_appending(
    file_server, tmp_path, no_sleep_policy
):
    file_server.files["data.bin"] = BODY
    file_server.etags["data.bin"] = '"v2"'
    dest = tmp_path / "data.bin"
    (tmp_path / "data.bin.part").write_bytes(b"stale bytes from an older version")
    (tmp_path / "data.bin.part.etag").write_text('"v1"')
    with make_client() as client:
        download_file(client, file_server.url("data.bin"), dest, policy=no_sleep_policy)
    assert dest.read_bytes() == BODY


def test_server_ignoring_range_restarts_cleanly(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    file_server.ignore_range = True
    dest = tmp_path / "data.bin"
    (tmp_path / "data.bin.part").write_bytes(BODY[:5000])
    with make_client() as client:
        download_file(client, file_server.url("data.bin"), dest, policy=no_sleep_policy)
    assert dest.read_bytes() == BODY


def test_retryable_status_is_retried(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    file_server.fail_first = 2
    dest = tmp_path / "data.bin"
    with make_client() as client:
        download_file(client, file_server.url("data.bin"), dest, policy=no_sleep_policy)
    assert dest.read_bytes() == BODY
    assert len(file_server.requests) == 3


def test_persistent_failure_raises(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    file_server.fail_first = 99
    with make_client() as client, pytest.raises(DownloadError):
        download_file(client, file_server.url("data.bin"), tmp_path / "d", policy=no_sleep_policy)
    assert not (tmp_path / "d").exists()


def test_checksum_mismatch_leaves_no_file(file_server, tmp_path, no_sleep_policy):
    file_server.files["data.bin"] = BODY
    dest = tmp_path / "data.bin"
    with make_client() as client, pytest.raises(ChecksumMismatchError):
        download_file(
            client,
            file_server.url("data.bin"),
            dest,
            expected_sha256="0" * 64,
            policy=no_sleep_policy,
        )
    assert not dest.exists()
    assert not (tmp_path / "data.bin.part").exists()


def test_missing_file_is_not_retried(file_server, tmp_path, no_sleep_policy):
    with make_client() as client, pytest.raises(httpx.HTTPStatusError):
        download_file(client, file_server.url("nope"), tmp_path / "x", policy=no_sleep_policy)
    assert len(file_server.requests) == 1


def test_request_with_retry_retries_then_succeeds(no_sleep_policy):
    calls = {"n": 0}

    def handler(request: httpx.Request) -> httpx.Response:
        calls["n"] += 1
        if calls["n"] == 1:
            raise httpx.ConnectError("refused", request=request)
        if calls["n"] == 2:
            return httpx.Response(429, headers={"Retry-After": "0"})
        return httpx.Response(200, json={"ok": True})

    with make_client(transport=httpx.MockTransport(handler)) as client:
        response = request_with_retry(
            client, "GET", "https://example.test/x", policy=no_sleep_policy
        )
    assert response.json() == {"ok": True}
    assert calls["n"] == 3


def test_request_with_retry_gives_up(no_sleep_policy):
    transport = httpx.MockTransport(lambda request: httpx.Response(503))
    with make_client(transport=transport) as client, pytest.raises(httpx.HTTPStatusError):
        request_with_retry(client, "GET", "https://example.test/x", policy=no_sleep_policy)
