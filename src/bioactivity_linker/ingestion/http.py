"""HTTP helpers: a configured client, retries with back-off, and resumable,
checksum-verified file downloads."""

from __future__ import annotations

import hashlib
import logging
import os
import random
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import httpx
from tqdm import tqdm

from bioactivity_linker import __version__

logger = logging.getLogger(__name__)

USER_AGENT = f"bioactivity-linker/{__version__}"
RETRYABLE_STATUS = frozenset({408, 425, 429, 500, 502, 503, 504})
CHUNK_SIZE = 1 << 20


class DownloadError(RuntimeError):
    """A download could not be completed after all retries."""


class ChecksumMismatchError(DownloadError):
    """A downloaded file does not match its published checksum."""


@dataclass(frozen=True)
class RetryPolicy:
    """Exponential back-off with jitter; honours ``Retry-After`` headers."""

    attempts: int = 6
    base_delay: float = 2.0
    max_delay: float = 120.0
    sleep: Callable[[float], None] = field(default=time.sleep, repr=False)

    def delay(self, attempt: int, response: httpx.Response | None = None) -> float:
        if response is not None:
            retry_after = response.headers.get("Retry-After", "")
            if retry_after.isdigit():
                return min(float(retry_after), self.max_delay)
        backoff = min(self.base_delay * 2**attempt, self.max_delay)
        return backoff * (0.5 + random.random() / 2)


def make_client(
    *, timeout: float = 120.0, transport: httpx.BaseTransport | None = None
) -> httpx.Client:
    """An ``httpx`` client with the project's user agent, redirects, and timeouts."""
    return httpx.Client(
        timeout=httpx.Timeout(timeout, connect=30.0),
        follow_redirects=True,
        headers={"User-Agent": USER_AGENT},
        transport=transport,
    )


def request_with_retry(
    client: httpx.Client,
    method: str,
    url: str,
    *,
    policy: RetryPolicy | None = None,
    **kwargs: Any,
) -> httpx.Response:
    """Send a request, retrying transport errors and retryable status codes."""
    policy = policy or RetryPolicy()
    for attempt in range(policy.attempts):
        last = attempt + 1 >= policy.attempts
        try:
            response = client.request(method, url, **kwargs)
        except httpx.TransportError as exc:
            if last:
                raise
            delay = policy.delay(attempt)
            logger.warning("%s %s failed (%s); retrying in %.1fs", method, url, exc, delay)
            policy.sleep(delay)
            continue
        if response.status_code in RETRYABLE_STATUS and not last:
            delay = policy.delay(attempt, response)
            logger.warning(
                "%s %s returned %d; retrying in %.1fs", method, url, response.status_code, delay
            )
            policy.sleep(delay)
            continue
        response.raise_for_status()
        return response
    raise AssertionError("unreachable")  # pragma: no cover


def sha256_file(path: Path) -> str:
    """Hex SHA-256 digest of a file, read in chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(CHUNK_SIZE):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class DownloadResult:
    url: str
    path: Path
    size: int
    sha256: str
    etag: str | None
    last_modified: str | None

    def as_record(self) -> dict[str, Any]:
        return {
            "url": self.url,
            "file": self.path.name,
            "size": self.size,
            "sha256": self.sha256,
            "etag": self.etag,
            "last_modified": self.last_modified,
        }


class _RetryableResponse(Exception):
    def __init__(self, response: httpx.Response) -> None:
        super().__init__(f"HTTP {response.status_code}")
        self.response = response


class _IncompleteBody(Exception):
    pass


def download_file(
    client: httpx.Client,
    url: str,
    dest: Path,
    *,
    expected_sha256: str | None = None,
    policy: RetryPolicy | None = None,
    progress: bool = False,
) -> DownloadResult:
    """Download ``url`` to ``dest`` atomically.

    Data is streamed into ``<dest>.part``. After a failure the next attempt (or
    the next run) resumes from the partial file with an HTTP range request,
    guarded by ``If-Range`` so a changed upstream file restarts from scratch.
    The finished file is hashed, compared with ``expected_sha256`` if given,
    and only then renamed to ``dest``.
    """
    policy = policy or RetryPolicy()
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    part_etag = dest.with_name(dest.name + ".part.etag")
    etag: str | None = None
    last_modified: str | None = None

    for attempt in range(policy.attempts):
        offset = part.stat().st_size if part.exists() else 0
        headers = {"Accept-Encoding": "identity"}
        if offset:
            headers["Range"] = f"bytes={offset}-"
            if part_etag.exists():
                headers["If-Range"] = part_etag.read_text(encoding="utf-8")
        try:
            with client.stream("GET", url, headers=headers) as response:
                if response.status_code == 416:
                    logger.warning("Server rejected resume of %s; restarting", dest.name)
                    part.unlink(missing_ok=True)
                    continue
                if response.status_code in RETRYABLE_STATUS:
                    raise _RetryableResponse(response)
                response.raise_for_status()
                etag = response.headers.get("ETag")
                last_modified = response.headers.get("Last-Modified")
                resumed = offset > 0 and response.status_code == 206
                if not resumed:
                    offset = 0
                    if etag:
                        part_etag.write_text(etag, encoding="utf-8")
                    else:
                        part_etag.unlink(missing_ok=True)
                length = response.headers.get("Content-Length")
                total = offset + int(length) if length and length.isdigit() else None
                with (
                    part.open("ab" if resumed else "wb") as fh,
                    tqdm(
                        total=total,
                        initial=offset,
                        unit="B",
                        unit_scale=True,
                        desc=dest.name,
                        disable=not progress,
                    ) as bar,
                ):
                    for chunk in response.iter_raw():
                        fh.write(chunk)
                        bar.update(len(chunk))
                if total is not None and part.stat().st_size != total:
                    raise _IncompleteBody(f"got {part.stat().st_size} of {total} bytes")
            break
        except (httpx.TransportError, _RetryableResponse, _IncompleteBody) as exc:
            if attempt + 1 >= policy.attempts:
                raise DownloadError(f"Giving up on {url}: {exc}") from exc
            response = exc.response if isinstance(exc, _RetryableResponse) else None
            delay = policy.delay(attempt, response)
            logger.warning(
                "Download of %s interrupted (%s); resuming in %.1fs", dest.name, exc, delay
            )
            policy.sleep(delay)
    else:
        raise DownloadError(f"Giving up on {url}: server kept rejecting range requests")

    digest = sha256_file(part)
    if expected_sha256 and digest != expected_sha256.lower():
        part.unlink()
        part_etag.unlink(missing_ok=True)
        raise ChecksumMismatchError(
            f"{dest.name}: expected SHA-256 {expected_sha256}, got {digest}"
        )
    os.replace(part, dest)
    part_etag.unlink(missing_ok=True)
    return DownloadResult(url, dest, dest.stat().st_size, digest, etag, last_modified)
