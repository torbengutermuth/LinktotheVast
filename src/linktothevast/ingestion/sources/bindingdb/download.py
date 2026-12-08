"""Download a BindingDB release (decision D18).

BindingDB publishes one monthly release (``YYYYMM``) as files on
``www.bindingdb.org``, without a login, each with an ``.md5`` file next to
it. We take ``BindingDB_All_<release>_tsv.zip``: every measurement of the
release, ChEMBL's rows included ("keep everything, filter later"; the build
leaves them out). Only the current release is on the site; archived quarterly
releases are at the UCSD library and can be registered by hand with
``--from``.

The download goes through :func:`linktothevast.ingestion.http.download_file`
(resumable ``.part`` file, SHA-256), and the MD5 BindingDB publishes is
checked on the finished file. ``manifest.json`` records the file; the release
is ``complete`` only when the MD5 matched.
"""

from __future__ import annotations

import hashlib
import logging
import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import httpx

from linktothevast.ingestion.base import MANIFEST_NAME, Manifest
from linktothevast.ingestion.http import (
    ChecksumMismatchError,
    RetryPolicy,
    download_file,
    make_client,
    request_with_retry,
    sha256_file,
)

logger = logging.getLogger(__name__)

SOURCE = "bindingdb"
BASE_URL = "https://www.bindingdb.org"
DOWNLOAD_PAGE = "/rwd/bind/chemsearch/marvin/Download.jsp"
DOWNLOAD_DIR = "/rwd/bind/downloads"
#: The manifest item of the TSV archive.
ITEM = "all_tsv"
RELEASE_PATTERN = re.compile(r"BindingDB_All_(\d{6})_tsv\.zip")


class BindingdbFilesError(RuntimeError):
    """A release is not downloaded, or its files are not what we expect."""


@dataclass
class BindingdbDownload:
    release: str
    directory: Path
    archive: Path
    skipped: bool = False


def archive_name(release: str) -> str:
    return f"BindingDB_All_{release}_tsv.zip"


def current_release(
    client: httpx.Client, *, base_url: str = BASE_URL, policy: RetryPolicy | None = None
) -> str:
    """The newest release named on BindingDB's download page."""
    page = request_with_retry(client, "GET", base_url + DOWNLOAD_PAGE, policy=policy).text
    releases = RELEASE_PATTERN.findall(page)
    if not releases:
        raise BindingdbFilesError(f"No BindingDB_All_<release>_tsv.zip on {DOWNLOAD_PAGE}")
    return max(releases)


def md5_file(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _published_md5(text: str) -> str:
    match = re.search(r"\b[0-9a-fA-F]{32}\b", text)
    if not match:
        raise BindingdbFilesError(f"No MD5 in {text[:80]!r}")
    return match.group(0).lower()


def download_bindingdb(
    data_dir: Path,
    release: str | None = None,
    *,
    base_url: str = BASE_URL,
    client: httpx.Client | None = None,
    transport: httpx.BaseTransport | None = None,
    policy: RetryPolicy | None = None,
    progress: bool = False,
) -> BindingdbDownload:
    """Download ``BindingDB_All_<release>_tsv.zip`` into ``DATA_DIR/bindingdb/<release>/``.

    ``release`` defaults to the newest one on the download page. Idempotent: a
    release whose manifest says complete (and whose file exists) is skipped.
    """
    own = client is None
    client = client or make_client(transport=transport, timeout=600.0)
    try:
        release = release or current_release(client, base_url=base_url, policy=policy)
        directory = data_dir / SOURCE / release
        name = archive_name(release)
        target = directory / name
        manifest = Manifest.load_or_create(directory, source=SOURCE, release=release)
        if manifest.is_done(ITEM) and target.exists():
            logger.info("BindingDB %s already downloaded", release)
            return BindingdbDownload(release, directory, target, skipped=True)

        url = f"{base_url}{DOWNLOAD_DIR}/{name}"
        md5_url = f"{base_url}{DOWNLOAD_DIR}/BindingDB_All_{release}_tsv.md5"
        expected_md5 = _published_md5(
            request_with_retry(client, "GET", md5_url, policy=policy).text
        )
        manifest.record(ITEM, status="downloading", url=url)
        result = download_file(client, url, target, policy=policy, progress=progress)
        actual_md5 = md5_file(target)
        if actual_md5 != expected_md5:
            target.unlink()
            manifest.record(ITEM, status="failed", url=url, md5=actual_md5)
            raise ChecksumMismatchError(f"{name}: expected MD5 {expected_md5}, got {actual_md5}")
        manifest.record(ITEM, status="complete", md5=actual_md5, **result.as_record())
        manifest.mark_complete(True)
        return BindingdbDownload(release, directory, target)
    finally:
        if own:
            client.close()


def register_bindingdb(data_dir: Path, source: Path) -> BindingdbDownload:
    """Register a hand-downloaded ``BindingDB_All_<release>_tsv.zip`` (e.g. from the UCSD archive).

    The release is taken from the file name; there is no published MD5 to
    check, so only the SHA-256 is recorded.
    """
    match = RELEASE_PATTERN.fullmatch(source.name)
    if not match or not source.is_file():
        raise BindingdbFilesError(f"{source} is not a BindingDB_All_<YYYYMM>_tsv.zip file")
    release = match.group(1)
    directory = data_dir / SOURCE / release
    target = directory / source.name
    manifest = Manifest.load_or_create(directory, source=SOURCE, release=release)
    digest = sha256_file(source)
    item = manifest.items.get(ITEM, {})
    if not (manifest.is_done(ITEM) and item.get("sha256") == digest and target.exists()):
        directory.mkdir(parents=True, exist_ok=True)
        part = target.with_name(target.name + ".part")
        shutil.copyfile(source, part)
        part.replace(target)
    manifest.record(
        ITEM,
        status="complete",
        file=target.name,
        size=target.stat().st_size,
        sha256=digest,
        md5=md5_file(target),
        source={"from": source.name},
    )
    manifest.mark_complete(True)
    return BindingdbDownload(release, directory, target)


def latest_release(data_dir: Path) -> str:
    """The newest completely downloaded release in ``DATA_DIR/bindingdb``."""
    complete = [
        p.name
        for p in (data_dir / SOURCE).glob("*")
        if (p / MANIFEST_NAME).exists()
        and Manifest.load_or_create(p, source=SOURCE, release=p.name).complete
    ]
    if not complete:
        raise BindingdbFilesError("No BindingDB release downloaded; run `download bindingdb`")
    return max(complete)


def archive_path(release_dir: Path) -> Path:
    """The TSV archive of a completely downloaded release."""
    if not (release_dir / MANIFEST_NAME).exists():
        raise BindingdbFilesError(
            f"BindingDB {release_dir.name} is not downloaded; run `download bindingdb`"
        )
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=release_dir.name)
    if not (manifest.complete and manifest.is_done(ITEM)):
        raise BindingdbFilesError(
            f"BindingDB {release_dir.name} is not completely downloaded; run `download bindingdb`"
        )
    return release_dir / manifest.items[ITEM]["file"]
