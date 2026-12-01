"""ChEMBL acquisition: the official PostgreSQL dump or SQLite release.

Both formats land in ``DATA_DIR/chembl/<version>/``:

- **PostgreSQL** (``download_chembl_dump``): ``chembl_<v>_postgresql.tar.gz`` is
  downloaded resumably, verified against the published SHA-256 checksum, and
  its custom-format dump extracted to ``chembl_<v>_postgresql.dmp``.
  :mod:`.chembl_postgres` restores it into the database ``chembl_<v>``.
- **SQLite** (``download_chembl``): fetched with ``chembl_downloader``, which
  stores files under ``$CHEMBL_HOME/<version>`` (pointed at ``DATA_DIR/chembl``).
  The extracted database is checked for the expected version and core tables.

A file is recorded as complete in the manifest only after verification, so a
partially downloaded or extracted file is never mistaken for a finished one.
"""

from __future__ import annotations

import logging
import os
import shutil
import sqlite3
import tarfile
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType

import httpx

from bioactivity_linker.ingestion.base import Manifest
from bioactivity_linker.ingestion.http import (
    DownloadResult,
    download_file,
    make_client,
    request_with_retry,
)

logger = logging.getLogger(__name__)

SOURCE = "chembl"
RELEASES_URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases"
LATEST_README_URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/README"

#: Tables the linker relies on; each must exist and contain rows.
REQUIRED_TABLES = (
    "activities",
    "assays",
    "compound_structures",
    "component_sequences",
    "docs",
    "molecule_dictionary",
    "target_components",
    "target_dictionary",
)


class ChemblVerificationError(RuntimeError):
    """The extracted ChEMBL database is missing data or has the wrong version."""


@dataclass(frozen=True)
class ChemblRelease:
    version: str
    directory: Path
    database: Path


@dataclass(frozen=True)
class ChemblDump:
    version: str
    directory: Path
    dump: Path


def format_version(version: str) -> str:
    """ChEMBL's file-name form of a version: ``"37"`` → ``"37"``, ``"24.1"`` → ``"24_1"``."""
    return version.lstrip("0").replace(".", "_").zfill(2)


def _downloader() -> ModuleType:
    import chembl_downloader

    return chembl_downloader


@contextmanager
def _chembl_home(path: Path) -> Iterator[None]:
    """Point ``chembl_downloader``'s storage (pystow ``CHEMBL_HOME``) at ``path``."""
    previous = os.environ.get("CHEMBL_HOME")
    os.environ["CHEMBL_HOME"] = str(path.resolve())
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("CHEMBL_HOME", None)
        else:
            os.environ["CHEMBL_HOME"] = previous


def fetch_checksums(client: httpx.Client, version: str) -> dict[str, str]:
    """Published SHA-256 checksums of a release, keyed by file name."""
    url = f"{RELEASES_URL}/chembl_{format_version(version)}/checksums.txt"
    text = request_with_retry(client, "GET", url).text
    checksums: dict[str, str] = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 2 and len(parts[0]) == 64:
            checksums[parts[1]] = parts[0].lower()
    return checksums


def database_name(version: str) -> str:
    """Name of the release's own PostgreSQL database, e.g. ``chembl_37``."""
    return f"chembl_{format_version(version)}"


def verify_contents(
    label: str,
    version: str,
    tables: set[str],
    version_names: Callable[[], list[str]],
    count: Callable[[str], int],
) -> dict[str, int]:
    """Check that a ChEMBL database has the core tables, rows, and ``version``.

    Shared by the SQLite and PostgreSQL checks; ``version_names`` and ``count``
    run the backend's queries. Returns row counts of :data:`REQUIRED_TABLES`.
    """
    missing = [t for t in (*REQUIRED_TABLES, "version") if t not in tables]
    if missing:
        raise ChemblVerificationError(f"{label} lacks tables: {', '.join(missing)}")
    names = version_names()
    wanted = database_name(version).lower()
    if not any(str(name).lower().replace(".", "_") == wanted for name in names):
        raise ChemblVerificationError(f"{label} reports version {names}, not {version}")
    counts = {t: count(t) for t in REQUIRED_TABLES}
    empty = [t for t, n in counts.items() if n == 0]
    if empty:
        raise ChemblVerificationError(f"{label} has empty tables: {', '.join(empty)}")
    return counts


def verify_chembl_sqlite(path: Path, version: str) -> dict[str, int]:
    """Check version and core tables of an extracted database; return row counts."""
    con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    try:
        tables = {
            row[0] for row in con.execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        return verify_contents(
            path.name,
            version,
            tables,
            lambda: [row[0] for row in con.execute("SELECT name FROM version")],
            lambda t: con.execute(f'SELECT COUNT(*) FROM "{t}"').fetchone()[0],
        )
    except sqlite3.DatabaseError as exc:
        raise ChemblVerificationError(f"{path.name} is not a readable database: {exc}") from exc
    finally:
        con.close()


def archive_name(version: str, kind: str = "sqlite") -> str:
    """Release file name, e.g. ``chembl_37_sqlite.tar.gz`` or ``chembl_37_postgresql.tar.gz``."""
    return f"chembl_{format_version(version)}_{kind}.tar.gz"


def archive_url(version: str, *, archived: bool = False, kind: str = "sqlite") -> str:
    fmt = format_version(version)
    folder = f"{RELEASES_URL}/chembl_{fmt}" + ("/archived" if archived else "")
    return f"{folder}/{archive_name(version, kind)}"


def _download_archive(
    client: httpx.Client,
    release_dir: Path,
    version: str,
    checksums: dict[str, str],
    *,
    progress: bool,
    kind: str = "sqlite",
) -> DownloadResult:
    """Fetch a release archive into ``release_dir``, verified against ``checksums``.

    The project's resumable downloader is used instead of pystow's, because the
    EBI server intermittently refuses connections and the archive is several GB.
    For SQLite, ``release_dir`` is also ``chembl_downloader``'s cache path.
    """
    name = archive_name(version, kind)
    expected = checksums.get(name)
    if expected is None:
        logger.warning("No published checksum for %s; skipping verification", name)
    dest = release_dir / name
    try:
        return download_file(
            client,
            archive_url(version, kind=kind),
            dest,
            expected_sha256=expected,
            progress=progress,
        )
    except httpx.HTTPStatusError as exc:
        if exc.response.status_code != 404:
            raise
        logger.info("%s not in the release folder; trying archived/", name)
        return download_file(
            client,
            archive_url(version, archived=True, kind=kind),
            dest,
            expected_sha256=expected,
            progress=progress,
        )


def latest_version(client: httpx.Client) -> str:
    """The current ChEMBL release, read from the ``latest/README`` file.

    This is the file ``chembl_downloader.latest()`` reads, fetched with retries,
    because the EBI server is often slower than that function's fixed 5 s timeout.
    """
    text = request_with_retry(client, "GET", LATEST_README_URL).text
    for line in text.splitlines():
        if line.startswith("* Release:"):
            return line.removeprefix("* Release:").strip().removeprefix("chembl_")
    raise ValueError(f"No release line in {LATEST_README_URL}")


def download_chembl(
    data_dir: Path,
    version: str | None = None,
    *,
    keep_archive: bool = False,
    client: httpx.Client | None = None,
    downloader: ModuleType | None = None,
    progress: bool = False,
) -> ChemblRelease:
    """Download, verify, and extract the ChEMBL SQLite release ``version`` (default: latest)."""
    downloader = downloader or _downloader()
    own_client = client is None
    client = client or make_client()
    try:
        version = str(version) if version else latest_version(client)
        base = data_dir / SOURCE
        release_dir = base / version
        release_dir.mkdir(parents=True, exist_ok=True)
        manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=version)
        database = release_dir / f"chembl_{format_version(version)}.db"

        if manifest.complete and database.is_file():
            logger.info("ChEMBL %s is already complete at %s", version, database)
            return ChemblRelease(version, release_dir, database)

        if database.exists() and not manifest.is_done("sqlite"):
            logger.warning("Removing unverified (possibly partial) %s", database.name)
            database.unlink()

        if not database.exists():
            archive = release_dir / f"chembl_{format_version(version)}_sqlite.tar.gz"
            if not (manifest.is_done("sqlite_archive") and archive.is_file()):
                checksums = fetch_checksums(client, version)
                result = _download_archive(
                    client, release_dir, version, checksums, progress=progress
                )
                manifest.record("sqlite_archive", status="complete", **result.as_record())
    finally:
        if own_client:
            client.close()

    with _chembl_home(base):
        logger.info("Extracting ChEMBL %s (this takes a while)", version)
        extracted = Path(downloader.download_extract_sqlite(version=version, retain=keep_archive))

    if extracted.resolve() != database.resolve():
        raise ChemblVerificationError(f"Expected {database}, chembl_downloader gave {extracted}")
    logger.info("Verifying %s", database.name)
    counts = verify_chembl_sqlite(database, version)
    manifest.record(
        "sqlite",
        status="complete",
        file=database.name,
        size=database.stat().st_size,
        table_counts=counts,
        archive_retained=keep_archive,
    )
    manifest.mark_complete()
    logger.info("ChEMBL %s ready at %s", version, database)
    return ChemblRelease(version, release_dir, database)


def dump_name(version: str) -> str:
    return f"chembl_{format_version(version)}_postgresql.dmp"


def _extract_dump(archive: Path, dest: Path) -> int:
    """Stream the ``.dmp`` member of ``archive`` to ``dest`` atomically; return its size.

    Only the dump member is read, and it is written under our own name, so
    member paths in the archive never decide where files go.
    """
    part = dest.with_name(dest.name + ".part")
    with tarfile.open(archive, mode="r|gz") as tar:
        for member in tar:
            if member.isfile() and member.name.endswith("_postgresql.dmp"):
                source = tar.extractfile(member)
                if source is None:  # pragma: no cover - isfile() guarantees a stream
                    break
                with source, part.open("wb") as fh:
                    shutil.copyfileobj(source, fh, length=1 << 20)
                if part.stat().st_size != member.size:
                    part.unlink()
                    raise ChemblVerificationError(f"{member.name} was truncated on extraction")
                os.replace(part, dest)
                return member.size
    raise ChemblVerificationError(f"{archive.name} contains no *_postgresql.dmp file")


def download_chembl_dump(
    data_dir: Path,
    version: str | None = None,
    *,
    keep_archive: bool = False,
    client: httpx.Client | None = None,
    progress: bool = False,
) -> ChemblDump:
    """Download and verify the PostgreSQL dump of ChEMBL ``version`` (default: latest)."""
    own_client = client is None
    client = client or make_client()
    try:
        version = str(version) if version else latest_version(client)
        release_dir = data_dir / SOURCE / version
        release_dir.mkdir(parents=True, exist_ok=True)
        manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=version)
        dump = release_dir / dump_name(version)
        if manifest.is_done("postgresql_dump") and dump.is_file():
            logger.info("ChEMBL %s dump already downloaded: %s", version, dump)
            return ChemblDump(version, release_dir, dump)

        archive = release_dir / archive_name(version, "postgresql")
        if not (manifest.is_done("postgresql_archive") and archive.is_file()):
            checksums = fetch_checksums(client, version)
            result = _download_archive(
                client, release_dir, version, checksums, progress=progress, kind="postgresql"
            )
            manifest.record("postgresql_archive", status="complete", **result.as_record())
    finally:
        if own_client:
            client.close()

    logger.info("Extracting %s", dump.name)
    size = _extract_dump(archive, dump)
    manifest.record(
        "postgresql_dump",
        status="complete",
        file=dump.name,
        size=size,
        archive_retained=keep_archive,
    )
    if not keep_archive:
        archive.unlink()
    manifest.mark_complete()
    logger.info("ChEMBL %s dump ready at %s", version, dump)
    return ChemblDump(version, release_dir, dump)
