"""Register a PDBbind release that was downloaded by hand (decision D17).

PDBbind can't be fetched by script: downloads need a registered login, and
v2020 is the last release that is free (2021 and later are sold as PDBbind+).
So ``linktothevast download pdbbind --from PATH`` takes what the owner
downloaded, an archive of index files (v2020's
``PDBbind_v2020_plain_text_index.tar.gz``, or the v2020.R1 index package) or
its unpacked ``index/`` folder, and copies only the index files the loader
reads into ``DATA_DIR/pdbbind/<release>/index/``. The structure archives are never
needed: the structures come from the PDB.

As for the other sources, ``manifest.json`` records every file (size,
SHA-256) and the release is ``complete`` only when the required files are
there. Files are written atomically. Archive members are read by name and
written to a fixed directory, never extracted with their own paths, so an
archive cannot write anywhere else.
"""

from __future__ import annotations

import hashlib
import logging
import tarfile
from dataclasses import dataclass, field
from pathlib import Path

from linktothevast.ingestion.base import MANIFEST_NAME, Manifest, atomic_write_bytes
from linktothevast.ingestion.sources.pdbbind.index import DATA_FILES, INDEX_FILES, OPTIONAL_FILES

logger = logging.getLogger(__name__)

SOURCE = "pdbbind"
DEFAULT_RELEASE = "2020"
INDEX_DIR = "index"
#: An index file is a few MB; anything much larger is not what we are looking for.
MAX_INDEX_BYTES = 200_000_000


class PdbbindFilesError(RuntimeError):
    """The given archive or folder does not contain the required index files."""


@dataclass
class PdbbindRegistration:
    release: str
    directory: Path
    #: Index prefix → file name in ``index/``.
    files: dict[str, str] = field(default_factory=dict)
    missing_optional: list[str] = field(default_factory=list)
    complete: bool = False


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _pick(names: list[str], prefix: str) -> str | None:
    """The one name whose base name is ``<prefix>.<suffix>``; error if several."""
    found = [n for n in names if Path(n).name.startswith(prefix + ".")]
    if len(found) > 1:
        raise PdbbindFilesError(f"Several files for {prefix}: {', '.join(sorted(found))}")
    return found[0] if found else None


def _read_archive(archive: Path) -> dict[str, tuple[str, bytes]]:
    """Index prefix → (base name, content) of the index files in a tar archive."""
    found: dict[str, tuple[str, bytes]] = {}
    with tarfile.open(archive) as tar:
        members = {m.name: m for m in tar.getmembers() if m.isfile()}
        for prefix in INDEX_FILES:
            name = _pick(list(members), prefix)
            if name is None:
                continue
            member = members[name]
            if member.size > MAX_INDEX_BYTES:
                raise PdbbindFilesError(f"{name} is {member.size} bytes; not an index file")
            handle = tar.extractfile(member)
            assert handle is not None  # a regular file
            found[prefix] = (Path(name).name, handle.read())
    return found


def _read_folder(folder: Path) -> dict[str, tuple[str, bytes]]:
    """Same for an unpacked folder (the files directly in it or in ``index/``)."""
    candidates = [p for d in (folder, folder / INDEX_DIR) if d.is_dir() for p in d.iterdir()]
    files = [p for p in candidates if p.is_file()]
    found: dict[str, tuple[str, bytes]] = {}
    for prefix in INDEX_FILES:
        name = _pick([str(p) for p in files], prefix)
        if name is None:
            continue
        path = Path(name)
        if path.stat().st_size > MAX_INDEX_BYTES:
            raise PdbbindFilesError(f"{path} is {path.stat().st_size} bytes; not an index file")
        found[prefix] = (path.name, path.read_bytes())
    return found


def register_pdbbind(
    data_dir: Path, source: Path, *, release: str = DEFAULT_RELEASE
) -> PdbbindRegistration:
    """Copy the index files of ``source`` (archive or folder) into ``DATA_DIR/pdbbind/<release>``.

    Idempotent: files whose content is already recorded are not rewritten.
    Raises :class:`PdbbindFilesError` if a required index file is missing.
    """
    directory = data_dir / SOURCE / release
    if not source.exists():
        raise PdbbindFilesError(f"{source} does not exist")
    found = _read_folder(source) if source.is_dir() else _read_archive(source)
    if not any(p in found for p in DATA_FILES):
        raise PdbbindFilesError(
            f"{source} has no {' or '.join(DATA_FILES)} file; expected PDBbind's plain-text "
            "index (e.g. PDBbind_v2020_plain_text_index.tar.gz or its index/ folder)"
        )

    manifest = Manifest.load_or_create(directory, source=SOURCE, release=release)
    result = PdbbindRegistration(release, directory)
    source_info = {"from": source.name}
    if source.is_file():
        source_info["sha256"] = _file_sha256(source)
        source_info["bytes"] = source.stat().st_size
    for prefix, (name, content) in sorted(found.items()):
        digest = _sha256(content)
        target = directory / INDEX_DIR / name
        item = manifest.items.get(prefix, {})
        if not (manifest.is_done(prefix) and item.get("sha256") == digest and target.exists()):
            atomic_write_bytes(target, content)
            logger.info("Wrote %s (%d bytes)", target, len(content))
        manifest.record(
            prefix,
            status="complete",
            file=f"{INDEX_DIR}/{name}",
            bytes=len(content),
            sha256=digest,
            source=source_info,
        )
        result.files[prefix] = name
    result.missing_optional = [p for p in OPTIONAL_FILES if p not in found]
    for prefix in result.missing_optional:
        logger.warning("%s has no %s file; it is optional", source, prefix)
    manifest.mark_complete(True)
    result.complete = True
    return result


def index_files(release_dir: Path) -> dict[str, Path]:
    """Index prefix → path of the registered files of a complete release."""
    if not (release_dir / MANIFEST_NAME).exists():
        raise PdbbindFilesError(
            f"PDBbind {release_dir.name} is not registered; run `download pdbbind --from PATH`"
        )
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=release_dir.name)
    if not manifest.complete:
        raise PdbbindFilesError(
            f"PDBbind {release_dir.name} is not registered; run `download pdbbind --from PATH`"
        )
    return {
        prefix: release_dir / manifest.items[prefix]["file"]
        for prefix in INDEX_FILES
        if manifest.is_done(prefix)
    }
