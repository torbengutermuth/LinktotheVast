"""Download one PDB release into ``DATA_DIR/pdb/<release>/``.

A release is labelled by its UTC download date. The four parts (``ccd``,
``seqres``, ``ligands``, ``sifts``) are recorded separately in the release manifest;
the release is complete when all four are. ``sifts`` (EBI's chain-to-UniProt map,
D21) was added later: an older release gets it with ``--part sifts``.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import httpx

from linktothevast.ingestion.base import Manifest, resolve_release
from linktothevast.ingestion.http import RetryPolicy, download_file, make_client
from linktothevast.ingestion.sources.pdb import ccd, ligands, seqres, sifts

logger = logging.getLogger(__name__)

SOURCE = "pdb"
PARTS = ("ccd", "seqres", "ligands", "sifts")
FILES = {
    "ccd": (ccd.CCD_URL, ccd.CCD_FILE),
    "seqres": (seqres.SEQRES_URL, seqres.SEQRES_FILE),
    "sifts": (sifts.SIFTS_URL, sifts.SIFTS_FILE),
}


@dataclass
class PdbDownloadResult:
    release: str
    directory: Path
    complete: bool
    parts: dict[str, str] = field(default_factory=dict)
    ligands: ligands.LigandDownloadSummary | None = None


def download_pdb(
    data_dir: Path,
    *,
    release: str | None = None,
    parts: Iterable[str] = PARTS,
    batch_size: int = ligands.DEFAULT_BATCH_SIZE,
    workers: int = 4,
    limit: int | None = None,
    client: httpx.Client | None = None,
    policy: RetryPolicy | None = None,
    progress: bool = False,
) -> PdbDownloadResult:
    """Download the requested parts of a PDB release, skipping finished ones."""
    parts = list(parts)
    unknown = set(parts) - set(PARTS)
    if unknown:
        raise ValueError(f"unknown PDB parts: {', '.join(sorted(unknown))}")
    source_dir = data_dir / SOURCE
    release = resolve_release(source_dir, release)
    release_dir = source_dir / release
    release_dir.mkdir(parents=True, exist_ok=True)
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=release)
    result = PdbDownloadResult(release, release_dir, complete=False)

    own_client = client is None
    client = client or make_client()
    try:
        for part in parts:
            if part in FILES:
                url, name = FILES[part]
                path = release_dir / name
                if manifest.is_done(part) and path.is_file():
                    logger.info("%s already downloaded", name)
                else:
                    logger.info("Downloading %s", url)
                    download = download_file(client, url, path, policy=policy, progress=progress)
                    manifest.record(part, status="complete", **download.as_record())
            else:
                if ligands.is_current(manifest):
                    logger.info("Ligand data already downloaded")
                else:
                    result.ligands = ligands.download_ligands(
                        client,
                        release_dir,
                        manifest,
                        batch_size=batch_size,
                        workers=workers,
                        limit=limit,
                        policy=policy,
                        progress=progress,
                    )
            result.parts[part] = manifest.items[part]["status"]
    finally:
        if own_client:
            client.close()

    result.complete = all(manifest.is_done(p) for p in FILES) and ligands.is_current(manifest)
    manifest.mark_complete(result.complete)
    return result
