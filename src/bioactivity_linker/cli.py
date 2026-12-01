"""Command-line entry point."""

from __future__ import annotations

import json
import logging
from enum import StrEnum
from pathlib import Path
from typing import Annotated

import typer

from bioactivity_linker.config import get_settings

app = typer.Typer(
    name="bioactivity-linker",
    help="Prepare and link bioactivity and structure data.",
    no_args_is_help=True,
)
download_app = typer.Typer(help="Download source data into DATA_DIR.", no_args_is_help=True)
load_app = typer.Typer(help="Build queryable tables from downloaded data.", no_args_is_help=True)
app.add_typer(download_app, name="download")
app.add_typer(load_app, name="load")


class PdbPart(StrEnum):
    ccd = "ccd"
    seqres = "seqres"
    ligands = "ligands"


DataDir = Annotated[
    Path | None,
    typer.Option(help="Data directory (default: DATA_DIR from the environment or .env)."),
]


@app.callback()
def main(
    verbose: Annotated[bool, typer.Option("--verbose", "-v", help="Debug logging.")] = False,
) -> None:
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    logging.getLogger("httpx").setLevel(logging.DEBUG if verbose else logging.WARNING)


def _data_dir(value: Path | None) -> Path:
    return value if value is not None else get_settings().data_dir


@download_app.command("pdb")
def download_pdb_command(
    data_dir: DataDir = None,
    release: Annotated[
        str | None,
        typer.Option(
            help="Release label; default resumes the latest incomplete release "
            "or starts one named after today's UTC date."
        ),
    ] = None,
    part: Annotated[
        list[PdbPart] | None, typer.Option(help="Download only these parts (repeatable).")
    ] = None,
    batch_size: Annotated[int, typer.Option(min=1, help="Entries per GraphQL request.")] = 100,
    workers: Annotated[int, typer.Option(min=1, help="Parallel GraphQL requests.")] = 4,
    limit: Annotated[
        int | None, typer.Option(min=1, help="Only the first N entries (for testing).")
    ] = None,
    progress: Annotated[bool, typer.Option(help="Show progress bars.")] = True,
) -> None:
    """Download the CCD, all SEQRES sequences, and ligand placements (no coordinate files)."""
    from bioactivity_linker.ingestion.sources.pdb import PARTS, download_pdb

    parts = [p.value for p in part] if part else list(PARTS)
    result = download_pdb(
        _data_dir(data_dir),
        release=release,
        parts=parts,
        batch_size=batch_size,
        workers=workers,
        limit=limit,
        progress=progress,
    )
    typer.echo(f"PDB release {result.release} in {result.directory}")
    for name, status in result.parts.items():
        typer.echo(f"  {name}: {status}")
    if result.ligands and result.ligands.failed_ids:
        typer.echo(f"  {len(result.ligands.failed_ids)} entries failed; re-run to retry them")
    if any(status not in {"complete", "partial"} for status in result.parts.values()):
        raise typer.Exit(1)


@download_app.command("chembl")
def download_chembl_command(
    data_dir: DataDir = None,
    version: Annotated[str | None, typer.Option(help="ChEMBL version (default: latest).")] = None,
    keep_archive: Annotated[bool, typer.Option(help="Keep the .tar.gz after extraction.")] = False,
    progress: Annotated[bool, typer.Option(help="Show progress bars.")] = True,
) -> None:
    """Download the ChEMBL SQLite release with chembl_downloader, verified."""
    from bioactivity_linker.ingestion.sources.chembl import download_chembl

    release = download_chembl(
        _data_dir(data_dir), version, keep_archive=keep_archive, progress=progress
    )
    typer.echo(f"ChEMBL {release.version}: {release.database}")


@load_app.command("pdb")
def load_pdb_command(
    data_dir: DataDir = None,
    release: Annotated[
        str | None, typer.Option(help="Release label (default: latest downloaded).")
    ] = None,
    database_url: Annotated[
        str | None,
        typer.Option(help="SQLAlchemy URL to load into (default: pdb.sqlite in the release)."),
    ] = None,
) -> None:
    """Parse a downloaded PDB release into database tables."""
    from bioactivity_linker.ingestion.sources.pdb import load_pdb

    source_dir = _data_dir(data_dir) / "pdb"
    if release is None:
        releases = sorted(p.name for p in source_dir.glob("*") if (p / "manifest.json").exists())
        if not releases:
            typer.echo(f"No PDB release found in {source_dir}", err=True)
            raise typer.Exit(1)
        release = releases[-1]
    location, counts = load_pdb(source_dir / release, database_url=database_url)
    typer.echo(f"Loaded PDB release {release} into {location}")
    for table, count in counts.items():
        typer.echo(f"  {table}: {count}")


@app.command()
def status(data_dir: DataDir = None) -> None:
    """Show the state of all downloaded releases."""
    root = _data_dir(data_dir)
    manifests = sorted(root.glob("*/*/manifest.json"))
    if not manifests:
        typer.echo(f"No downloads in {root}")
        return
    for path in manifests:
        data = json.loads(path.read_text(encoding="utf-8"))
        state = "complete" if data.get("complete") else "incomplete"
        typer.echo(f"{data['source']} {data['release']}: {state}")
        for name, item in sorted(data.get("items", {}).items()):
            typer.echo(f"  {name}: {item.get('status')}")
