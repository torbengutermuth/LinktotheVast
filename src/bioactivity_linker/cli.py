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
db_app = typer.Typer(help="Inspect the PostgreSQL databases.", no_args_is_help=True)
app.add_typer(download_app, name="download")
app.add_typer(load_app, name="load")
app.add_typer(db_app, name="db")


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


class ChemblFormat(StrEnum):
    postgresql = "postgresql"
    sqlite = "sqlite"


class RestoreRunner(StrEnum):
    auto = "auto"
    docker = "docker"
    local = "local"


DatabaseUrl = Annotated[
    str | None,
    typer.Option(help="SQLAlchemy URL (default: DATABASE_URL from the environment or .env)."),
]


def _fail(message: str) -> typer.Exit:
    typer.echo(message, err=True)
    return typer.Exit(1)


def _database_url(value: str | None) -> str:
    from bioactivity_linker.db import DatabaseNotConfiguredError, require_url

    try:
        return require_url(value or get_settings().database_url)
    except DatabaseNotConfiguredError as exc:
        raise _fail(str(exc)) from None


@download_app.command("chembl")
def download_chembl_command(
    data_dir: DataDir = None,
    version: Annotated[str | None, typer.Option(help="ChEMBL version (default: latest).")] = None,
    fmt: Annotated[
        ChemblFormat,
        typer.Option(
            "--format", help="postgresql: dump for `load chembl`; sqlite: ready-to-query file."
        ),
    ] = ChemblFormat.postgresql,
    keep_archive: Annotated[bool, typer.Option(help="Keep the .tar.gz after extraction.")] = False,
    progress: Annotated[bool, typer.Option(help="Show progress bars.")] = True,
) -> None:
    """Download a ChEMBL release (PostgreSQL dump or SQLite), checksum-verified."""
    from bioactivity_linker.ingestion.sources import chembl

    if fmt is ChemblFormat.postgresql:
        dump = chembl.download_chembl_dump(
            _data_dir(data_dir), version, keep_archive=keep_archive, progress=progress
        )
        typer.echo(f"ChEMBL {dump.version}: {dump.dump}")
        return
    release = chembl.download_chembl(
        _data_dir(data_dir), version, keep_archive=keep_archive, progress=progress
    )
    typer.echo(f"ChEMBL {release.version}: {release.database}")


@load_app.command("pdb")
def load_pdb_command(
    data_dir: DataDir = None,
    release: Annotated[
        str | None, typer.Option(help="Release label (default: latest downloaded).")
    ] = None,
    database_url: DatabaseUrl = None,
    sqlite: Annotated[
        bool, typer.Option("--sqlite", help="Build pdb.sqlite in the release instead.")
    ] = False,
) -> None:
    """Parse a downloaded PDB release into schema pdb_staging (or pdb.sqlite)."""
    from bioactivity_linker.ingestion.sources.pdb import load_pdb

    if sqlite and database_url:
        raise _fail("--sqlite and --database-url exclude each other")
    url = None if sqlite else _database_url(database_url)
    source_dir = _data_dir(data_dir) / "pdb"
    if release is None:
        releases = sorted(p.name for p in source_dir.glob("*") if (p / "manifest.json").exists())
        if not releases:
            raise _fail(f"No PDB release found in {source_dir}")
        release = releases[-1]
    location, counts = load_pdb(source_dir / release, database_url=url)
    typer.echo(f"Loaded PDB release {release} into {location}")
    for table, count in counts.items():
        typer.echo(f"  {table}: {count}")


@load_app.command("chembl")
def load_chembl_command(
    data_dir: DataDir = None,
    version: Annotated[
        str | None, typer.Option(help="ChEMBL version (default: latest downloaded dump).")
    ] = None,
    database_url: Annotated[
        str | None,
        typer.Option(
            help="Server URL; the database name is replaced by chembl_<version> "
            "(default: CHEMBL_DATABASE_URL, else DATABASE_URL)."
        ),
    ] = None,
    jobs: Annotated[int, typer.Option(min=1, help="Parallel pg_restore jobs.")] = 4,
    runner: Annotated[
        RestoreRunner,
        typer.Option(help="Where pg_restore runs: in the compose service, or on this host."),
    ] = RestoreRunner.auto,
    replace: Annotated[
        bool, typer.Option(help="Replace an existing chembl_<version> database.")
    ] = False,
) -> None:
    """Restore a downloaded ChEMBL dump into its own database, chembl_<version>."""
    from bioactivity_linker.ingestion.sources.chembl_postgres import (
        ChemblRestoreError,
        restore_chembl,
    )

    root = _data_dir(data_dir)
    url = _database_url(database_url or get_settings().chembl_server_url)
    if version is None:
        found = [p.parent.name for p in (root / "chembl").glob("*/chembl_*_postgresql.dmp")]
        if not found:
            raise _fail(f"No ChEMBL dump in {root / 'chembl'}; run `download chembl` first")
        version = max(found, key=lambda v: [int(x) for x in v.split(".") if x.isdigit()])
    try:
        result = restore_chembl(root, version, url, jobs=jobs, runner=runner.value, replace=replace)
    except ChemblRestoreError as exc:
        raise _fail(str(exc)) from None
    verb = "already restored as" if result.skipped else "restored as"
    typer.echo(f"ChEMBL {result.version} {verb} database {result.database} on {result.server}")
    for table, count in result.counts.items():
        typer.echo(f"  {table}: {count}")


@db_app.command("check")
def db_check_command(database_url: DatabaseUrl = None) -> None:
    """Connect to the linker database and show its schemas and ChEMBL databases."""
    from sqlalchemy import text
    from sqlalchemy.exc import OperationalError

    from bioactivity_linker.db import make_engine, redact

    url = _database_url(database_url)
    engine = make_engine(url)
    try:
        with engine.connect() as conn:
            version = conn.execute(text("SHOW server_version")).scalar_one()
            schemas = conn.execute(
                text(
                    "SELECT nspname FROM pg_namespace WHERE nspname NOT LIKE 'pg\\_%' "
                    "AND nspname <> 'information_schema' ORDER BY 1"
                )
            ).scalars()
            schemas = list(schemas)
            chembl = conn.execute(
                text("SELECT datname FROM pg_database WHERE datname LIKE 'chembl\\_%' ORDER BY 1")
            ).scalars()
            chembl = list(chembl)
            revision = None
            if conn.execute(text("SELECT to_regclass('public.alembic_version')")).scalar():
                revision = conn.execute(text("SELECT version_num FROM alembic_version")).scalar()
    except OperationalError as exc:
        raise _fail(
            f"Cannot connect to {redact(url)}: {exc.orig}\n"
            "Is the server running? Try `docker compose ps` / `docker compose up -d`."
        ) from None
    finally:
        engine.dispose()
    typer.echo(f"Connected to {redact(url)} (PostgreSQL {version})")
    typer.echo(f"  schemas: {', '.join(schemas) or '-'}")
    typer.echo(f"  migrations: {revision or 'none applied (run `uv run alembic upgrade head`)'}")
    typer.echo(f"  ChEMBL databases: {', '.join(chembl) or '-'}")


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
