"""Command-line entry point."""

from __future__ import annotations

import json
import logging
from enum import StrEnum
from pathlib import Path
from typing import Annotated

import typer

from linktothevast.config import get_settings

app = typer.Typer(
    name="linktothevast",
    help="Prepare and link bioactivity and structure data.",
    no_args_is_help=True,
)
download_app = typer.Typer(help="Download source data into DATA_DIR.", no_args_is_help=True)
load_app = typer.Typer(help="Build queryable tables from downloaded data.", no_args_is_help=True)
db_app = typer.Typer(help="Inspect the PostgreSQL databases.", no_args_is_help=True)
build_app = typer.Typer(
    help="Build the structure and activity tables of schema core.", no_args_is_help=True
)
app.add_typer(download_app, name="download")
app.add_typer(load_app, name="load")
link_app = typer.Typer(
    help="Link structure and activity data (schema derived).", no_args_is_help=True
)
registry_app = typer.Typer(
    help="Molecule registry experiment (schema registry, RDKit registration hash).",
    no_args_is_help=True,
)
app.add_typer(build_app, name="build")
app.add_typer(link_app, name="link")
app.add_typer(registry_app, name="registry")
app.add_typer(db_app, name="db")


class PdbPart(StrEnum):
    ccd = "ccd"
    seqres = "seqres"
    ligands = "ligands"
    sifts = "sifts"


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
    from linktothevast.ingestion.sources.pdb import PARTS, download_pdb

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
    from linktothevast.db import DatabaseNotConfiguredError, require_url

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
    from linktothevast.ingestion.sources import chembl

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


#: Default of `download|load pdbbind`, duplicated here so `--help` needs no imports
#: (tests/unit/test_cli.py checks it against pdbbind.download.DEFAULT_RELEASE).
DEFAULT_PDBBIND_RELEASE = "2020"

PdbbindRelease = Annotated[
    str,
    typer.Option(help="PDBbind release label (v2020 is the last free release)."),
]


@download_app.command("pdbbind")
def download_pdbbind_command(
    source: Annotated[
        Path,
        typer.Option(
            "--from",
            help="The index archive (PDBbind_v2020_plain_text_index.tar.gz, or v2020.R1's "
            "index package), or its unpacked index/ folder, downloaded by hand (needs a "
            "registered login).",
        ),
    ],
    data_dir: DataDir = None,
    release: PdbbindRelease = DEFAULT_PDBBIND_RELEASE,
) -> None:
    """Register a hand-downloaded PDBbind release: copy and hash its index files (no network)."""
    from linktothevast.ingestion.sources.pdbbind.download import (
        PdbbindFilesError,
        register_pdbbind,
    )

    try:
        result = register_pdbbind(_data_dir(data_dir), source, release=release)
    except PdbbindFilesError as exc:
        raise _fail(str(exc)) from None
    typer.echo(f"PDBbind {result.release} in {result.directory}")
    for prefix, name in result.files.items():
        typer.echo(f"  {prefix}: {name}")
    for prefix in result.missing_optional:
        typer.echo(f"  {prefix}: missing (optional)")


@load_app.command("pdbbind")
def load_pdbbind_command(
    data_dir: DataDir = None,
    release: PdbbindRelease = DEFAULT_PDBBIND_RELEASE,
    database_url: DatabaseUrl = None,
) -> None:
    """Parse a registered PDBbind release into schema pdbbind_staging (run `download pdbbind`)."""
    from linktothevast.ingestion.sources.pdbbind.download import PdbbindFilesError
    from linktothevast.ingestion.sources.pdbbind.load import load_pdbbind

    url = _database_url(database_url)
    try:
        result = load_pdbbind(_data_dir(data_dir) / "pdbbind" / release, url)
    except PdbbindFilesError as exc:
        raise _fail(str(exc)) from None
    typer.echo(f"Loaded PDBbind {result.version or result.release} into {result.location}")
    for table, count in result.counts.items():
        typer.echo(f"  {table}: {count}")
    typer.echo(f"  lines: {result.parse.lines}")
    for reason, count in sorted(result.parse.by_reason.items()):
        typer.echo(f"  not usable, {reason}: {count}")
    typer.echo(
        f"  -logK differs from PDBbind's column by > 0.015: {result.parse.neg_log_mismatches}"
    )


BindingdbRelease = Annotated[
    str | None,
    typer.Option(
        help="BindingDB release (YYYYMM). Download: default the newest on bindingdb.org; "
        "load: default the newest downloaded."
    ),
]


@download_app.command("bindingdb")
def download_bindingdb_command(
    data_dir: DataDir = None,
    release: BindingdbRelease = None,
    source: Annotated[
        Path | None,
        typer.Option(
            "--from",
            help="Register a hand-downloaded BindingDB_All_<YYYYMM>_tsv.zip (e.g. an archived "
            "release) instead of downloading.",
        ),
    ] = None,
    progress: Annotated[bool, typer.Option(help="Show a progress bar.")] = True,
) -> None:
    """Download BindingDB's full TSV (BindingDB_All_<YYYYMM>_tsv.zip, MD5-checked; D18)."""
    from linktothevast.ingestion.sources.bindingdb.download import (
        BindingdbFilesError,
        download_bindingdb,
        register_bindingdb,
    )

    try:
        if source is not None:
            result = register_bindingdb(_data_dir(data_dir), source)
        else:
            result = download_bindingdb(_data_dir(data_dir), release, progress=progress)
    except BindingdbFilesError as exc:
        raise _fail(str(exc)) from None
    state = "already downloaded" if result.skipped else "downloaded"
    typer.echo(f"BindingDB {result.release} {state}: {result.archive}")


@load_app.command("bindingdb")
def load_bindingdb_command(
    data_dir: DataDir = None,
    release: BindingdbRelease = None,
    database_url: DatabaseUrl = None,
) -> None:
    """Parse a downloaded BindingDB release into schema bindingdb_staging (D18)."""
    from linktothevast.ingestion.sources.bindingdb.download import (
        SOURCE,
        BindingdbFilesError,
        latest_release,
    )
    from linktothevast.ingestion.sources.bindingdb.load import load_bindingdb

    url = _database_url(database_url)
    root = _data_dir(data_dir)
    try:
        release = release or latest_release(root)
        result = load_bindingdb(root / SOURCE / release, url)
    except BindingdbFilesError as exc:
        raise _fail(str(exc)) from None
    typer.echo(f"Loaded BindingDB {result.release} into {result.location}")
    for table, count in result.counts.items():
        typer.echo(f"  {table}: {count}")
    for source, count in result.by_source.most_common():
        typer.echo(f"  lines from {source or '(none)'}: {count}")
    for reason, count in sorted(result.skipped.items()):
        typer.echo(f"  not usable, {reason}: {count}")
    typer.echo(f"  unparsed measurement values: {result.unparsed_values}")


@download_app.command("uniprot")
def download_uniprot_command(
    data_dir: DataDir = None,
    database_url: DatabaseUrl = None,
    batch_size: Annotated[
        int, typer.Option(min=1, max=1000, help="Accessions per UniProt request.")
    ] = 500,
) -> None:
    """Fetch the UniProt sequence of every accession in ids.public_target_accessions (D21).

    Run after the builds; only accessions not yet in the current UniProt release's
    directory are fetched."""
    from linktothevast.ingestion.sources.uniprot.download import (
        UniprotFilesError,
        download_uniprot,
    )
    from linktothevast.ingestion.sources.uniprot.load import accessions_from_database

    url = _database_url(database_url)
    try:
        accessions = accessions_from_database(url)
    except UniprotFilesError as exc:
        raise _fail(str(exc)) from None
    result = download_uniprot(
        _data_dir(data_dir),
        accessions,
        batch_size=batch_size,
        progress=lambda done, total: typer.echo(f"  {done}/{total} accessions", err=True),
    )
    typer.echo(f"UniProt {result.release} in {result.directory}")
    typer.echo(f"  accessions: {result.requested} ({result.fetched} fetched now)")
    for resolved, count in sorted(result.by_resolved.items()):
        typer.echo(f"  {resolved}: {count}")


@load_app.command("uniprot")
def load_uniprot_command(
    data_dir: DataDir = None,
    release: Annotated[
        str | None,
        typer.Option(help="UniProt release (e.g. 2026_04); default the newest downloaded."),
    ] = None,
    database_url: DatabaseUrl = None,
) -> None:
    """Load the downloaded UniProt sequences into schema uniprot_staging (D21)."""
    from linktothevast.ingestion.sources.uniprot.download import (
        SOURCE,
        UniprotFilesError,
        latest_release,
    )
    from linktothevast.ingestion.sources.uniprot.load import load_uniprot

    url = _database_url(database_url)
    root = _data_dir(data_dir)
    try:
        release = release or latest_release(root)
        result = load_uniprot(root / SOURCE / release, url)
    except UniprotFilesError as exc:
        raise _fail(str(exc)) from None
    typer.echo(f"Loaded UniProt {result.release} into {result.location}")
    for table, count in result.counts.items():
        typer.echo(f"  {table}: {count}")
    for resolved, count in sorted(result.by_resolved.items()):
        typer.echo(f"  {resolved}: {count}")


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
    from linktothevast.ingestion.sources.pdb import load_pdb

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
    from linktothevast.ingestion.sources.chembl_postgres import (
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


Sample = Annotated[
    int | None,
    typer.Option(
        min=2,
        help="Build only 1/N of the molecules (bucket rule, decision D14), for fast "
        "iteration; use a separate database such as linker_sample.",
    ),
]

Workers = Annotated[
    int | None,
    typer.Option(min=1, help="Processes for molecule standardization (default: CPUs - 2)."),
]

MaxTautomers = Annotated[
    int | None,
    typer.Option(
        min=1,
        help="Limit of the tautomer enumeration behind the canonical tautomer (RDKit "
        "MaxTautomers and MaxTransforms; default 100). Larger is slower but more "
        "robust for large molecules; link only sides built with the same limit.",
    ),
]
DataRelease = Annotated[
    str | None,
    typer.Option(
        help="Data release label recorded in build_info and the link runs (D20; "
        "default: YYYY.MM of today, UTC)."
    ),
]


#: Defaults of `link sequences` and `link molecules`, duplicated here so `--help`
#: needs no heavy imports (tests/unit/test_cli.py checks they agree).
DEFAULT_MIN_SCAFFOLD_ATOMS = 7
DEFAULT_CHUNK_SIZE = 2_000
STORE_MIN_IDENTITY = 70.0
STORE_MIN_COVERAGE = 50.0


def _default_threads() -> int:
    import os

    return max(1, (os.cpu_count() or 2) - 2)


def _version_key(version: str) -> list[int]:
    return [int(x) for x in version.split(".") if x.isdigit()]


def _print_build(result: object) -> None:
    from linktothevast.ingestion.entries import BuildResult

    assert isinstance(result, BuildResult)
    for table, count in result.counts.items():
        typer.echo(f"  {table}: {count}")
    typer.echo(
        f"Molecules merged by registration hash: {result.duplicate_molecules} hashes shared by "
        f"{result.duplicate_molecules + result.merged_molecules} source molecules"
        + (
            f" ({result.merged_different_inchikeys} with different InChIKeys)"
            if result.merged_different_inchikeys
            else ""
        )
    )
    for key, sources in result.duplicate_examples:
        typer.echo(f"  {key}: {sources}")
    if result.duplicate_molecules > len(result.duplicate_examples):
        typer.echo("  ...")
    typer.echo(f"Not registered: {result.standardization_failures} source molecules")
    typer.echo(f"Parts without an InChI: {result.representation_failures}")
    typer.echo(
        f"Excluded parts: {result.counterion_parts} counter-ions/solvents, "
        f"{result.unwanted_parts} unwanted ligands; "
        f"{result.excluded_molecules} source molecules without a linkable part left out"
    )
    for name, path in result.reports.items():
        typer.echo(f"  report {name}: {path}")


@build_app.command("structure")
def build_structure_command(
    data_dir: DataDir = None,
    database_url: DatabaseUrl = None,
    workers: Workers = None,
    sample: Sample = None,
    max_tautomers: MaxTautomers = None,
    data_release: DataRelease = None,
) -> None:
    """Rebuild core.structure_* from schema pdb_staging (run `load pdb` first)."""
    from linktothevast.ingestion.entries import CoreTablesMissingError
    from linktothevast.ingestion.sources.pdb.entries import build_structure

    url = _database_url(database_url)
    try:
        result = build_structure(
            url,
            _data_dir(data_dir),
            workers=workers,
            sample=sample,
            max_tautomers=max_tautomers,
            data_release=data_release,
        )
    except CoreTablesMissingError as exc:
        raise _fail(str(exc)) from None
    typer.echo("Built the structure tables:")
    _print_build(result)


@build_app.command("activity")
def build_activity_command(
    data_dir: DataDir = None,
    database_url: DatabaseUrl = None,
    version: Annotated[
        str | None, typer.Option(help="ChEMBL version (default: latest restored).")
    ] = None,
    chembl_database_url: Annotated[
        str | None,
        typer.Option(
            help="ChEMBL server URL; the database name is replaced by chembl_<version> "
            "(default: CHEMBL_DATABASE_URL, else DATABASE_URL)."
        ),
    ] = None,
    workers: Workers = None,
    sample: Sample = None,
    max_tautomers: MaxTautomers = None,
    pdbbind: Annotated[
        bool,
        typer.Option(
            help="Include PDBbind's activities if schema pdbbind_staging is loaded (D17)."
        ),
    ] = True,
    bindingdb: Annotated[
        bool,
        typer.Option(
            help="Include BindingDB's activities (without its ChEMBL rows) if schema "
            "bindingdb_staging is loaded (D18)."
        ),
    ] = True,
    data_release: DataRelease = None,
) -> None:
    """Rebuild core.activity_* from a restored ChEMBL database (run `load chembl` first),
    with PDBbind's and BindingDB's activities if `load pdbbind|bindingdb` was run."""
    from linktothevast.db import with_database
    from linktothevast.ingestion.entries import CoreTablesMissingError
    from linktothevast.ingestion.sources.chembl import database_name
    from linktothevast.ingestion.sources.chembl_entries import build_activity

    root = _data_dir(data_dir)
    url = _database_url(database_url)
    server = _database_url(chembl_database_url or get_settings().chembl_server_url)
    if version is None:
        restored = [
            path.parent.name
            for path in (root / "chembl").glob("*/manifest.json")
            if json.loads(path.read_text(encoding="utf-8"))
            .get("items", {})
            .get("postgres", {})
            .get("status")
            == "complete"
        ]
        if not restored:
            raise _fail("No restored ChEMBL release found; run `load chembl` first")
        version = max(restored, key=_version_key)
    chembl_url = with_database(server, database_name(version))
    try:
        result = build_activity(
            url,
            chembl_url,
            root,
            workers=workers,
            sample=sample,
            max_tautomers=max_tautomers,
            include_pdbbind=pdbbind,
            include_bindingdb=bindingdb,
            data_release=data_release,
        )
    except CoreTablesMissingError as exc:
        raise _fail(str(exc)) from None
    others = [
        name
        for name, key in (("PDBbind", "pdbbind"), ("BindingDB", "bindingdb"))
        if f"{key}_activity_entries" in result.counts
    ]
    with_others = "".join(f" and {name}" for name in others)
    typer.echo(f"Built the activity tables from ChEMBL {version}{with_others}:")
    _print_build(result)


@link_app.command("molecules")
def link_molecules_command(
    database_url: DatabaseUrl = None,
    min_scaffold_atoms: Annotated[
        int,
        typer.Option(
            min=0,
            help="Scaffold links only for Bemis-Murcko scaffolds with at least this many "
            "heavy atoms, or on resources/scaffold_allow_list.toml (sugar rings); 0 links all.",
        ),
    ] = DEFAULT_MIN_SCAFFOLD_ATOMS,
    min_tanimoto: Annotated[
        float,
        typer.Option(
            min=0.01,
            max=1.0,
            help="Floor of the 'similar' links (Morgan radius 2, 2048 bits, stereo-free); "
            "lower floors give many more links.",
        ),
    ] = 0.5,
    workers: Annotated[
        int | None,
        typer.Option(min=1, help="Processes for the fingerprints, threads for the search."),
    ] = None,
) -> None:
    """Rebuild derived.molecule_links (run both builds first)."""
    from linktothevast.linking.molecule_links import LinkError, link_molecules
    from linktothevast.molecules.scaffolds import ScaffoldRule

    try:
        result = link_molecules(
            _database_url(database_url),
            scaffold_rule=ScaffoldRule.load(min_scaffold_atoms),
            min_tanimoto=min_tanimoto,
            workers=workers,
        )
    except LinkError as exc:
        raise _fail(str(exc)) from None
    tautomers = f", max {result.max_tautomers} tautomers" if result.max_tautomers else ""
    typer.echo(f"Linked molecules ({result.sample}{tautomers}):")
    for name, count in result.counts.items():
        typer.echo(f"  {name}: {count}")
    typer.echo(
        f"Scaffolds on both sides: {result.n_shared_scaffolds}, linked: "
        f"{result.n_linked_scaffolds} (>= {result.min_scaffold_atoms} heavy atoms or allow-listed)"
    )
    typer.echo(
        f"Fingerprints: {result.n_fingerprints}; part pairs with Tanimoto >= "
        f"{result.min_tanimoto}: {result.n_similar_pairs}"
    )
    for name, seconds in result.seconds.items():
        typer.echo(f"  {name}: {seconds:.0f} s")


@link_app.command("entries")
def link_entries_command(
    database_url: DatabaseUrl = None,
    selection_only: Annotated[
        bool,
        typer.Option(
            "--selection-only",
            help="Only re-rank the existing links (best link per copy and activity source), "
            "after a change of the selection rules; minutes instead of a full run.",
        ),
    ] = False,
) -> None:
    """Rebuild derived.entry_links and entry_link_details (run the other link steps first)."""
    from linktothevast.linking.entry_links import LinkError, link_entries, reselect_best_links

    try:
        if selection_only:
            result = reselect_best_links(_database_url(database_url))
        else:
            result = link_entries(_database_url(database_url))
    except LinkError as exc:
        raise _fail(str(exc)) from None
    if selection_only:
        typer.echo(f"Re-ranked the entry links ({result.sample}):")
        _print_best_links(result)
        return
    typer.echo(f"Linked entries ({result.sample}):")
    typer.echo(f"  ligand copies with a molecule link: {result.n_instances}")
    typer.echo(
        f"  (copy, activity target) with a touched, linked chain: {result.n_sites} "
        f"({result.n_sites_with_mutation} with a binding-site mutation)"
    )
    typer.echo(
        f"  entry links: {result.n_links} ({result.n_links_with_mutation} with a "
        "binding-site mutation)"
    )
    for name, count in result.by_type.items():
        typer.echo(f"    {name}: {count}")
    _print_best_links(result)


def _print_best_links(result: object) -> None:
    from linktothevast.linking.entry_links import EntryLinkResult

    assert isinstance(result, EntryLinkResult)
    typer.echo(
        f"  best links (per activity source): {result.n_best_links} for "
        f"{result.n_copies_linked} ligand copies ({result.n_copies_with_tie} with several "
        "equally good targets)"
    )
    for source, (n_links, n_copies) in result.best_by_source.items():
        typer.echo(f"    {source}: {n_links} best links for {n_copies} ligand copies")
    for name, seconds in result.seconds.items():
        typer.echo(f"  {name}: {seconds:.0f} s")


@link_app.command("sequences")
def link_sequences_command(
    data_dir: DataDir = None,
    database_url: DatabaseUrl = None,
    threads: Annotated[
        int | None, typer.Option(min=1, help="blastp threads (default: CPUs - 2).")
    ] = None,
    chunk_size: Annotated[
        int, typer.Option(min=1, help="Query sequences per blastp call.")
    ] = DEFAULT_CHUNK_SIZE,
    evalue: Annotated[
        float, typer.Option(help="Search E-value; looser than the linking threshold.")
    ] = 1e-5,
    max_target_seqs: Annotated[
        int, typer.Option(min=1, help="Activity sequences kept per structure sequence.")
    ] = 5000,
    max_hsps: Annotated[int, typer.Option(min=1, help="Alignments kept per sequence pair.")] = 10,
    min_identity: Annotated[
        float, typer.Option(help="Store only hits with at least this percent identity.")
    ] = STORE_MIN_IDENTITY,
    min_coverage: Annotated[
        float,
        typer.Option(help="Store only hits covering this percent of the shorter sequence."),
    ] = STORE_MIN_COVERAGE,
    reload_only: Annotated[
        bool,
        typer.Option(
            "--reload-only",
            help="Do not run BLAST; load the hit files of the matching run again "
            "(after a rebuild of core).",
        ),
    ] = False,
) -> None:
    """BLAST all structure sequences against all activity sequences (D3; needs BLAST+)."""
    from linktothevast.linking.sides import LinkError
    from linktothevast.sequences.blast import BlastNotInstalledError, BlastParams
    from linktothevast.sequences.search import BlastRunError, search_sequences

    params = BlastParams(
        evalue=evalue,
        max_target_seqs=max_target_seqs,
        max_hsps=max_hsps,
        threads=threads or _default_threads(),
    )
    try:
        result = search_sequences(
            _database_url(database_url),
            _data_dir(data_dir),
            params=params,
            chunk_size=chunk_size,
            min_identity=min_identity,
            min_coverage=min_coverage,
            reload_only=reload_only,
        )
    except (LinkError, BlastNotInstalledError, BlastRunError) as exc:
        raise _fail(str(exc)) from None
    typer.echo(
        f"Compared {result.n_structure_sequences} structure with "
        f"{result.n_activity_sequences} activity sequences "
        f"(BLAST+ {result.blast_version}, {result.sample}):"
    )
    typer.echo(f"  run directory: {result.directory}")
    typer.echo(f"  chunks: {result.n_chunks} ({result.n_chunks_searched} searched now)")
    typer.echo(f"  hits read: {result.n_hits}")
    typer.echo(f"  sequence_alignments: {result.n_alignments}")
    typer.echo(
        f"  sequence_matches: {result.n_matches} ({result.n_linked_matches} pass the identity rule)"
    )
    typer.echo(f"  of these merged from several HSPs: {result.n_chained_matches}")
    for step, seconds in result.seconds.items():
        typer.echo(f"  {step}: {seconds:.0f} s")


@link_app.command("targets")
def link_targets_command(
    database_url: DatabaseUrl = None,
    min_identity: Annotated[float, typer.Option(help="Percent identity of the best HSP.")] = 90.0,
    min_coverage: Annotated[
        float, typer.Option(help="Percent of the shorter sequence the alignment must cover.")
    ] = 70.0,
    max_evalue: Annotated[float, typer.Option(help="Largest E-value that still links.")] = 1e-10,
) -> None:
    """Rebuild derived.target_links from the stored alignments (run `link sequences` first)."""
    from linktothevast.linking.sides import LinkError
    from linktothevast.linking.target_links import link_targets
    from linktothevast.sequences.rules import TargetRule

    rule = TargetRule(min_identity=min_identity, min_coverage=min_coverage, max_evalue=max_evalue)
    try:
        result = link_targets(_database_url(database_url), rule=rule)
    except LinkError as exc:
        raise _fail(str(exc)) from None
    typer.echo(
        f"Linked targets ({result.sample}, identity >= {rule.min_identity} %, coverage >= "
        f"{rule.min_coverage} % of the shorter sequence, E <= {rule.max_evalue:g}):"
    )
    typer.echo(f"  linked sequence pairs: {result.n_linked_sequence_pairs}")
    typer.echo(f"  target_links: {result.n_target_links}")
    typer.echo(
        f"  structure targets linked: {result.n_linked_structure_targets}"
        f" of {result.n_structure_targets}"
    )
    typer.echo(
        f"  activity targets linked: {result.n_linked_activity_targets}"
        f" of {result.n_activity_targets}"
    )
    for step, seconds in result.seconds.items():
        typer.echo(f"  {step}: {seconds:.0f} s")


@db_app.command("check")
def db_check_command(database_url: DatabaseUrl = None) -> None:
    """Connect to the linker database and show its schemas and ChEMBL databases."""
    from sqlalchemy import text
    from sqlalchemy.exc import OperationalError

    from linktothevast.db import make_engine, redact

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


@app.command("export")
def export_command(
    database_url: DatabaseUrl = None,
    out: Annotated[
        Path | None,
        typer.Option(help="Directory for the export (default: DATA_DIR/exports)."),
    ] = None,
    with_pdbbind: Annotated[
        bool,
        typer.Option(
            "--with-pdbbind",
            help="Include the PDBbind activities: the INTERNAL variant, never to be "
            "redistributed (PDBbind's licence). Without it, no PDBbind row is written.",
        ),
    ] = False,
    replace: Annotated[
        bool, typer.Option("--replace", help="Overwrite an existing export of this release.")
    ] = False,
) -> None:
    """Write the linked data as files (Parquet and TSV) with a README (D22)."""
    from linktothevast.export.write import ExportError, export_tables

    root = out if out is not None else get_settings().data_dir / "exports"
    try:
        result = export_tables(
            _database_url(database_url), root, with_pdbbind=with_pdbbind, replace=replace
        )
    except ExportError as exc:
        raise _fail(str(exc)) from None
    typer.echo(f"Exported {result.release} ({result.variant}) in {result.seconds:.0f} s:")
    typer.echo(f"  {result.directory}")
    for name, n in result.row_counts.items():
        typer.echo(f"  {name}: {n:,} rows")
    if with_pdbbind:
        typer.echo("  INTERNAL: contains PDBbind data, do not redistribute.")


@registry_app.command("build")
def registry_build_command(
    database_url: DatabaseUrl = None,
    chembl_database_url: Annotated[
        str | None,
        typer.Option(
            help="ChEMBL server URL; the database is the activity build's chembl_<version> "
            "(default: CHEMBL_DATABASE_URL, else DATABASE_URL)."
        ),
    ] = None,
    workers: Workers = None,
    replace: Annotated[
        bool, typer.Option(help="Start a new registry if the stored one was made differently.")
    ] = False,
    allow_full: Annotated[
        bool, typer.Option(help="Also run on a full build (meant for the sample, D14).")
    ] = False,
) -> None:
    """Register the source molecules of the current core build into schema registry."""
    from linktothevast.registry.build import RegistryError, build_registry

    url = _database_url(database_url)
    server = _database_url(chembl_database_url or get_settings().chembl_server_url)
    try:
        result = build_registry(
            url, server, workers=workers, replace=replace, allow_full=allow_full
        )
    except RegistryError as exc:
        raise _fail(str(exc)) from None
    typer.echo(f"Registered molecules ({result.sample}):")
    for name, count in result.counts.items():
        typer.echo(f"  {name}: {count:,}")
    typer.echo("  " + ", ".join(f"{k} {v:.0f} s" for k, v in result.seconds.items()))


@registry_app.command("compare")
def registry_compare_command(database_url: DatabaseUrl = None) -> None:
    """Registry-based molecule links against derived.molecule_links (temp tables only)."""
    from linktothevast.linking.molecule_links import LINK_TYPES
    from linktothevast.registry.compare import LEVELS, compare_links

    result = compare_links(_database_url(database_url))
    current_types = [*LINK_TYPES.values(), "none"]
    levels = [*LEVELS.values(), "none"]
    for source in sorted({row[0] for row in result.crosstab}):
        cells = {(c, r): n for s, c, r, n in result.crosstab if s == source}
        typer.echo(f"\n{source}: current type (rows) x registry level (columns)")
        widths = [max(len(lvl), 8) + 2 for lvl in levels]
        typer.echo(f"{'':20s}" + "".join(f"{lvl:>{w}s}" for lvl, w in zip(levels, widths)))
        for current in current_types:
            row = [cells.get((current, lvl), 0) for lvl in levels]
            if any(row):
                typer.echo(f"{current:20s}" + "".join(f"{n:>{w},}" for n, w in zip(row, widths)))
    typer.echo(
        "\nChEMBL stereo_subset pairs that become identical/processed_identical "
        "(flag, chirality, n):"
    )
    for level, flag, chirality, n in result.stereo_rule:
        typer.echo(f"  {level:19s} chiral flag {flag}  chirality {chirality}: {n:,}")
    typer.echo(
        f"\nstereo_different pairs whose stereo differs only at tautomeric atoms: "
        f"{result.n_tautomeric_stereo_only:,}"
    )
    typer.echo(
        f"\nScaffolds: {result.n_linked_scaffolds:,} of {result.n_shared_scaffolds:,} shared "
        "ones linked; " + ", ".join(f"{k} {v:.0f} s" for k, v in result.seconds.items())
    )
