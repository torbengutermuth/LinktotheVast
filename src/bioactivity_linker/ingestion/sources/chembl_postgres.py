"""Restore a downloaded ChEMBL dump into its own PostgreSQL database, ``chembl_<version>``.

The release is restored with EBI's ``pg_restore --no-owner`` recipe into
``chembl_<version>_loading``, verified, and only then renamed to
``chembl_<version>``. A failed or interrupted restore therefore never replaces a
working database; the loading database is left for inspection and dropped on
the next attempt.

``pg_restore`` runs either

- **in the Docker Compose service** (``docker``): the server's own client tools,
  so versions always match. The dump must lie under ``DATA_DIR``, which
  ``compose.yaml`` mounts read-only at ``/data``; or
- **on the host** (``local``): needs the PostgreSQL client tools installed and
  works against any server, including a remote one.

``auto`` picks Docker for a server on this machine when ``docker`` is available,
otherwise the host's ``pg_restore``.

The data is restored unchanged, with two deviations in structure. First, EBI
dumps from PostgreSQL 10, whose B-tree indexes accept entries up to 2712 bytes.
PostgreSQL 12+ allows only 2704, so a B-tree index on a long text column can
fail to build (ChEMBL 37: one assay description gives a 2712-byte entry in
``idx_assays_desc``). Such indexes (:data:`REPLACED_INDEXES`) are commented out
of the restore list and rebuilt afterwards under the same name as hash indexes,
which have no size limit and still serve equality lookups. The manifest records
which ones were replaced.

A second deviation: EBI's dump puts all tables into ``public``, which makes
one unreadable diagram in schema browsers. After the restore the tables are
moved into topic schemas (:data:`SCHEMAS`: ``molecule``, ``target``,
``assay``, ``activity``, ``drug``, ``document``, ``meta``), following the
areas of the official ChEMBL schema diagram and the foreign keys. ``ALTER
TABLE ... SET SCHEMA`` only changes the catalogue: rows, indexes, and
constraints stay as restored. The database's ``search_path`` lists all
schemas, so unqualified ChEMBL SQL keeps working. Tables of a newer release
that are not in :data:`SCHEMAS` stay in ``public`` (with a warning).
"""

from __future__ import annotations

import logging
import os
import shutil
import subprocess
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from typing import Any

from sqlalchemy import text
from sqlalchemy.engine import make_url
from sqlalchemy.exc import DBAPIError

from bioactivity_linker.db.engine import (
    admin_engine,
    database_exists,
    make_engine,
    quote_ident,
    redact,
    with_database,
)
from bioactivity_linker.ingestion.base import Manifest
from bioactivity_linker.ingestion.sources.chembl import (
    SOURCE,
    ChemblVerificationError,
    database_name,
    dump_name,
    verify_contents,
)

logger = logging.getLogger(__name__)

COMPOSE_SERVICE = "postgres"
#: Where ``compose.yaml`` mounts ``DATA_DIR`` inside the container.
CONTAINER_DATA_DIR = PurePosixPath("/data")
LOCAL_HOSTS = {None, "", "localhost", "127.0.0.1", "::1"}
RUNNERS = ("auto", "docker", "local")

#: B-tree indexes from EBI's dump that can exceed PostgreSQL 12+'s 2704-byte entry
#: limit, and the hash index each one is rebuilt as (same name, equality lookups only).
REPLACED_INDEXES = {
    "idx_assays_desc": "CREATE INDEX idx_assays_desc ON public.assays USING hash (description)",
}


#: Topic schemas and their tables: one area of the official ChEMBL schema
#: diagram each; lookup tables go to the schema of the tables that use them.
SCHEMAS: dict[str, tuple[str, ...]] = {
    "molecule": (
        "molecule_dictionary",
        "compound_structures",
        "compound_properties",
        "compound_records",
        "molecule_hierarchy",
        "molecule_synonyms",
        "compound_structural_alerts",
        "structural_alerts",
        "structural_alert_sets",
        "biotherapeutics",
        "biotherapeutic_components",
        "bio_component_sequences",
    ),
    "target": (
        "target_dictionary",
        "target_type",
        "target_relations",
        "target_components",
        "component_sequences",
        "component_synonyms",
        "component_class",
        "protein_classification",
        "component_domains",
        "domains",
        "component_go",
        "go_classification",
        "binding_sites",
        "site_components",
        "variant_sequences",
        "organism_class",
    ),
    "assay": (
        "assays",
        "assay_type",
        "assay_parameters",
        "assay_classification",
        "assay_class_map",
        "bioassay_ontology",
        "cell_dictionary",
        "tissue_dictionary",
        "confidence_score_lookup",
        "relationship_type",
    ),
    "activity": (
        "activities",
        "activity_properties",
        "activity_supp",
        "activity_supp_map",
        "activity_smid",
        "activity_stds_lookup",
        "data_validity_lookup",
        "ligand_eff",
        "predicted_binding_domains",
    ),
    "drug": (
        "drug_mechanism",
        "mechanism_refs",
        "action_type",
        "drug_indication",
        "indication_refs",
        "drug_warning",
        "warning_refs",
        "metabolism",
        "metabolism_refs",
        "products",
        "formulations",
        "product_patents",
        "patent_use_codes",
        "atc_classification",
        "molecule_atc_classification",
        "defined_daily_dose",
        "usan_stems",
        "pesticide_classification",
        "pesticide_class_mapping",
    ),
    "document": ("docs", "source"),
    "meta": ("version", "chembl_release", "chembl_id_lookup"),
}
TABLE_SCHEMAS = {table: schema for schema, tables in SCHEMAS.items() for table in tables}
#: The database's default search path: every topic schema, then ``public``.
SEARCH_PATH = (*SCHEMAS, "public")


class ChemblRestoreError(RuntimeError):
    """The dump could not be restored."""


@dataclass(frozen=True)
class RestoreResult:
    version: str
    database: str
    server: str
    counts: dict[str, int] = field(default_factory=dict)
    skipped: bool = False


def server_identity(admin: Any) -> str | None:
    """The cluster's ``system_identifier``, or None if the role may not read it.

    Unlike the URL it is the same under every host name (``localhost`` on the
    host, ``postgres`` inside a compose container), so a restore recorded from
    one is recognised from the other.
    """
    try:
        with admin.connect() as conn:
            value = conn.execute(text("SELECT system_identifier FROM pg_control_system()")).scalar()
    except DBAPIError:
        return None
    return str(value) if value is not None else None


def _same_server(recorded: dict[str, Any], server: str, server_id: str | None) -> bool:
    if server_id and recorded.get("server_id"):
        return recorded["server_id"] == server_id
    return recorded.get("server") == server


def choose_runner(runner: str, server_url: str) -> str:
    if runner not in RUNNERS:
        raise ValueError(f"runner must be one of {', '.join(RUNNERS)}")
    if runner != "auto":
        return runner
    if make_url(server_url).host in LOCAL_HOSTS and shutil.which("docker"):
        return "docker"
    if shutil.which("pg_restore"):
        return "local"
    raise ChemblRestoreError(
        "Neither Docker nor pg_restore is available. Start the database with "
        "`docker compose up -d` (see README) or install the PostgreSQL client tools."
    )


def container_path(dump: Path, data_dir: Path) -> PurePosixPath:
    """Path of ``dump`` inside the container, where ``data_dir`` is mounted at ``/data``."""
    try:
        relative = dump.resolve().relative_to(data_dir.resolve())
    except ValueError:
        raise ChemblRestoreError(
            f"{dump} is outside DATA_DIR ({data_dir}), so the container cannot see it"
        ) from None
    return CONTAINER_DATA_DIR / relative.as_posix()


def restore_command(
    dump: Path, url: str, *, runner: str, data_dir: Path, jobs: int
) -> tuple[list[str], dict[str, str]]:
    """The ``pg_restore`` command line and extra environment for ``runner``.

    The table of contents to restore (:func:`filter_toc`) is read from standard input.
    """
    target = make_url(url)
    args = [
        "pg_restore",
        "--no-owner",
        "--no-privileges",
        f"--jobs={jobs}",
        "--use-list=/dev/stdin",
        f"--dbname={target.database}",
        f"--username={target.username}",
    ]
    if runner == "docker":
        # Inside the container pg_restore uses the local socket, which the
        # official image trusts, so no password is passed.
        command = ["docker", "compose", "exec", "-T", COMPOSE_SERVICE, *args]
        return [*command, str(container_path(dump, data_dir))], {}
    args += [f"--host={target.host or 'localhost'}", f"--port={target.port or 5432}"]
    env = {"PGPASSWORD": target.password} if target.password else {}
    return [*args, str(dump)], env


def list_command(dump: Path, *, runner: str, data_dir: Path) -> list[str]:
    """``pg_restore --list``: the dump's table of contents, without touching a database."""
    if runner == "docker":
        return [
            *("docker", "compose", "exec", "-T", COMPOSE_SERVICE),
            *("pg_restore", "--list", str(container_path(dump, data_dir))),
        ]
    return ["pg_restore", "--list", str(dump)]


def filter_toc(toc: str, skip: Iterable[str] = REPLACED_INDEXES) -> tuple[str, list[str]]:
    """Comment out the ``INDEX`` entries named in ``skip``; return the list and what was skipped.

    A TOC line looks like ``2620; 1259 3209001 INDEX public idx_assays_desc user``.
    """
    names = set(skip)
    lines, skipped = [], []
    for line in toc.splitlines():
        fields = line.split()
        if (
            not line.startswith(";")
            and len(fields) > 5
            and fields[3] == "INDEX"
            and (fields[5] in names)
        ):
            skipped.append(fields[5])
            line = ";" + line
        lines.append(line)
    return "\n".join(lines) + "\n", skipped


def rebuild_indexes(url: str, names: Iterable[str]) -> None:
    """Create the replacement (hash) index for each skipped B-tree index."""
    engine = make_engine(url)
    try:
        with engine.begin() as conn:
            for name in names:
                logger.info("Building %s as a hash index", name)
                conn.execute(text(REPLACED_INDEXES[name]))
    finally:
        engine.dispose()


def organize_schemas(url: str) -> dict[str, int]:
    """Move the tables in ``public`` into their topic schemas and set the search path.

    Idempotent: tables already moved are not in ``public`` any more. Returns
    how many tables each schema received in this call.
    """
    database = make_url(url).database or ""
    engine = make_engine(url)
    moved: dict[str, int] = {}
    try:
        with engine.begin() as conn:
            tables = conn.execute(
                text("SELECT tablename FROM pg_tables WHERE schemaname = 'public'")
            ).scalars()
            unknown = []
            for schema in SCHEMAS:
                conn.execute(text(f"CREATE SCHEMA IF NOT EXISTS {quote_ident(schema)}"))
            for table in sorted(tables):
                schema = TABLE_SCHEMAS.get(table)
                if schema is None:
                    unknown.append(table)
                    continue
                conn.execute(
                    text(
                        f"ALTER TABLE public.{quote_ident(table)} SET SCHEMA {quote_ident(schema)}"
                    )
                )
                moved[schema] = moved.get(schema, 0) + 1
            path = ", ".join(quote_ident(s) for s in SEARCH_PATH)
            conn.execute(text(f"ALTER DATABASE {quote_ident(database)} SET search_path = {path}"))
    finally:
        engine.dispose()
    if unknown:
        logger.warning(
            "Tables not assigned to a topic schema, left in public: %s", ", ".join(unknown)
        )
    if moved:
        logger.info("Moved %d tables into topic schemas", sum(moved.values()))
    return moved


def verify_chembl_postgres(url: str, version: str) -> dict[str, int]:
    engine = make_engine(url)
    try:
        with engine.connect() as conn:
            schema_of = dict(
                conn.execute(
                    text(
                        "SELECT table_name, table_schema FROM information_schema.tables "
                        "WHERE table_type = 'BASE TABLE' "
                        "AND table_schema NOT IN ('pg_catalog', 'information_schema')"
                    )
                ).all()
            )

            def qualified(table: str) -> str:
                return f"{quote_ident(schema_of[table])}.{quote_ident(table)}"

            return verify_contents(
                make_url(url).database or "",
                version,
                set(schema_of),
                lambda: list(
                    conn.execute(text(f"SELECT name FROM {qualified('version')}")).scalars()
                ),
                lambda t: conn.execute(text(f"SELECT COUNT(*) FROM {qualified(t)}")).scalar_one(),
            )
    finally:
        engine.dispose()


def restore_chembl(
    data_dir: Path,
    version: str,
    server_url: str,
    *,
    jobs: int = 4,
    runner: str = "auto",
    replace: bool = False,
    run: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
    verify: Callable[[str, str], dict[str, int]] = verify_chembl_postgres,
    rebuild: Callable[[str, list[str]], None] = rebuild_indexes,
    organize: Callable[[str], dict[str, int]] = organize_schemas,
) -> RestoreResult:
    """Restore ChEMBL ``version`` from ``DATA_DIR`` into ``chembl_<version>`` on ``server_url``.

    An existing, restored database is not restored again, but its tables are
    moved into the topic schemas if they are still in ``public``.
    """
    release_dir = data_dir / SOURCE / version
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=version)
    dump = release_dir / dump_name(version)
    if not (manifest.is_done("postgresql_dump") and dump.is_file()):
        raise ChemblRestoreError(
            f"No verified dump for ChEMBL {version}; run `download chembl --version {version}`"
        )

    name = database_name(version)
    loading = f"{name}_loading"
    server = redact(server_url)
    admin = admin_engine(server_url)
    try:
        exists = database_exists(admin, name)
        server_id = server_identity(admin)
        if exists and not replace:
            recorded = manifest.items.get("postgres", {})
            if recorded.get("status") == "complete" and _same_server(recorded, server, server_id):
                logger.info("ChEMBL %s is already restored as %s", version, name)
                moved = organize(with_database(server_url, name))
                if moved or (server_id and not recorded.get("server_id")):
                    manifest.record(
                        "postgres",
                        **{**recorded, "schemas": list(SCHEMAS), "server_id": server_id},
                    )
                return RestoreResult(
                    version, name, server, recorded.get("table_counts", {}), skipped=True
                )
            raise ChemblRestoreError(
                f"Database {name} already exists but was not restored by this tool; "
                "pass --replace to overwrite it"
            )

        runner = choose_runner(runner, server_url)
        loading_url = with_database(server_url, loading)
        command, extra_env = restore_command(
            dump, loading_url, runner=runner, data_dir=data_dir, jobs=jobs
        )
        if runner == "docker":
            check = ["docker", "compose", "exec", "-T", COMPOSE_SERVICE, "test", "-r", command[-1]]
            if run(check).returncode != 0:
                raise ChemblRestoreError(
                    f"The container cannot read {command[-1]}. Check that DATA_DIR in .env "
                    f"matches --data-dir ({data_dir}) and restart with `docker compose up -d`."
                )

        listed = run(
            list_command(dump, runner=runner, data_dir=data_dir), capture_output=True, text=True
        )
        if listed.returncode != 0:
            raise ChemblRestoreError(f"pg_restore --list failed: {listed.stderr.strip()}")
        toc, replaced = filter_toc(listed.stdout)

        with admin.connect() as conn:
            conn.execute(text(f"DROP DATABASE IF EXISTS {quote_ident(loading)} WITH (FORCE)"))
            conn.execute(text(f"CREATE DATABASE {quote_ident(loading)}"))
        logger.info("Restoring %s into %s with %s (this takes a while)", dump.name, loading, runner)
        completed = run(command, input=toc, text=True, env={**os.environ, **extra_env})
        if completed.returncode != 0:
            raise ChemblRestoreError(
                f"pg_restore exited with {completed.returncode}; see its output above. "
                f"The partial database {loading} is kept for inspection."
            )
        rebuild(loading_url, replaced)
        organize(loading_url)

        logger.info("Verifying %s", loading)
        try:
            counts = verify(loading_url, version)
        except ChemblVerificationError as exc:
            raise ChemblRestoreError(f"Restored database failed verification: {exc}") from exc

        with admin.connect() as conn:
            if exists:
                conn.execute(text(f"DROP DATABASE {quote_ident(name)} WITH (FORCE)"))
            conn.execute(
                text(f"ALTER DATABASE {quote_ident(loading)} RENAME TO {quote_ident(name)}")
            )
    finally:
        admin.dispose()

    manifest.record(
        "postgres",
        status="complete",
        database=name,
        server=server,
        server_id=server_id,
        runner=runner,
        replaced_indexes={name: REPLACED_INDEXES[name] for name in replaced},
        schemas=list(SCHEMAS),
        table_counts=counts,
    )
    logger.info("ChEMBL %s restored as database %s", version, name)
    return RestoreResult(version, name, server, counts)
