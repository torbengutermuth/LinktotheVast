# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

`bioactivity-linker` links **activity entries** (ChEMBL, BindingDB, PDBbind) to
**structure entries** (PDB, PDBbind). A pair is linked only when their
molecules are linked (RDKit-based registry: `identical` / `parent` /
`set_subset` / `stereo_different` / `scaffold`) **and** their targets are linked
(BLAST, ≥ 90 % identity, ≥ 70 % coverage of the shorter sequence, E ≤ 1e-10).

**Status:** early. Only downloading (PDB, ChEMBL) and loading PDB into SQLite
are implemented. `molecules/`, `sequences/`, `linking/`, `db/`, the BindingDB
and PDBbind adapters, and `migrations/` are one-line placeholders. Their
READMEs describe the *planned* design. Don't treat them as existing behaviour.

## Commands

```bash
uv sync                                  # install (Python 3.11, uv-managed .venv)
uv run pytest                            # offline unit tests (network tests excluded by default)
uv run pytest -m network                 # live checks against RCSB, wwPDB, EBI
uv run pytest tests/unit/test_http.py::test_name   # single test
uv run ruff format .                     # format (ruff formatter, line length 100)
uv run ruff check .                      # lint (E, F, I, UP)

uv run bioactivity-linker download pdb [--limit N] [--part ccd|seqres|ligands]
uv run bioactivity-linker load pdb [--release R] [--database-url URL]
uv run bioactivity-linker download chembl [--version N]
uv run bioactivity-linker status
```

All code is formatted with `ruff format`. Run it (and `ruff check`) before
finishing a change. Don't hand-format against it. `.vscode/settings.json`
formats on save with the Ruff extension, using the ruff in `.venv`.

BLAST+ is an external dependency, not installed by uv. Nothing uses it yet.

## Where the documentation lives

The repo already has thorough docs. Read them instead of re-deriving, and
**keep them in sync when behaviour changes** (every commit so far updated
docs alongside code):

- `README.md`: linking model, CLI usage, roadmap
- `docs/decisions.md`: accepted/proposed decisions D1–D9 and open questions
  (Q10: 34 `review` unwanted-ligand codes; Q11: experimental methods). Check
  here before making a design choice. Decisions marked *Accepted* belong to
  the project owner; don't silently change them.
- `docs/architecture.md`: storage layers (raw → staging → core → derived), component boundaries
- `docs/data-model.md`: proposed PostgreSQL schema (not implemented)
- `src/bioactivity_linker/ingestion/README.md`: PDB/ChEMBL download details, `pdb.sqlite` table list, chain-ID conventions
- `src/bioactivity_linker/resources/README.md`: unwanted-ligand CSV columns and `status` semantics
- `tests/README.md`: test layout and fixture refresh

## Architecture (implemented parts)

```
cli.py (typer)            download pdb|chembl, load pdb, status
config.py                 Settings via pydantic-settings: DATA_DIR from env/.env (default ./data)
ingestion/base.py         Manifest (manifest.json per release), atomic writes, resolve_release()
ingestion/http.py         make_client, RetryPolicy, request_with_retry, resumable download_file
ingestion/sources/
  pdb/download.py         orchestrates parts ccd, seqres, ligands into DATA_DIR/pdb/<UTC date>/
  pdb/ccd.py, seqres.py   parsers (gemmi for CIF) for components.cif.gz / pdb_seqres.txt.gz
  pdb/ligands.py          RCSB GraphQL QUERY, batched fetch, entry_rows() to table rows
  pdb/load.py             SQLAlchemy Core tables and build of pdb.sqlite
  chembl.py               wraps chembl-downloader; verifies checksums, version, core tables
resources/unwanted_ligands.csv   package data, loaded into the unwanted_ligands table
```

Key invariants to preserve when touching ingestion:

- **Every command is idempotent and resumable.** Each release dir has a
  `manifest.json`. A part is skipped only when recorded `status: complete`.
  The release is `complete` only when all parts are. `--limit` runs are
  recorded as `partial`, never `complete`.
- **Never expose partial files.** Downloads stream to `<file>.part` (resumed
  via `Range` + `If-Range`), are SHA-256 hashed, then `os.replace`d. Small
  files go through `atomic_write_text/bytes`. `load pdb` builds SQLite in a
  temp file and renames it.
- **GraphQL batches are tied to the query.** `ligands.QUERY_SHA256` is stored
  in the manifest, and changing `QUERY` makes the next run refetch all
  batches. If you change `QUERY`, also refresh
  `tests/fixtures/pdb/graphql_entries.json` (entries 1IEP, 2RH1, 4HHB).
- **No PDB coordinate files.** Ligand–chain closeness comes from RCSB's
  precomputed `rcsb_target_neighbors` (≤ ~5 Å), and sequences from
  `pdb_seqres.txt` with gaps filled from RCSB entity sequences. Larger
  distance cutoffs would need coordinates. Treat that as a design change for
  `docs/decisions.md`, not a quick addition.
- **Chain IDs:** `ligand_instances.auth_asym_id` and `seqres.auth_asym_id` are
  *author* IDs. `ligand_chain_contacts.target_asym_id` is the *label* ID, and
  `target_auth_asym_id` is the author ID that joins to `seqres`.
- **Unwanted ligands:** only `status = exclude` codes are excluded. `review`
  codes are deliberately kept until the owner decides them (Q10).
  `not_in_ccd` codes never match.
- Heavy imports (`chembl_downloader`, source modules) are lazy inside CLI
  commands and `chembl._downloader()`, so `--help` stays fast. Keep it that way.
- Shared HTTP behaviour (user agent, retries on 408/425/429/5xx, `Retry-After`)
  lives in `http.py`. New adapters should reuse it rather than calling `httpx`
  directly.

## Storage, current vs target

Staging is **SQLite for now** (decision D6a): no PostgreSQL server runs on the
dev machine yet. ChEMBL is the official `chembl_<v>.db`. PDB is `pdb.sqlite`.
`load pdb` already accepts any SQLAlchemy URL. `compose.yaml` and the
`DATABASE_URL` / `POSTGRES_*` vars in `.env.example` are prepared for later
but unused by the code (`Settings` only reads `DATA_DIR`). Don't assume
Postgres is available.

`data/` (gitignored) holds real downloads: a full PDB release and ChEMBL 37
(multi-GB). Don't delete or re-download it casually. Use `--limit` and
`tmp_path` in tests.

## Tests

- `tests/unit/`: fully offline. HTTP goes through `conftest.py::file_server`
  (a real local server with injectable 503s, truncation, and range handling)
  or `httpx.MockTransport` (`pdb_transport` fixture). Use the
  `no_sleep_policy` fixture so retries don't wait. Parsers run against real
  excerpts in `tests/fixtures/pdb/`.
- `tests/integration/`: `@pytest.mark.network`, excluded via `addopts`. These
  catch upstream schema/URL changes.
- New functions take injectable `client` / `policy` / `transport` parameters
  for testability (see `download_pdb`). Follow the same pattern.

## Conventions

- `from __future__ import annotations`, full type hints, module docstrings explaining *why*.
- Scientific logic (parsing, standardization, key computation, link rules)
  stays free of database I/O so it can be unit tested. Persistence is a thin
  layer (`docs/architecture.md`, "Boundaries").
- "Keep everything, filter later": record metadata (method, resolution, source
  flags) rather than dropping records at ingestion.
- Licences: PDB data is CC0, ChEMBL is CC BY-SA 3.0, and PDBbind can't be
  fetched by script.
