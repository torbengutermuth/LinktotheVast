# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

LinktotheVast (package and CLI `linktothevast`) links **activity entries** (ChEMBL, BindingDB, PDBbind) to
**structure entries** (PDB, PDBbind). A pair is linked only when their
molecules are linked (RDKit-based registry: `identical` / `processed_identical` /
`stereo_subset` / `stereo_different` / `scaffold`; `parent` and `set_subset` before 2026-12-09) **and** their targets are linked
(BLAST, ≥ 90 % identity, ≥ 70 % coverage of the shorter sequence, E ≤ 1e-10, over the
pair's chained HSPs since 2026-12-11).

**Status:** early. Implemented: downloading PDB and ChEMBL, loading them into
PostgreSQL (`pdb_staging`, `chembl_<v>`), and building the `core` tables
(`structure_*`, `activity_*`: molecules identified by RDKit registration hash, with
standard InChI, CXSMILES and parts, targets as protein sequences, entries; decisions D10,
D11, D19, `docs/data-model.md`). Molecule
registration lives in `molecules/registration.py`. Molecule links
(`derived.molecule_links`, D2/D13, `linking/molecule_links.py`) are
implemented. The BLAST comparison (`sequences/`, `link sequences`) and target
links (`linking/target_links.py`, `link targets`, D3/D15) are implemented and
verified on the 1/10 sample (2026-12-03, results in
`docs/next-blast-matching.md` §2a) and run on the full data (§2b). Activity
targets have one variant target per variant sequence (D16). Entry links with
binding-site mutations (`linking/entry_links.py`, `link entries`, D4) are
implemented, verified on the sample, and run on the full data (2026-12-03,
`docs/cases.md` case 9). PDBbind v2020's binding data are a second activity
source (D17, `ingestion/sources/pdbbind/`, `download|load pdbbind`, built
inside `build activity`). The data are v2020.R1 (`data/pdbbind/2020/index.tar.gz`,
downloaded by hand), loaded into `pdbbind_staging` and run on the full data on
2026-12-03 (`docs/pdbbind-integration-report-2026-12-03.md`). Best links are
ranked per activity source (D4 step 4); `link entries --selection-only`
re-ranks existing links in about a minute. BindingDB is the third activity source (D18,
`ingestion/sources/bindingdb/`, `download|load bindingdb`, built inside `build activity`
without its ChEMBL imports; release 202612 loaded into `bindingdb_staging` and run on the full
data 2026-12-08, `docs/bindingdb-integration-report-2026-12-08.md`; stereo read as absolute).
Molecule registration (D19, Proposed, branch `lwreg`, sample and full data 2026-12-09): the `core`
builds register molecules with RDKit's registration hash instead of `chembl_structure_pipeline`
(ChEMBL from `canonical_smiles`, stereo absolute unless `chirality = 0`; molecules deduplicated
by hash, migration 0017), and `link molecules` joins `identical`/`processed_identical` on the
hashes (D19 "Full run", 2026-12-09). The canonical tautomer merged 14 groups of
stereoisomers there (`docs/cases.md` case 19); the fix (D19
fourth step: among the canonical skeleton's stereo forms the one closest to the drawing) and
stable public IDs (D20, schema `ids`, migration 0018) with UniProt accessions per VASTTAR (D21,
SIFTS as fourth PDB part, migration 0019; their UniProt sequences in `uniprot_staging`,
`download|load uniprot`) are built on the sample and the full `linker` (2026-12-10, at 0019,
data release `2026.12`; D19 "Full run with the fourth step"). `registry build|compare` (schema `registry`, lwreg's tables, sample
only) is the cross-check (`docs/cases.md` case 17). On 2026-12-11 the D3 amendment (chained HSPs, `sequences/hsp_chain.py`), the
`site_outside_match` flag (D4) and the ChEMBL family/name tables for the explorer (migrations
0020, 0021) were run on the sample and the full `linker` (link steps again; the ChEMBL tables
filled once for the existing builds, filled by `build activity` from now on). On 2026-12-12 the structure side
was widened to every PDB entry with a protein chain (D23, migration 0022,
`core.structure_pdb_entries`): entries without a usable ligand get chains, sequences, a target
and target links, but no structure entries; run on the sample and the full `linker`.

## Commands

```bash
uv sync                                  # install (Python 3.11, uv-managed .venv)
uv run pytest                            # offline unit tests (network/postgres excluded by default)
uv run pytest -m network                 # live checks against RCSB, wwPDB, EBI
uv run pytest -m postgres                # against the server in DATABASE_URL (throwaway DBs)
uv run pytest tests/unit/test_http.py::test_name   # single test
uv run ruff format .                     # format (ruff formatter, line length 100)
uv run ruff check .                      # lint (E, F, I, UP)

uv run linktothevast download pdb [--limit N] [--part ccd|seqres|ligands|sifts]
uv run linktothevast load pdb [--release R] [--database-url URL | --sqlite]
uv run linktothevast download chembl [--version N] [--format postgresql|sqlite]
uv run linktothevast load chembl [--version N] [--runner auto|docker|local] [--replace]
uv run linktothevast download pdbbind --from PATH [--release 2020]  # hand-downloaded index (D17)
uv run linktothevast load pdbbind [--release 2020]   # -> schema pdbbind_staging
uv run linktothevast download bindingdb [--release YYYYMM | --from PATH]   # D18, MD5-checked
uv run linktothevast load bindingdb [--release YYYYMM]   # -> schema bindingdb_staging
uv run linktothevast download uniprot    # after the builds: sequences of ids.public_target_accessions (D21)
uv run linktothevast load uniprot [--release 2026_04]   # -> schema uniprot_staging
uv run linktothevast db check
uv run linktothevast status
uv run linktothevast build structure [--workers N]   # core.structure_* from pdb_staging
uv run linktothevast build activity [--version N] [--no-pdbbind] [--no-bindingdb]   # + PDBbind, BindingDB
uv run linktothevast build structure|activity --sample 10   # 1/10 sample (D14), linker_sample DB
uv run linktothevast build structure|activity --max-tautomers 1000   # tautomer search limit (D13, default 100)
uv run linktothevast link molecules [--min-scaffold-atoms 7]   # derived.molecule_links (D2, D13)
uv run linktothevast link sequences [--threads N] [--reload-only]   # BLAST (D3, D15)
uv run linktothevast link targets [--min-identity 90] [--min-coverage 70]  # derived.target_links
uv run linktothevast link entries [--selection-only]  # derived.entry_links + entry_link_details (D4)
uv run linktothevast registry build --database-url <linker_sample URL> [--replace]  # D19, sample only
uv run linktothevast registry compare --database-url <linker_sample URL>  # vs derived.molecule_links
uv run linktothevast export [--with-pdbbind] [--out DIR] [--replace]   # D22: Parquet + TSV.gz + README

docker compose up -d                     # PostgreSQL 18 (compose.yaml), from the repo root
docker compose build app                 # CLI image (Dockerfile), profile "cli"
docker compose run --rm app <command>    # e.g. status, load pdb; DB host is "postgres"
uv run alembic upgrade head              # migrations for schemas core, derived
uv run alembic revision --autogenerate -m "..."

cd explorer && uv run streamlit run app.py   # read-only data browser (own uv project, explorer/README.md)
# Public explorer (EXPLORER_MODE=public): anonymous visitors read PDBbind-free views in
# pub_core/pub_derived/pub_ids (explorer/deploy/sql/linker_access.sql). Where those exist, a
# migration that drops or retypes a viewed column fails: DROP SCHEMA pub_core, pub_derived,
# pub_ids CASCADE first,
# rerun the file afterwards (also after load pdb|bindingdb|pdbbind|uniprot, which drop staging
# grants).
explorer/deploy/export_shareable.sh OUT.sql.gz   # linker without PDBbind, plain SQL, to share
```

All code is formatted with `ruff format`. Run it (and `ruff check`) before
finishing a change. Don't hand-format against it. `.vscode/settings.json`
formats on save with the Ruff extension, using the ruff in `.venv`.

BLAST+ (`blastp`, `makeblastdb`) is an external dependency, not installed by
uv. `link sequences` needs it on the PATH; `sequences/blast.py` only builds the
command lines, so everything except the search itself is testable without it.

## Where the documentation lives

The repo already has thorough docs. Read them instead of re-deriving, and
**keep them in sync when behaviour changes** (every commit so far updated
docs alongside code):

- `README.md`: linking model, CLI usage, roadmap
- `docs/cases.md`: worked structure/activity cases (3QRJ, 1O5M, 1NSG, ...)
  with numbers and lookup queries; **append every new case discussed**
- `docs/pdbbind-integration-report-2026-12-03.md`: what PDBbind (D17) adds,
  validation against PDBbind (D9), and the best-link side effect
- `docs/pdbbind-chembl-value-agreement-2026-12-07.md`: PDBbind vs ChEMBL
  values on the same complexes, same-paper matching via the reference entry's
  citation, and agreeing values behind weak links
- `docs/bindingdb-integration-report-2026-12-08.md`: what BindingDB (D18) adds,
  validation against its own complexes (D9), overlap with ChEMBL (same papers;
  patents ChEMBL imported from BindingDB, Q12), and why `|r|` is ignored
- `docs/status-report-2026-12-03.md`: state after the first full run, dataset
  overview, comparison with ActivityFinder and BioChemGraph, issues found
- `docs/comparison-activityfinder-biochemgraph-2026-12-08.md`: the same
  comparison with all three activity sources (source-independent units)
- `docs/comparison-five-resources-2026-12-10.md`: ActivityFinder's published triplets
  (reconstructed from its ActivityDB dump) and BioChemGraph's against LinktotheVast,
  BindingDB and PDBbind on the D19 build, with every BioChemGraph miss explained; the
  scripts behind the manuscript's numbers are in `paper/analysis/`, and
  `paper/make_numbers.py` writes `paper/numbers.tex` from their output
- `docs/next-blast-matching.md`: what the BLAST step does, the run book for
  the first real run, the verification SQL, and the risks (written 2026-12-02)
- `docs/decisions.md`: accepted/proposed decisions D1–D24 and open questions
  (Q10: 34 `review` unwanted-ligand codes; Q11: experimental methods;
  Q12: BindingDB patent rows that ChEMBL imported). Check
  here before making a design choice. Decisions marked *Accepted* belong to
  the project owner; don't silently change them.
- `docs/architecture.md`: storage layers (raw → staging → core → derived), component boundaries
- `docs/data-model.md`: proposed PostgreSQL schema for `core`/`derived` (not implemented)
- `src/linktothevast/ingestion/README.md`: PDB/ChEMBL download and load details, `pdb_staging` table list, chain-ID conventions
- `src/linktothevast/db/README.md`: database/schema layout, migrations workflow
- `src/linktothevast/resources/README.md`: unwanted-ligand CSV columns and `status` semantics
- `tests/README.md`: test layout and fixture refresh

## Architecture (implemented parts)

```
cli.py (typer)            download|load pdb|chembl|pdbbind|bindingdb, build, link, export, db check, status
config.py                 Settings (pydantic-settings, env/.env): DATA_DIR, DATABASE_URL, CHEMBL_DATABASE_URL
db/engine.py              make_engine(search_path=), with_database, redact, admin_engine; schema names
db/models.py              declarative Base (naming convention) for core/derived tables
migrations/               Alembic; env.py only manages schemas core and derived
ingestion/base.py         Manifest (manifest.json per release), atomic writes, resolve_release()
ingestion/http.py         make_client, RetryPolicy, request_with_retry, resumable download_file
ingestion/sources/
  pdb/download.py         orchestrates parts ccd, seqres, ligands, sifts into DATA_DIR/pdb/<UTC date>/
  pdb/ccd.py, seqres.py   parsers (gemmi for CIF) for components.cif.gz / pdb_seqres.txt.gz
  pdb/sifts.py            D21: EBI's pdb_chain_uniprot.tsv.gz (UniProt per author chain and segment)
  uniprot/download.py     D21: UniProt REST (accessions endpoint in batches; secondary, deleted via
                          UniParc, demerged one by one) -> DATA_DIR/uniprot/<UniProt release>/
  uniprot/load.py         accessions_from_database (ids.public_target_accessions); uniprot_staging
  pdb/ligands.py          RCSB GraphQL QUERY, batched fetch, entry_rows() to table rows
  pdb/load.py             SQLAlchemy Core tables; COPY into pdb_staging_loading, then schema swap
  chembl.py               PostgreSQL dump download + SQLite via chembl-downloader; shared verification
  chembl_postgres.py      pg_restore (in container or on host) into chembl_<v>_loading, verify, rename;
                          REPLACED_INDEXES (B-tree too large for PG12+) are skipped and rebuilt as hash;
                          organize_schemas moves tables into topic schemas (SCHEMAS) + search_path
resources/unwanted_ligands.csv   package data, loaded into the unwanted_ligands table
molecules/inchi.py        InChI from molfile; dative bonds removed only if InChI fails
molecules/representations.py  shared helpers: canonical tautomer (limit set_max_tautomers, per
                          worker process; Canonicalize, then the stereo form closest to the
                          drawing, case 19), enhanced-stereo CXSMILES, stereoisomers, scaffold
molecules/counterions.py  D12: keys of ChEMBL salts/solvents and `exclude` unwanted ligands;
                          FLAG_PARTS in ingestion/entries.py sets is_counterion/is_unwanted/is_linkable
ingestion/entries.py      shared build steps: spawn pool registration (registration.build_record),
                          COPY helpers, dedup by registration hash + reports
                          (DATA_DIR/builds/<side>/), core.build_info
ingestion/sources/pdb/entries.py    build_structure: SQL over pdb_staging → core.structure_*;
                          every PDB entry with a protein chain (D23, structure_pdb_entries)
ingestion/sources/chembl_entries.py build_activity: define_targets (one variant target per
                          variant sequence, <name>_variant<n>, D16); the kept compounds'
                          ChEMBL families and names (activity_chembl_molecules,
                          activity_molecule_names: the explorer needs no ChEMBL DB); COPY from
                          chembl_<v> into session temp tables, SQL → core.activity_*
ingestion/sources/pdbbind/ D17: index.py (pure parsers, ChEMBL-style normalization: nM, pChEMBL
                          only for "=", ChEMBL's UO/QUDT/BAO IDs), download.py (registers a
                          hand-downloaded archive/folder, no network), load.py (pdbbind_staging),
                          entries.py (stage/fill inside build_activity: CCD ligand, entry's
                          protein sequences as target, skip reports)
ingestion/sources/bindingdb/ D18: download.py (release from the download page, MD5 check,
                          --from), tsv.py (pure: columns by header name, measurements the ChEMBL
                          way, sequences), load.py (3 parallel COPYs -> bindingdb_staging),
                          entries.py (non-ChEMBL rows; target per name + sequence set; one
                          entry per measurement; documents per BindingDB Entry DOI)
linking/molecule_links.py link_molecules: one SQL statement per D2 type, most specific first,
                          ON CONFLICT DO NOTHING into derived.molecule_links; then
                          tautomeric_stereo_only for stereo_different (tautomer hash, Python)
molecules/scaffolds.py    ScaffoldRule: scaffold links only for >= 7 heavy atoms or the
                          allow-list resources/scaffold_allow_list.toml (sugar rings)
linking/sides.py          require_matching_builds: both sides from comparable builds (D13, D14)
linking/target_links.py   link_targets: D3 rule over derived.sequence_matches -> target_links
linking/entry_links.py    link_entries: per ligand copy, molecule link AND linked sequence pair on a
                          touched chain -> entry_links; binding-site comparison -> entry_link_details
sequences/sites.py        compare_site: neighbour residues through the chained HSPs' btops
                          (identical/substituted/gap/unaligned); site_coverage 0 is flagged
                          entry_link_details.site_outside_match (kept, not excluded)
sequences/hsp_chain.py    D3 amendment (2026-12-11): chain a pair's collinear HSPs (>= 70 %,
                          overlap <= 10) and merge identity, coverage, bit score; used by
                          search.chain_pairs; sequence_alignments.is_chained marks the chain
sequences/merge.py        merge_matches: distinct compared pairs -> merged identity, bit score, coverage
sequences/target_match.py match_target: per (copy, target) which pairs count (several only for
                          complex-like target types), compared and merged
linking/selection.py      best-link rules: target-type order, several-sequence types, ranking SQL
sequences/fasta.py        FASTA export, sequences named by MD5, 30-residue rule (D3)
sequences/blast.py        blastp/makeblastdb command lines, -outfmt 6 columns, run fingerprint
sequences/rules.py        storage thresholds and the identity rule of D3
sequences/btop.py         btop trace-back -> residue positions (for binding-site differences)
sequences/search.py       search_sequences: export, blastp per chunk, COPY hits into derived
molecules/registration.py D19 (pure), used by the core builds: SMILES inputs (KINDS; ChEMBL
                          stereo absolute unless chirality = 0, chembl_kind), RemoveHs (incl.
                          imine H)/Normalize/Uncharger, canonical tautomer (the drawn form is
                          hashed if the tautomer loses defined stereo; skeleton stays the
                          tautomer's), RegistrationHash layers for molecule, parts and
                          scaffolds, InChI on the drawn form
registry/build.py         D19 cross-check: schema registry (lwreg tables + source_molecules,
                          mixture_parts, part_stereoisomers, scaffolds); inputs from the current
                          core build; refuses the full data unless --allow-full
registry/compare.py       D19: registry link levels vs derived.molecule_links (temp tables only)
export/tables.py          D22 (pure): exported tables (columns, SQL, descriptions), the PDBbind
                          rule (public: link_filter/source_filter; internal: --with-pdbbind),
                          temp-table setup, README text
export/write.py           D22: one REPEATABLE READ snapshot, server-side cursor -> Parquet (zstd)
                          + TSV.gz per table, PDBbind guard per row, manifest, <name>.partial
                          renamed when complete (DATA_DIR/exports/)
ingestion/public_ids.py   D20: allocate VASTMOL/VASTTAR/VASTACT in schema ids (never truncated)
                          inside each build; ids.public_molecule_sources/_changes follow source
                          molecules whose ID changes (replaced_by); D21: per side the UniProt
                          accessions of each VASTTAR's sequences (ids.public_target_accessions:
                          ChEMBL, BindingDB, SIFTS via pdb_staging.sifts_chain_uniprot)
```

Key invariants to preserve when touching ingestion:

- **Every command is idempotent and resumable.** Each release dir has a
  `manifest.json`. A part is skipped only when recorded `status: complete`.
  The release is `complete` only when all parts are. `--limit` runs are
  recorded as `partial`, never `complete`.
- **Never expose partial files.** Downloads stream to `<file>.part` (resumed
  via `Range` + `If-Range`), are SHA-256 hashed, then `os.replace`d. Small
  files go through `atomic_write_text/bytes`. Database loads build into
  `pdb_staging_loading` / `chembl_<v>_loading` (or a temp SQLite file) and
  rename only after success. Keep that pattern for new loaders.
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
- **Staging keys:** `pdb_staging` tables have primary keys from source
  identifiers and foreign keys declared in `load.py`'s `metadata`. On
  PostgreSQL the foreign keys are added after `COPY`; a violated one stays
  `NOT VALID` (listed in `load_info.unvalidated_foreign_keys`) instead of
  failing the load. Check uniqueness on real data before adding a primary key.
- **Core builds** (`build structure|activity`) stage into session `TEMP`
  tables, then TRUNCATE and refill one side's `core` tables in a single
  transaction; generated keys are only stable within a build. Only linkable
  activities are kept (structure that standardizes + protein-sequence target).
  Molecules without a linkable part (D12) are not stored, so they give no
  entries; downstream code must use only parts with `is_linkable`.
  Builds `TRUNCATE ... CASCADE`, which also empties `derived.molecule_links`,
  `sequence_alignments`, `sequence_matches`, `target_links`, and the entry
  links (stale keys): after building, run `link molecules`, then
  `link sequences --reload-only` (the hit files survive), `link targets`, and
  `link entries`. Each link step also empties the entry links, which depend on it. `core.structure_chains`
  (pdb_id, asym_id -> structure_sequence_id) is the only join from a ligand
  contact to a sequence; keep it filled by the structure build. Iterate on the 1/10
  sample in the `linker_sample` database (D14); the bucket rule must stay
  identical on both sides (`entries.sample_condition`, `in_sample`). Sample
  builds also include `resources/sample_extras.toml` (whole PDB entries and
  ChEMBL targets, `entries.SampleExtras`); tests that check the bucket alone
  pass `extras=SampleExtras()`, because the fake ChEMBL contains CHEMBL1862.
  Key columns are `<table singular>_id` and foreign keys reuse that name
  (`structure_entries.structure_molecule_id`; `models.key_name`); never add a
  bare `id`. Public IDs (D20) live in schema `ids`, which builds never truncate;
  `core` rows only point to them, so a rebuild keeps every number. Change `core` tables in `db/models.py` plus an Alembic migration;
  `test_migrations_match_the_models` runs `alembic check`.
- **Activity sources (D17, D18):** activity-side rows have a `source` (`chembl`,
  `pdbbind`, `bindingdb`). Molecules are unique per (source, InChIKey), never merged across
  sources (source IDs `pdbbind:<comp_id>` in the shared standardization step;
  `insert_molecules(..., by_source=True)`). PDBbind rows are numbered after
  ChEMBL's, in the same build, and only reach `pdbbind_staging` through temp
  tables, so `build activity` works without it. Adding PDBbind changes the
  activity sequence set: `link sequences` must search again, not
  `--reload-only`. Linking refuses a structure build from another PDB release
  than the activity build's PDBbind rows (`linking/sides.py`). BindingDB rows
  (`bindingdb:<monomer_id>`) leave out `Curation/DataSource = ChEMBL`; BindingDB
  SMILES are ChemAxon CXSMILES, read with absolute stereo
  (`standardize.CXSMILES`); their `|r|` flag carries no information in
  BindingDB (D18, report §6) and is ignored, as RDKit does.
- **Unwanted ligands:** only `status = exclude` codes are excluded. `review`
  codes are deliberately kept until the owner decides them (Q10).
  `not_in_ccd` codes never match.
- **Sequence comparison** (`link sequences`): hits live in
  `DATA_DIR/blast/<fingerprint>/` with a manifest per chunk, and FASTA files
  name each sequence by its **MD5**, not by the generated key, so a rebuild of
  `core` only needs `link sequences --reload-only`. The fingerprint covers the
  BLAST+ version, every parameter that can change a hit, and both sequence
  sets; don't add anything to `BlastParams` that cannot change results
  (`threads` is excluded deliberately), and keep `-dbsize` fixed so E-values
  stay comparable between sample and full runs. BLAST's `-outfmt 6` is loaded
  with `COPY ... FROM STDIN` unparsed, so the column list in
  `blast.OUTFMT_COLUMNS` must stay in step with `blast.OUTFMT_FIELDS`.
  Thresholds live in `sequences/rules.py`: the search keeps everything, loading
  applies the storage thresholds, `link targets` applies the rule of D3.
- Heavy imports (`chembl_downloader`, source modules) are lazy inside CLI
  commands and `chembl._downloader()`, so `--help` stays fast. Keep it that way.
- Shared HTTP behaviour (user agent, retries on 408/425/429/5xx, `Retry-After`)
  lives in `http.py`. New adapters should reuse it rather than calling `httpx`
  directly.

## Storage

PostgreSQL 18 in Docker (decision D6a). One `linker` database holds everything
that gets joined, in schemas (`pdb_staging`, `core`, `derived`). Each ChEMBL
release is its own database `chembl_<v>`, restored from EBI's dump with the
tables moved into topic schemas (`molecule`, `target`, `assay`, `activity`,
`drug`, `document`, `meta`; the database `search_path` covers them, so
unqualified ChEMBL SQL works). PostgreSQL can't
join across databases, so new data that must be joined belongs in a schema of
`linker`, not a new database.

- PostgreSQL enforces `VARCHAR(n)`, unlike SQLite. Measure real data before
  choosing a length (author chain IDs reach 5 characters), or use `Text`.
- Staging tables are plain SQLAlchemy Core `Table`s without schema; the
  loader sets `search_path` (`make_engine(url, search_path=...)`), so the same
  definitions also load into SQLite (`--sqlite`).
- Never log or store a URL with its password: use `db.redact()`.
- The CLI runs on the host (`uv run`) and in the `app` container against the
  same `data/` and manifests, where the server is `localhost` vs `postgres`.
  Don't identify a server by its URL in manifests; ChEMBL records the
  cluster's `system_identifier` (`chembl_postgres.server_identity`).
- The Dockerfile avoids `RUN --mount`: this machine has no buildx. New
  dependencies need `uv.lock` updated and `docker compose build app`.
- `.env` holds the real credentials (never commit or print it). Unit tests
  ignore it (`isolated_settings` autouse fixture).

`data/` (gitignored) holds real downloads: a full PDB release and ChEMBL 37
(multi-GB). Don't delete or re-download it casually. Use `--limit` and
`tmp_path` in tests.

## Tests

- `tests/unit/`: fully offline. HTTP goes through `conftest.py::file_server`
  (a real local server with injectable 503s, truncation, and range handling)
  or `httpx.MockTransport` (`pdb_transport` fixture). Use the
  `no_sleep_policy` fixture so retries don't wait. Parsers run against real
  excerpts in `tests/fixtures/pdb/`.
- `tests/integration/`: `@pytest.mark.network` (upstream URL/schema changes)
  and `@pytest.mark.postgres` (real server; the `pg_url` fixture creates and
  drops a `linker_test_*` database). Both are excluded via `addopts`.
- Database code without a server: fake the admin engine and `run` (see
  `test_chembl_postgres.py`); only the `postgres` tests touch a real server.
- New functions take injectable `client` / `policy` / `transport` parameters
  for testability (see `download_pdb`). Follow the same pattern.

## Conventions

- `from __future__ import annotations`, full type hints, module docstrings explaining *why*.
- Scientific logic (parsing, standardization, key computation, link rules)
  stays free of database I/O so it can be unit tested. Persistence is a thin
  layer (`docs/architecture.md`, "Boundaries").
- "Keep everything, filter later": record metadata (method, resolution, source
  flags) rather than dropping records at ingestion.
- Exports (D22): the public variant never contains a PDBbind row (`export/write.py` checks
  every row); `--with-pdbbind` output is internal only. New tables go into `export/tables.py`
  with a description per column (the README's data dictionary is generated from them).
- Licences: PDB data is CC0, ChEMBL is CC BY-SA 3.0, BindingDB is CC BY 4.0
  (its ChEMBL imports CC BY-SA 3.0), UniProt is CC BY 4.0, PDBbind may not be redistributed (keep exports with PDBbind rows private), and PDBbind can't be
  fetched by script.
