# LinktotheVast

LinktotheVast is a local Python project that links **activity entries**
(from ChEMBL, BindingDB, and PDBbind) to **structure entries** (from the PDB
and PDBbind). Source data is normalized into PostgreSQL, molecules are
registered and linked to each other, targets are linked through BLAST sequence
comparison, and an activity entry is linked to a structure entry when both
their molecules and their targets are linked.

The whole pipeline runs on the full data: PDB, ChEMBL 37, BindingDB and PDBbind
v2020.R1 are loaded, both sides are built, and molecule, target and entry links
are made. Each entry link includes a binding-site comparison and is ranked for a
best link per ligand copy. Every build gives its molecules, targets and
activities stable public IDs (`VASTMOL`, `VASTTAR`, `VASTACT`). The data can be
exported as files (Parquet and TSV) or as a PDBbind-free database dump, and
browsed in a Streamlit explorer ([`explorer/`](explorer/README.md)), which runs
publicly at linktothevast.de.

## Where to start

| To learn | Read |
| --- | --- |
| how entries are linked | [Linking model](#linking-model) below, then [`docs/decisions.md`](docs/decisions.md) (the rules, D1–D24) |
| how the code is organized | [`docs/architecture.md`](docs/architecture.md), [`CLAUDE.md`](CLAUDE.md) (module map and invariants), the README in each package under `src/linktothevast/` |
| the tables | [`docs/data-model.md`](docs/data-model.md) |
| worked examples (3QRJ, 1O5M, …) with SQL | [`docs/cases.md`](docs/cases.md) |
| what each source adds, comparisons, run numbers | [`docs/reports/`](docs/reports/README.md) |
| what is still open | [`todo.md`](todo.md) and the open questions at the end of `docs/decisions.md` |
| the manuscript and its numbers | [`paper/`](paper/) (`paper/analysis/`, `paper/make_numbers.py`) |

## Linking model

### Entries

**Activity entry** = molecule + measurement + target

| Part | Definition |
| --- | --- |
| Molecule | A molecule in the registration system |
| Measurement | Endpoint (IC50, Ki, Kd, EC50, …) with relation, value, and unit, plus assay information as in ChEMBL (assay type, description, organism, cell line/tissue, source document) |
| Target | One or more protein sequences |

Every activity that could be linked is kept, whatever its endpoint or assay
type, with its source metadata, so it can be filtered later. Activities without
a structure, or on targets without a protein sequence (cell lines, organisms),
are not stored.

**Structure entry** = molecule + target + structure identifier

| Part | Definition |
| --- | --- |
| Molecule | The ligand, as a molecule in the registration system |
| Target | All protein chains of the structure. For each ligand copy, the chains close to it are recorded. |
| Structure identifier | PDB ID, e.g. `2RH1` |

Every PDB entry with a protein chain gets a target, also one without a usable
ligand, so apo structures can be linked to activity targets (D23). Ligands on
the [unwanted-ligand list](src/linktothevast/resources/unwanted_ligands.csv)
(ions, solvents, buffers, detergents, and other crystallization additives)
don't create structure entries.

### Molecule links

Molecules are linked to each other in a separate process. A link has one of
these types:

| Link type | Meaning | Example |
| --- | --- | --- |
| `identical` | Same molecule | — |
| `processed_identical` | Same after salt, solvent, and isotope removal | Drug hydrochloride ↔ free base; deuterated ↔ non-deuterated |
| `stereo_subset` | Same constitution; one's possible stereoisomers are among the other's (`subset_direction` says which) | Undefined stereocentre or racemate ↔ R enantiomer |
| `stereo_different` | Same constitution; defined stereochemistry differs (`tautomeric_stereo_only` if only at tautomeric atoms) | R enantiomer ↔ S enantiomer |
| `scaffold` | Same Bemis–Murcko scaffold | Two analogs that differ only in side chains |
| `similar` | Morgan fingerprints with a Tanimoto coefficient ≥ 0.5, different scaffolds | Imatinib ↔ nilotinib (0.52) |

Every link records its Tanimoto coefficient (1 for the first four types), so users can
ask for a stricter similarity: the explorer has a slider, SQL and the exports any value.

### Target links

Targets are linked to each other in a separate process:

1. Every structure sequence is compared with every activity sequence using BLAST.
2. Two targets are linked if at least one sequence of one target has **≥ 90 %
   sequence identity** to a sequence of the other target. The alignment must
   also cover ≥ 70 % of the shorter sequence, with an E-value ≤ 1e-10. A
   construct that BLAST splits into several pieces (a fusion insert, a deleted
   loop) is judged on its chained pieces together.
3. All target links are kept, and each records how many sequences are linked
   on each side. Example: a structure of a receptor complex built from subunits
   α, β, and γ links both to a ChEMBL target for the αβγ complex (three linked
   sequences) and to a ChEMBL target for subunit α alone (one linked sequence).
   Both links are kept; the best one is chosen per ligand copy (below).

### Entry links

A structure entry and an activity entry are linked **only if both** of these exist:

- a molecule link between their molecules, and
- a target link between their targets.

Entry links are made per ligand copy, and only through a protein chain the
copy touches. Each link records the molecule link type, the identity and
coverage of the matched sequences, and a comparison of the binding site
(residues within ~5 Å of the ligand that are substituted or missing in the
activity's sequence), so links can be filtered by the strength of their
evidence. For each ligand copy and activity source the best link is marked: the most
specific molecule link type, then within it the Tanimoto band (steps of 0.1), the
best-fitting target and the exact coefficient. Every link also has its rank within its own
type, so the best link left after a filter is found again.

Example: a structure entry for PDB `2RH1` with its ligand carazolol links to a
ChEMBL Ki measurement for carazolol on the human β2 adrenergic receptor. The
target link comes from BLAST identity between the receptor part of the 2RH1
chain and the ChEMBL target sequence. The molecule link type depends on how each
source records carazolol's stereochemistry, for example `identical` or
`stereo_subset`.

`processed_identical` and `stereo_subset` were called `parent` and `set_subset`
until 2026-12-09 (decision D2); older reports use those names.

Licences: PDB data is CC0, ChEMBL CC BY-SA 3.0, BindingDB CC BY 4.0, UniProt CC
BY 4.0. PDBbind may not be redistributed, so anything that contains PDBbind rows
(the `linker` database, the internal export) stays private.

## Components

1. **Ingestion** (`src/linktothevast/ingestion/`) — source adapters
   (fetch → staging → core) that create activity entries (ChEMBL, BindingDB,
   PDBbind) and structure entries (PDB, PDBbind), keeping source identifiers
   and provenance.
2. **Molecule registry** (`src/linktothevast/molecules/`) — RDKit-based
   standardization, registration, and molecule linking.
3. **Sequences and targets** (`src/linktothevast/sequences/`) — BLAST
   comparison of all sequences, and target linking in
   `src/linktothevast/linking/target_links.py`.
4. **Linking** (`src/linktothevast/linking/`) — joins molecule links and
   target links to create entry links.

See [`docs/architecture.md`](docs/architecture.md) for the data flow and
[`docs/data-model.md`](docs/data-model.md) for the tables.

## Local development

Install [uv](https://docs.astral.sh/uv/), then from the repository root:

```bash
cp .env.example .env
uv sync
uv run pytest                 # offline unit tests
uv run pytest -m network      # live checks against RCSB, wwPDB and EBI
uv run pytest -m postgres     # checks against the database server (throwaway databases)
uv run ruff format .          # format
uv run ruff check .           # lint
```

In VS Code, install the recommended Ruff extension. The workspace settings in
`.vscode/` then format and fix imports on save.

Downloaded source files go under `DATA_DIR` (default `./data`, ignored by
git). `.env` holds the database password; do not commit it.

BLAST+ is an external program and is not installed by `uv`. Install it
separately (for example, from your system package manager or bioconda).

## Database setup

PostgreSQL runs in Docker (`compose.yaml`). One server holds:

| Database | Contents |
| --- | --- |
| `linker` | Staging schemas (`pdb_staging`, `pdbbind_staging`, `bindingdb_staging`, `uniprot_staging`, built by the `load` commands), `core`, `derived` and `ids` (Alembic migrations) |
| `chembl_<version>` | One per ChEMBL release, restored from EBI's dump by `load chembl`, with the tables in topic schemas (`molecule`, `target`, `assay`, `activity`, …) |

Everything that must be joined lives in `linker`, because PostgreSQL cannot
join across databases. ChEMBL is only read while loading, so it can move to
another server by setting `CHEMBL_DATABASE_URL`. See decision D6a in
[`docs/decisions.md`](docs/decisions.md).

### 1. Install Docker (Ubuntu, once)

```bash
sudo apt install docker.io docker-compose-v2
sudo usermod -aG docker "$USER"   # run docker without sudo; log out and back in
docker run --rm hello-world       # check
```

Membership in the `docker` group is equivalent to root access on this machine.
If that is not acceptable, use [rootless Docker](https://docs.docker.com/engine/security/rootless/)
instead. Docker's own apt repository ([docs](https://docs.docker.com/engine/install/ubuntu/))
has newer versions than Ubuntu's packages; either works.

### 2. Start PostgreSQL

```bash
cp .env.example .env                 # then set POSTGRES_PASSWORD and the same password in DATABASE_URL
docker compose up -d                 # start (restarts automatically after reboots)
docker compose ps                    # STATUS should become "healthy"
uv run alembic upgrade head          # create schemas core, derived and ids
uv run linktothevast db check   # connection, schemas, ChEMBL databases
```

Useful commands:

```bash
docker compose exec postgres psql -U linker -d linker     # SQL shell
docker compose exec postgres psql -U linker -d chembl_37  # ChEMBL
docker compose logs -f postgres                           # server log
docker compose down                                       # stop (data is kept)
```

Things to know about the container:

- Data lives in the Docker volume `postgres_data`. `docker compose down` keeps
  it; `docker compose down -v` **deletes all databases**. Scripts in
  `/docker-entrypoint-initdb.d` and the `POSTGRES_*` variables only take
  effect when the volume is first created; changing the password later
  needs `ALTER USER` in `psql`.
- The port is bound to `127.0.0.1` only, so the server isn't reachable from
  the network.
- `DATA_DIR` is mounted read-only at `/data`, so `load chembl` can run
  `pg_restore` inside the container on downloaded files. Run Docker Compose
  commands from the repository root.
- Memory settings in `compose.yaml` suit a 16 GB workstation that also runs
  RDKit and BLAST; override them in `.env`. `shm_size` must stay large, or
  parallel queries fail with "could not resize shared memory segment".
- ChEMBL in PostgreSQL needs about 40–50 GB of disk on top of the downloads.
- From another container on the compose network the host is `postgres`, not
  `localhost`; only `DATABASE_URL` changes.

## Downloading and loading data

```bash
uv run linktothevast download pdb      # CCD, SEQRES, ligand placements, SIFTS (UniProt)
uv run linktothevast load pdb          # into schema pdb_staging (--sqlite: pdb.sqlite)
uv run linktothevast download chembl   # latest ChEMBL PostgreSQL dump (--format sqlite)
uv run linktothevast load chembl       # restore into database chembl_<version>
uv run linktothevast download pdbbind --from PDBbind_v2020_plain_text_index.tar.gz  # hand-downloaded
uv run linktothevast load pdbbind      # into schema pdbbind_staging
uv run linktothevast download bindingdb  # newest BindingDB_All_<YYYYMM>_tsv.zip, MD5-checked
uv run linktothevast load bindingdb    # into schema bindingdb_staging (~6 min)
uv run linktothevast status            # what is downloaded and complete
uv run alembic upgrade head                 # create the core tables (once, and after updates)
uv run linktothevast build structure   # core.structure_* from pdb_staging (~4 min)
uv run linktothevast build activity    # core.activity_* from chembl_<version> (+ PDBbind, BindingDB)
uv run linktothevast link molecules    # derived.molecule_links (D2)
uv run linktothevast link sequences    # BLAST, derived.sequence_alignments (D3, needs BLAST+)
uv run linktothevast link targets      # derived.target_links (D3)
uv run linktothevast link entries      # derived.entry_links + entry_link_details (D4)
uv run linktothevast download uniprot  # after the builds: UniProt sequences of the targets' accessions (D21)
uv run linktothevast load uniprot      # into schema uniprot_staging (explorer: differences in UniProt numbering)
uv run linktothevast export            # files for sharing: Parquet + TSV with a README (D22); --with-pdbbind: internal only
```

Every command can be interrupted and re-run: finished parts are skipped, and
partial files are resumed or discarded, never treated as complete. Each
release has a `manifest.json` with URLs, sizes, SHA-256 checksums, and the
status of each part.

| Source | What is downloaded | Where |
| --- | --- | --- |
| PDB | Chemical Component Dictionary (`components.cif.gz`) | `DATA_DIR/pdb/<date>/` |
| PDB | SEQRES sequences of all chains (`pdb_seqres.txt.gz`) | same |
| PDB | Per entry, via the RCSB GraphQL API: ligand instances and positions (`resid_chain`), neighbouring polymer residues and chains, covalent links, chain IDs, method, resolution, citation | same, `ligands/batch_*.json.gz` |
| ChEMBL | Official PostgreSQL dump (default) or SQLite release, SHA-256 verified | `DATA_DIR/chembl/<version>/` |
| PDBbind | v2020 plain-text index files, downloaded **by hand** (login required) and registered with `--from` | `DATA_DIR/pdbbind/2020/` |
| BindingDB | Full TSV of the monthly release (`BindingDB_All_<YYYYMM>_tsv.zip`), MD5 and SHA-256 verified | `DATA_DIR/bindingdb/<YYYYMM>/` |

PDB coordinate files are **not** downloaded. `load pdb` turns a PDB release
into tables (`ccd_components`, `seqres`, `ligand_instances`,
`ligand_chain_contacts`, …) in schema `pdb_staging`; see
[`ingestion/README.md`](src/linktothevast/ingestion/README.md) for the
table list and example queries. `load chembl` restores the ChEMBL dump
with its data unchanged; the tables are moved into topic schemas (`molecule`,
`target`, `assay`, `activity`, …), and one index that newer PostgreSQL
versions cannot build as a B-tree becomes a hash index (see the ingestion
README). Both loads build into a temporary schema or database and switch
over only when finished, so an interrupted load never replaces good data.

`build structure` and `build activity` fill the `core` schema with one set of
tables per side: molecules (registered with RDKit's registration hash, D19:
standardized with RDKit, salts kept, one per hash, with the standard InChI, a
canonical-tautomer CXSMILES with enhanced stereo and its parts: fragments without
isotopes, neutralized, each with its own hash, InChI and Bemis–Murcko scaffold;
before D19 `chembl_structure_pipeline` and one molecule per InChIKey), targets made of protein
sequences (on the structure side for every PDB entry with a protein chain, also
without a usable ligand, `structure_pdb_entries`, D23, so that apo structures get target
links), and entries (`structure_entries`: PDB ID + molecule + target;
`activity_entries`: ChEMBL activity ID + molecule + target, with measurement,
assay, and document in `activity_entry_details`). BindingDB's measurements (D18)
are activity entries too; each measurement comes from the group that curated it,
so BindingDB's copies of ChEMBL and ChEMBL's import of BindingDB's patents are
left out. PDBbind's binding data
(D17) are activity entries too, built in the same `build activity`: the named
CCD ligand, all protein sequences of the PDB entry as the target, and the
measurement normalized as ChEMBL's; every activity-side row has a `source`,
and PDBbind molecules are not merged with ChEMBL's. Each build replaces its side in one transaction and reports, in
`DATA_DIR/builds/<side>/`, which source molecules were merged because they
share a registration hash and which could not be registered. Each build also
gives its rows stable public IDs (D20) that survive rebuilds: `VASTMOL<n>` per
registration hash (molecules and parts, both sides), `VASTTAR<n>` per protein
sequence set (structure and activity targets), and `VASTACT<n>` per source
measurement, kept in schema `ids`; `--data-release LABEL` (default `YYYY.MM`)
labels the build. `ids.public_target_accessions` lists the UniProt accessions of each
`VASTTAR`'s sequences, from ChEMBL, BindingDB and, for PDB chains, EBI's SIFTS (D21). See [`docs/data-model.md`](docs/data-model.md).

`link molecules` links structure molecules to activity molecules with the
types `identical`, `processed_identical`, `stereo_subset`, `stereo_different`, and `scaffold`
(decision D2), all as string comparisons of precomputed SMILES (canonical
tautomer, stereo-free, enumerated stereoisomers, scaffold; D13), and `similar` from a
Tanimoto search over Morgan fingerprints (≥ 0.5, `--min-tanimoto`; about 70 minutes on the
full data with 10 threads). Run it again after every build. Scaffold links are only made for Bemis–Murcko scaffolds with
at least 7 heavy atoms (`--min-scaffold-atoms`), plus the sugar rings in
[`resources/scaffold_allow_list.toml`](src/linktothevast/resources/scaffold_allow_list.toml);
single small rings such as benzene would otherwise give over 90 % of all links. The search for the canonical tautomer is limited to 100
tautomers by default; `build ... --max-tautomers N` raises it (slower, more
robust for large molecules). Both sides must be built with the same limit.

`link sequences` compares every structure sequence with every activity
sequence using BLAST+ and stores the alignments in
`derived.sequence_alignments`, with one row per sequence pair in
`derived.sequence_matches` (the pair's chained HSPs merged, coverages, best-match flags;
D3 amendment of 2026-12-11).
`link targets` then applies the identity rule of D3 (≥ 90 % identity over
≥ 70 % of the shorter sequence, E ≤ 1e-10) and fills `derived.target_links`.
The hits are cached per content under `DATA_DIR/blast/`, so a rebuild of
`core` only needs `link sequences --reload-only`, and the link thresholds can
be changed by running `link targets` again. On the full data the search takes
about 45 minutes; checks and pitfalls are in
[`sequences/README.md`](src/linktothevast/sequences/README.md).

`link entries` (run last) links each ligand copy of a structure entry to the
activity entries whose molecule is linked to it, if a sequence pair that
passes the identity rule joins a chain the copy touches to the activity's
target (D4). It also compares the binding site: every residue within ~5 Å of
the copy is looked up in the alignment, and substitutions and gaps are listed
as binding-site mutations (`A:I315T`). `derived.entry_links` holds the
links, `derived.entry_link_details` everything about them in one row,
including the best link of every ligand copy (`is_best_link`: the most
specific molecule link, then the Tanimoto band, the best-fitting target and the
coefficient; `level_rank` ranks every link within its type; D4).

#### Exporting the data for sharing

`export` (D22) writes the linked data as files, each table as Parquet and as gzipped TSV,
with a `README.md` (contents, licence, source versions, data dictionary) and a
`manifest.json` (row counts, SHA-256), into `DATA_DIR/exports/linktothevast_<release>_<variant>/`:

| table | one row per |
| --- | --- |
| `ligand_activities` | ligand copy in a PDB entry and linked activity: structure, activity value, assay, document, target, and the link (molecule link level 1–6, Tanimoto, identity, binding-site comparison, best link, high-quality flag) |
| `pdb_chain_targets` | PDB protein chain and ChEMBL or BindingDB target it matches (D3), with the entry links between them |
| `molecules`, `molecule_sources` | `VASTMOL`: structure, and the CCD codes, ChEMBL IDs and BindingDB monomers behind it |
| `target_sequences` | `VASTTAR` and sequence, with UniProt accessions |
| `documents` | publication or patent of a value |

The default is the **public** variant: no PDBbind activity and nothing that exists only
because of PDBbind (CC BY-SA 3.0, because of ChEMBL). `--with-pdbbind` writes the
**internal** variant with PDBbind's values; PDBbind may not be redistributed, so it is for
the group only and its README says so. All tables come from one snapshot of the database;
the directory appears only when complete (`--replace` overwrites an existing export).

#### A sample for fast iteration

A full rebuild takes about five hours (most of it registering 2.7 million
activity-side molecules). For iterating, build a tenth of the
molecules into a separate database (decision D14); related molecules (salts,
stereoisomers, tautomers) stay together, so the links between them survive:

```bash
docker compose exec postgres createdb -U linker linker_sample   # once
export DATABASE_URL=postgresql+psycopg://linker:<password>@localhost:5432/linker_sample
export CHEMBL_DATABASE_URL=postgresql+psycopg://linker:<password>@localhost:5432/postgres
uv run alembic upgrade head                          # once, and after migrations
uv run linktothevast load pdb                   # once per PDB release (~4 min)
uv run linktothevast build structure --sample 10
uv run linktothevast build activity --sample 10
uv run linktothevast link molecules
uv run linktothevast link sequences
uv run linktothevast link targets
uv run linktothevast link entries
```

`CHEMBL_DATABASE_URL` keeps ChEMBL on the shared `chembl_<version>` database.
`build_info` records the sample, and `link molecules` refuses to link sides
built from different samples. Every sample also contains the PDB entries,
ChEMBL targets and InChIKey blocks listed in
[`resources/sample_extras.toml`](src/linktothevast/resources/sample_extras.toml)
(D14); after editing it, rebuild both sides.

Run `uv run linktothevast --help` for all options.

### Running the CLI in Docker instead

The `app` service in `compose.yaml` runs the same CLI from an image
([`Dockerfile`](Dockerfile): Python 3.11, dependencies from `uv.lock`, and
the PostgreSQL 18 client tools for `pg_restore`). Nothing needs to be
installed on the host besides Docker.

```bash
docker compose build app                                  # after code or uv.lock changes
docker compose run --rm app status                        # any CLI command, e.g.
docker compose run --rm app download pdb
docker compose run --rm app load pdb
docker compose run --rm app load chembl                   # pg_restore runs in the app container
docker compose run --rm --entrypoint alembic app upgrade head
```

- The service has the profile `cli`, so `docker compose up -d` still starts
  only PostgreSQL; `run` starts the database first if needed.
- It connects to `postgres:5432` with the `POSTGRES_*` credentials from
  `.env` (a password with `@ : / %` would have to be URL-encoded) and ignores
  `DATABASE_URL` from `.env`, which points at `localhost`. For a ChEMBL server
  elsewhere set `APP_CHEMBL_DATABASE_URL`.
- `DATA_DIR` is mounted writable at `/data`. The container runs as UID/GID
  1000 so downloaded files belong to you; set `APP_UID`/`APP_GID` in `.env`
  if `id -u` says otherwise.
- The image contains the code at build time: rebuild after changes. Tests and
  development stay with `uv` on the host.
- Host and container share the same downloads and manifests. A ChEMBL
  restore is recognised from both, because it is recorded with the server's
  `system_identifier` rather than its host name.

## Repository layout

```text
.
├── README.md, CLAUDE.md, todo.md Overview, module map and invariants, open items
├── docs/                         Decisions, architecture, data model, cases
│   └── reports/                  Source integration reports, comparisons, run numbers
├── compose.yaml, Dockerfile      PostgreSQL server and the CLI image (Docker)
├── alembic.ini, migrations/      Alembic migrations for schemas core, derived and ids
├── src/linktothevast/
│   ├── cli.py                    Command-line interface
│   ├── config.py                 Settings (DATA_DIR, DATABASE_URL, CHEMBL_DATABASE_URL)
│   ├── resources/                Unwanted ligands, scaffold allow-list, sample extras
│   ├── db/                       Engines, URL helpers, declarative models for core/derived/ids
│   ├── ingestion/                Downloads, staging loads, core builds, public IDs
│   ├── molecules/                Registration and molecule representations
│   ├── sequences/                BLAST comparison, HSP chaining, binding-site comparison
│   ├── linking/                  Molecule, target and entry links, best-link selection
│   ├── registry/                 lwreg-style registry, a cross-check on the sample (D19)
│   └── export/                   File exports (D22)
├── explorer/                     Streamlit browser and its public deployment (own uv project)
├── paper/                        Manuscript, analysis scripts, generated numbers
└── tests/                        Unit tests, live integration tests, fixtures
```
