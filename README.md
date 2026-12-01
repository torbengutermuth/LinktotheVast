# Bioactivity Linker

Bioactivity Linker is a local Python project that links **activity entries**
(from ChEMBL, BindingDB, and PDBbind) to **structure entries** (from the PDB
and PDBbind). Source data is normalized into PostgreSQL, molecules are
registered and linked to each other, targets are linked through BLAST sequence
comparison, and an activity entry is linked to a structure entry when both
their molecules and their targets are linked.

The project is at an **early stage**: downloading PDB and ChEMBL data is
implemented and tested (see [Downloading data](#downloading-data)).
Registration, sequence comparison, linking, and the core database schema are
not implemented yet. Decisions and open questions are
tracked in [`docs/decisions.md`](docs/decisions.md).

## Linking model

### Entries

**Activity entry** = molecule + measurement + target

| Part | Definition |
| --- | --- |
| Molecule | A molecule in the registration system |
| Measurement | Endpoint (IC50, Ki, Kd, EC50, …) with relation, value, and unit, plus assay information as in ChEMBL (assay type, description, organism, cell line/tissue, source document) |
| Target | One or more protein sequences |

All activity entries are kept, including those whose target has no sequence
(e.g. cell lines), together with their source metadata, so they can be
filtered later.

**Structure entry** = molecule + target + structure identifier

| Part | Definition |
| --- | --- |
| Molecule | The ligand, as a molecule in the registration system |
| Target | All protein chains of the structure. For each ligand, the chains close to it are marked. |
| Structure identifier | PDB ID, e.g. `2RH1` |

Ligands on the [unwanted-ligand list](src/bioactivity_linker/resources/unwanted_ligands.csv)
(ions, solvents, buffers, detergents, and other crystallization additives)
don't create structure entries.

### Molecule links

Molecules are linked to each other in a separate process. A link has one of
these types:

| Link type | Meaning | Example |
| --- | --- | --- |
| `identical` | Same molecule | — |
| `parent` | Same after salt, solvent, and isotope removal | Drug hydrochloride ↔ free base; deuterated ↔ non-deuterated |
| `set_subset` | Same constitution; one has undefined stereochemistry where the other defines it | Undefined stereocentre ↔ R enantiomer |
| `stereo_different` | Same constitution; defined stereochemistry differs | R enantiomer ↔ S enantiomer |
| `scaffold` | Same Bemis–Murcko scaffold | Two analogs that differ only in side chains |

### Target links

Targets are linked to each other in a separate process:

1. Every single sequence is compared with every other sequence using BLAST.
2. Two targets are linked if at least one sequence of one target has **≥ 90 %
   sequence identity** to a sequence of the other target. The alignment must
   also cover ≥ 70 % of the shorter sequence, with an E-value ≤ 1e-10.
3. All target links are kept, and each records how many sequences are linked
   on each side. Example: a structure of a receptor complex built from subunits
   α, β, and γ links both to a ChEMBL target for the αβγ complex (three linked
   sequences) and to a ChEMBL target for subunit α alone (one linked sequence).
   Both links are kept. Choosing the best match among them is planned as a
   later step.

### Entry links

A structure entry and an activity entry are linked **only if both** of these exist:

- a molecule link between their molecules, and
- a target link between their targets.

Each entry link records which molecule link type and which target link
(identity, number of linked sequences) produced it, and whether the matching
structure chains are close to the ligand, so you can filter links by the
strength of their evidence.

Example: a structure entry for PDB `2RH1` with its ligand carazolol links to a
ChEMBL Ki measurement for carazolol on the human β2 adrenergic receptor. The
target link comes from BLAST identity between the receptor part of the 2RH1
chain and the ChEMBL target sequence. The molecule link type depends on how each
source records carazolol's stereochemistry, for example `identical` or
`set_subset`.

## Components

1. **Ingestion** (`src/bioactivity_linker/ingestion/`) — source adapters
   (fetch → staging → core) that create activity entries (ChEMBL, BindingDB,
   PDBbind) and structure entries (PDB, PDBbind), keeping source identifiers
   and provenance.
2. **Molecule registry** (`src/bioactivity_linker/molecules/`) — RDKit-based
   standardization, registration, and molecule linking.
3. **Sequences and targets** (`src/bioactivity_linker/sequences/`) — BLAST
   comparison of all sequences and target linking.
4. **Linking** (`src/bioactivity_linker/linking/`) — joins molecule links and
   target links to create entry links.

See [`docs/architecture.md`](docs/architecture.md) for the data flow and
[`docs/data-model.md`](docs/data-model.md) for the proposed entities.

## Roadmap

1. ~~Download infrastructure for PDB and ChEMBL~~ (done).
2. Answer the open questions in [`docs/decisions.md`](docs/decisions.md)
   (review of the flagged unwanted-ligand codes, experimental methods).
3. **Vertical slice:** PDB + ChEMBL for one target family (for example,
   kinases or aminergic GPCRs), end to end, against a small committed fixture
   set.
4. Add BindingDB and PDBbind; measure how many PDBbind pairs the linker recovers.
5. Move staging data into PostgreSQL and scale to full releases.

## Local development

Install [uv](https://docs.astral.sh/uv/), then from the repository root:

```bash
cp .env.example .env
uv sync
uv run pytest                 # offline unit tests
uv run pytest -m network      # live checks against RCSB, wwPDB and EBI
uv run ruff format .          # format
uv run ruff check .           # lint
```

In VS Code, install the recommended Ruff extension. The workspace settings in
`.vscode/` then format and fix imports on save.

Downloaded source files go under `DATA_DIR` (default `./data`, ignored by
git). `.env.example` also contains development-only PostgreSQL credentials for
`compose.yaml`. Change them for your local setup and do not commit `.env`.

BLAST+ is an external program and is not installed by `uv`. Install it
separately (for example, from your system package manager or bioconda).

## Downloading data

```bash
uv run bioactivity-linker download pdb      # CCD, SEQRES, ligand placements
uv run bioactivity-linker load pdb          # build DATA_DIR/pdb/<release>/pdb.sqlite
uv run bioactivity-linker download chembl   # latest ChEMBL as SQLite
uv run bioactivity-linker status            # what is downloaded and complete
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
| ChEMBL | Official SQLite release, via `chembl-downloader`, SHA-256 verified | `DATA_DIR/chembl/<version>/` |

PDB coordinate files are **not** downloaded. `load pdb` turns a PDB release
into SQLite tables (`ccd_components`, `seqres`, `ligand_instances`,
`ligand_chain_contacts`, …); see
[`ingestion/README.md`](src/bioactivity_linker/ingestion/README.md) for the
table list and example queries.

ChEMBL is stored as SQLite for now because no PostgreSQL server is running
locally yet. Run `uv run bioactivity-linker --help` for all options.

## Repository layout

```text
.
├── docs/                         Architecture, data model, decisions
├── migrations/                   Database migration area (planned)
├── src/bioactivity_linker/
│   ├── cli.py                    Command-line interface
│   ├── config.py                 Settings (DATA_DIR)
│   ├── resources/                Unwanted-ligand list
│   ├── db/                       PostgreSQL access and schema (planned)
│   ├── ingestion/sources/        Source adapters
│   ├── molecules/                Registration and molecule linking
│   ├── sequences/                BLAST comparison and target linking
│   └── linking/                  Structure/activity entry linking
└── tests/                        Unit tests, live integration tests, fixtures
```
