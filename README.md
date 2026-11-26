# Bioactivity Linker

Bioactivity Linker is a local Python project that links **activity entries**
(from ChEMBL, BindingDB, and PDBbind) to **structure entries** (from the PDB
and PDBbind). Source data is normalized into PostgreSQL, molecules are
registered and linked to each other, targets are linked through BLAST sequence
comparison, and an activity entry is linked to a structure entry when both
their molecules and their targets are linked.

The project is at the **scaffolding stage**: the repository layout and intended
responsibilities are in place, but ingestion, registration, linking, and the
database schema are not implemented yet. Decisions and open questions are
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

1. Answer the open questions in [`docs/decisions.md`](docs/decisions.md)
   (review of the flagged unwanted-ligand codes, experimental methods).
2. **Vertical slice:** PDB + ChEMBL for one target family (for example,
   kinases or aminergic GPCRs), end to end, against a small committed fixture
   set.
3. Add BindingDB and PDBbind; measure how many PDBbind pairs the linker recovers.
4. Scale to full releases (bulk loading, indexing, run management).

## Local development

Install [uv](https://docs.astral.sh/uv/), then from the repository root:

```bash
cp .env.example .env
uv sync
docker compose up -d postgres
uv run pytest
```

The Compose file starts a local PostgreSQL 16 instance and persists its data in
a named Docker volume. `.env.example` contains development-only credentials;
change them for your local setup and do not commit `.env`. Downloaded source
files go under `DATA_DIR` (default `./data`, ignored by git). The schema and
migrations have not been implemented yet. Once they are added, setup will also
include a database migration command.

BLAST+ is an external program and is not installed by `uv`. Install it
separately (for example, from your system package manager or bioconda).

Run the project command with `uv run bioactivity-linker --help`. At this stage
it is only a CLI entry point scaffold; no ingestion or linking commands are
available yet.

## Repository layout

```text
.
├── docs/                         Architecture, data model, decisions
├── migrations/                   Database migration area (planned)
├── src/bioactivity_linker/
│   ├── db/                       PostgreSQL access and schema
│   ├── ingestion/sources/        Source adapters
│   ├── molecules/                Registration and molecule linking
│   ├── sequences/                BLAST comparison and target linking
│   └── linking/                  Structure/activity entry linking
└── tests/                        Automated tests
```
