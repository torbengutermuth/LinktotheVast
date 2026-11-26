# Bioactivity Linker

Bioactivity Linker is a local Python project for bringing together bioactivity
records and molecular structures from PDBBind, ChEMBL, the Protein Data Bank
(PDB), and BindingDB. It will normalize source data into PostgreSQL, register
and relate molecules, compare target sequences, and produce queryable links
between structures and activities.

The project is at the **scaffolding stage**: the repository layout and intended
responsibilities are in place, but source downloads, transformations, database
models, registration, alignments, and link generation are not implemented yet.

## Components

1. **Ingestion** (`src/bioactivity_linker/ingestion/`) — source-specific
   download and transformation adapters that load normalized records while
   retaining source identifiers and provenance.
2. **Molecule registry** (`src/bioactivity_linker/molecules/`) — RDKit-based
   standardization and registration, including relationships between molecules
   that are identical or share part of their structure.
3. **Sequence matching** (`src/bioactivity_linker/sequences/`) — sequence
   comparisons (for example, using BLAST or MMseqs2) and persisted alignments,
   identity, coverage, and mutation details.
4. **Linking** (`src/bioactivity_linker/linking/`) — combines registered
   molecules and sequence matches to connect PDB structures to bioactivity
   records, with queryable link existence and quality evidence.

The proposed database entities and their relationships are described in
[`docs/data-model.md`](docs/data-model.md). See the component-specific READMEs
for scope and planned responsibilities.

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
change them for your local setup and do not commit `.env`. The schema and
migrations have not been implemented yet. Once they are added, setup will also
include a database migration command.

Run the project command with `uv run bioactivity-linker --help`. At this stage
it is only a CLI entry point scaffold; no ingestion or linking commands are
available yet.

## Repository layout

```text
.
├── docs/                         Architecture and data-model notes
├── migrations/                   Database migration area (planned)
├── src/bioactivity_linker/
│   ├── db/                       PostgreSQL access and schema
│   ├── ingestion/sources/        PDBBind, ChEMBL, PDB, BindingDB adapters
│   ├── molecules/                RDKit molecule registration
│   ├── sequences/                Sequence matching and result persistence
│   └── linking/                  Structure-to-activity link generation
└── tests/                        Automated tests
```

See [`docs/architecture.md`](docs/architecture.md) for component boundaries
and the intended data flow.
