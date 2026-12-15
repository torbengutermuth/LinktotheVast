# Architecture and data flow

The project links **activity entries** to **structure entries** (see the
linking model in the [README](../README.md#linking-model)). Pipeline
components run over one PostgreSQL data store. Each component is
independently runnable and repeatable: source records keep their origin, and
derived results are traceable to the inputs, tools, and configuration that
produced them. Decisions and open questions are in
[`decisions.md`](decisions.md).

## Data sources

| Source | Produces |
| --- | --- |
| **PDB** (+ Chemical Component Dictionary) | Structure entries: ligands, chains, entity sequences, citations |
| **ChEMBL** | Activity entries (without its import of BindingDB's patents, D18): molecules, measurements, assays, documents, target sequences |
| **BindingDB** | Activity entries (D18, without its ChEMBL imports): molecules, measurements, target chain sequences, curation sets with DOIs |
| **PDBbind** | Activity entries (v2020 binding data, D17); its structures are the PDB's. Its own pairs are the validation set |

Licensing and acquisition differ per source; PDBbind in particular cannot be
downloaded by script. See
[`../src/linktothevast/ingestion/README.md`](../src/linktothevast/ingestion/README.md).

## Storage layers

- **raw**: downloaded files under `DATA_DIR`, keyed by source and release,
  with checksums. Never modified after download.
- **staging**: source data in queryable form: schemas `pdb_staging`,
  `pdbbind_staging`, `bindingdb_staging` and `uniprot_staging` of the `linker`
  database, and one `chembl_<version>` database per ChEMBL release, restored
  from EBI's dump (decision D6a).
- **core** (schema `core`, managed by Alembic, filled by `linktothevast
  build structure|activity`): one set of tables per side (D10): molecules
  (one per registration hash, D19), unique sequences, targets, and structure or activity
  entries, plus ChEMBL assays and documents (see [`data-model.md`](data-model.md)).
- **derived** (schema `derived`, managed by Alembic): molecule links, BLAST
  alignments, target links, and entry links, rebuilt completely by each link
  step; `derived.run_info` records what produced them.
- **ids** (schema `ids`, managed by Alembic, never truncated): the stable
  public IDs `VASTMOL`, `VASTTAR`, `VASTACT` (D20) and the UniProt accessions
  per `VASTTAR` (D21). `core` rows point to them, so rebuilds keep the
  numbers.
- **exports**: files for sharing under `DATA_DIR/exports/` (D22).

## Components

### 1. Ingestion

`src/linktothevast/ingestion/` handles acquisition and source-specific
parsing. Each adapter implements three idempotent steps, keyed by source
release:

1. `fetch`: download raw files.
2. `transform`: parse them into staging rows.
3. `load`: COPY and SQL into core.

The `load` step into core is `linktothevast build structure|activity`
(`ingestion/sources/pdb/entries.py`, `ingestion/sources/chembl_entries.py`):
it creates molecules, target sequences, and structure or activity entries.
The PDB side skips ligands on the unwanted-ligand list (D5); ligand–chain
distances stay in `pdb_staging`. Source record IDs, releases, units, and raw
measurement context are kept.

### 2. Molecule registry and molecule linking

`src/linktothevast/molecules/` registers source molecules (`registration.py`,
D19: RDKit standardization, canonical tautomer, RDKit's registration hash for the
molecule and each part, standard InChI on the drawn form) and computes the keys
the molecule links of decision D2 join on (hashes, stereo-free SMILES,
stereoisomers, scaffolds); `linking/molecule_links.py` joins on them in SQL. Structure logic is pure Python over RDKit
objects; a thin layer handles persistence.

### 3. Sequences and target linking

`src/linktothevast/sequences/`:

1. Exports the deduplicated sequences of both sides to FASTA, named by their
   MD5, and builds a BLAST database from the smaller (activity) set.
2. Runs `blastp` chunk by chunk (`link sequences`) and loads the hits into
   `derived.sequence_alignments` (with BLAST's `btop` trace-back) and
   `derived.sequence_matches` (one row per sequence pair: the chained HSPs merged,
   the coverages, the best-match flags).
3. Links targets that share at least one sequence pair passing the identity
   rule (`link targets`, D3), recording the strongest pair and the number of
   linked sequences on each side.

The BLAST+ version, the parameters, and the thresholds are recorded in
`derived.run_info`. Hits are cached per content (parameters plus both sequence
sets), so a rebuild of `core` only has to map them onto the new keys
(`link sequences --reload-only`). See decision D15.

### 4. Entry linking

`src/linktothevast/linking/entry_links.py` (`link entries`) joins each
ligand copy of a structure entry to activity entries through molecule links
**and** a linked sequence pair on a chain the copy touches, and records the
evidence from both plus the binding-site mutations (D4).
`linking/selection.py` marks the best link per ligand copy and activity
source.

### 5. Public IDs, exports and the explorer

`ingestion/public_ids.py` allocates the public IDs inside each build (D20,
D21). `src/linktothevast/export/` writes the file exports (D22), with a public
variant that never contains a PDBbind row. The read-only Streamlit explorer
lives in [`explorer/`](../explorer/README.md), a separate uv project with its
own deployment; anonymous visitors of the public site read a PDBbind-free copy
of the database (D24).

## Data flow

```text
PDB/CCD ────────────────────> structure entries ─┐
ChEMBL, BindingDB, PDBbind ──> activity entries ──┤
                                                  │
              molecules ──> registry ──> molecule links ─┐
              sequences ──> BLAST ────> target links ────┤
                                                         │
             entry links (molecule link AND target link) ─> best links, exports, explorer
```

Molecule linking and target linking do not depend on each other. Entry
linking depends on both.

## Boundaries

Database access and shared entity definitions live under `db/`. Pipeline
components depend on those shared interfaces, not on one another's parsing
code. Scientific logic (standardization, key computation, BLAST output
parsing, link rules) is kept free of database I/O so it can be unit tested on
small inputs.
