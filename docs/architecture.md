# Architecture and data flow

The project is organized as four pipeline components over one PostgreSQL-backed
normalized data store. Components should be independently runnable and
repeatable: source records retain their origin, and derived results should be
traceable to the inputs and tool/configuration that produced them.

## 1. Ingestion

`src/bioactivity_linker/ingestion/` owns acquisition and source-specific
parsing/transformations. Each source adapter handles its own release/download
process, source formats, and mapping to the shared entities. Initial adapters
are planned for:

- **PDBBind** — complex structures and associated binding-affinity records.
- **ChEMBL** — activities, assays, targets, and compounds.
- **PDB** — structures, chains, polymer sequences, and ligand identifiers.
- **BindingDB** — binding measurements, targets/sequences, and compounds.

Ingestion should preserve source record IDs, source release/version, units, and
raw measurement context rather than silently collapsing records that happen
to look equivalent.

## 2. Molecule registry

`src/bioactivity_linker/molecules/` reads molecule records and uses RDKit to
standardize structures and assign stable registry identities. It should retain
both the submitted structure and standardized representation. A relationship
table should describe exact identity separately from partial/substructure
relationships, including the method and evidence used to establish each one.

## 3. Sequence matching

`src/bioactivity_linker/sequences/` compares sequences in the normalized
sequence table. BLAST and MMseqs2 are candidate engines; they are external
programs rather than Python libraries, so the implementation should make the
selected executable, parameters, and version explicit. Persist alignments and
their identity, coverage, coordinates, and mutation/substitution details so
results can be inspected without rerunning the search.

## 4. Structure/activity linker

`src/bioactivity_linker/linking/` combines PDB structure/chain records,
sequence alignments, molecule registrations, and activity provenance to
produce explicit links to PDBBind, ChEMBL, and BindingDB records. A link should
record whether a match exists and expose its supporting evidence: sequence
identity/coverage and molecule relation (identical, related, or unmatched),
along with source IDs and the matching run/version. Keep the individual
evidence dimensions queryable; avoid hiding them in a single opaque score.

## Data flow

```text
PDBBind ─┐
ChEMBL ──┼─> source adapters ─> normalized PostgreSQL entities
PDB ─────┤                          │
BindingDB┘                          ├─> RDKit molecule registry/results
                                    ├─> sequence alignment/results
                                    └─> structure/activity links + evidence
```

Suggested implementation boundaries are reflected in the `src/` package.
Keep database access and shared entity definitions under `db/`; pipeline
components should depend on those shared interfaces rather than on one
another's internal parsing code.
