# Initial data-model proposal

This is a starting point for the PostgreSQL schema, not a finalized schema.
It implements the linking model in the [README](../README.md#linking-model)
and depends on [`decisions.md`](decisions.md).

## Provenance

- **`source_releases`**: source name, release/version, download date, file
  checksums, licence identifier.
- **`pipeline_runs`**: component, code version, tool versions (RDKit,
  `chembl_structure_pipeline`, BLAST+), configuration including thresholds,
  and the source releases used. Every derived row references a run.

## Molecules

- **`source_molecules`**: the structure as submitted by a source (molfile,
  SMILES, or CCD component) and its source identifiers.
- **`molecules`**: registry entries: standardized structure, standard
  InChIKey, and the linking keys (parent key, constitution key, stereo
  descriptor, Bemis–Murcko scaffold key).
- **`molecule_registrations`**: source molecule → registry molecule, with the
  standardization run and any warnings.
- **`molecule_links`**: `molecule_a`, `molecule_b`, `link_type` (`identical`,
  `parent`, `set_subset`, `stereo_different`, `scaffold`), direction for
  `set_subset`, `via_parent` flag, run.

## Sequences and targets

- **`sequences`**: unique amino-acid sequences (stored once, keyed by hash).
- **`targets`**: a source target: source and source ID, target type,
  organism, variant/mutation description where given. A target may have no
  sequences (e.g. ChEMBL cell-line or organism targets); its activity entries
  are kept but cannot link.
- **`target_sequences`**: target ↔ sequence (n:m), with the role of the
  sequence (e.g. PDB chain IDs, ChEMBL component).
- **`sequence_alignments`**: BLAST hits between unique sequences: query,
  subject, percent identity, alignment length, coverage of query and subject,
  mismatches, gaps, E-value, bit score, run.
- **`target_links`**: `target_a`, `target_b`, best identity, number of
  linked sequences on each side, run. All links that pass the identity rule are
  kept; best-match selection comes later.

## Activity entries

- **`documents`**: publications (DOI, PMID, source document IDs).
- **`assays`**: assay type, description, organism, cell line/tissue, source
  ID, document.
- **`activity_entries`**: one per source activity record:
  - registry molecule (via its source molecule) and target;
  - measurement as published: endpoint type, relation, value, unit;
  - standardized measurement: endpoint, relation, value, unit, and a −log10
    molar value where conversion is valid (pChEMBL where ChEMBL provides it);
  - assay, document, source record ID, and source release;
  - source metadata where available, for later filtering:
    - ChEMBL: assay type, BAO format, target type, confidence score,
      relationship type, organism, cell line, tissue, data-validity comment,
      potential-duplicate flag;
    - BindingDB: assay conditions (pH, temperature) and curation source.
- **`measurement_duplicates`**: groups of activity entries from different
  sources that describe the same measurement (BindingDB imports ChEMBL data).
  Entries are kept; only the grouping is added.

## Structure entries

- **`structures`**: PDB ID, method, resolution, release date, primary
  citation document.
- **`structure_entries`**: one per (structure, registry molecule): the
  molecule, target (all protein chains of the structure), structure, source
  (PDB or PDBbind), and flags (covalent, …).
- **`ligand_instances`**: the individual copies of the ligand that belong to
  a structure entry (chain, residue number, CCD component).
- **`ligand_chain_contacts`**: minimum heavy-atom distance between each
  ligand instance and each protein chain of the structure. A chain counts as
  close to the ligand below a configurable cutoff (default 5 Å).
- **`unwanted_ligands`**: loaded from
  `src/bioactivity_linker/resources/unwanted_ligands.csv` (code, categories,
  status), so each run records which list version it used.

## Entry links

- **`entry_links`**: `structure_entry`, `activity_entry`, molecule link type,
  target link (identity, number of linked sequences), whether the linked
  structure chains are close to the ligand, run.
  Rebuilt per run (D6).

## Keys and indexes

- Surrogate primary keys on all tables.
- Unique constraints on (`source_release`, source identifier) for source
  records, on standard InChIKey for registry molecules, and on the sequence
  hash.
- Indexes on all foreign keys, the molecule linking keys, PDB IDs, and DOIs.
- Derived tables are keyed by `pipeline_run`, so a rebuild replaces them
  without touching source data.
