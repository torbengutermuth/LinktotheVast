# Data model

The PostgreSQL schema of the `linker` database. It implements the linking
model in the [README](../README.md#linking-model) and depends on
[`decisions.md`](decisions.md). Staging schemas (`pdb_staging`) and the ChEMBL
databases are described in the
[ingestion README](../src/bioactivity_linker/ingestion/README.md).

## `core` (implemented)

Defined in [`db/models.py`](../src/bioactivity_linker/db/models.py), created
by Alembic (`migrations/versions/0002_*` to `0006_*`), and filled by
`bioactivity-linker build structure` and `build activity`. Each command
rebuilds its side completely in one transaction, so the generated keys are
only stable within one build.

**Key names** (2026-12-01): every key column is named after its table in the
singular, `<table>_id` (`structure_molecules.structure_molecule_id`,
`activity_entries.activity_entry_id`), and a foreign key has the same name as
the key it points to (`structure_entries.structure_molecule_id`). Joins can
therefore use `USING (...)`. Identifiers taken from a source keep the
source's name (`chembl_activity_id`, `chembl_tid`, `chembl_molregno`,
`comp_id`, `pdb_id`).

The structure and activity sides have **separate, parallel tables** (decided
2026-12-01). They replace the shared registry (`molecules`, `sequences`,
`targets`) proposed earlier. Linking compares the two sides by InChIKey and,
later, by BLAST between `structure_sequences` and `activity_sequences`.

```
structure_molecules ─┐                    ┌─ activity_molecules
  (one per InChIKey) │                    │    (one per InChIKey)
  └ structure_molecule_parts              │    └ activity_molecule_parts
structure_molecule_sources (comp_id)      activity_molecule_sources (molregno)
                     │                    │
              structure_entries      activity_entries ── activity_entry_details (1:1)
              (pdb_id, molecule,     (ChEMBL activity,     ├─ activity_assays
               target)                molecule, target)    └─ activity_documents
                     │               │
                     │                    │
structure_targets ───┘                    └─ activity_targets (tid, or tid + variant)
  └ structure_target_sequences              └ activity_target_sequences
      └ structure_sequences                     └ activity_sequences
```

### Molecules

- **`structure_molecules`**, **`activity_molecules`**: `structure_molecule_id`
  / `activity_molecule_id`, `inchi`, `inchikey` (unique). The standard InChI of the standardized structure:
  `chembl_structure_pipeline` standardization of the ChEMBL molfile or of the
  CCD component's stereo SMILES, **without** splitting salts or mixtures
  ([`molecules/standardize.py`](../src/bioactivity_linker/molecules/standardize.py)).
  Also (D11): `smiles` (canonical CXSMILES with enhanced stereo from the
  molfile's chiral flag), and the mixture annotation `is_mixture`,
  `n_fragments`, `n_parts`, `n_organic_parts`.
- **`structure_molecule_parts`**, **`activity_molecule_parts`** (D11): one row
  per distinct fragment of a molecule (`part_index`, organic parts first,
  larger first; `n_copies`), with isotope labels removed and charges
  neutralized: `inchi`, `inchikey` (indexed), `smiles` (CXSMILES),
  `scaffold_smiles` (Bemis–Murcko, no stereo, hash-indexed), `is_organic`
  (contains carbon), `n_heavy_atoms`, and `error` if no InChI could be
  generated. Flags (D12): `is_counterion` (ChEMBL salt/solvent list, when the
  molecule has another organic part), `is_unwanted` (structure of an
  `exclude` CCD code), `is_linkable`, and `excluded_as`. Only linkable parts
  are compared by molecule linking; molecules without one
  (`n_linkable_parts` on the molecule) are not stored. For linking (D13):
  `smiles_without_stereo` (hash-indexed), `n_stereoisomers`, and
  `stereo_capped`; all SMILES come from the canonical tautomer.
- **`structure_molecule_part_stereoisomers`**,
  **`activity_molecule_part_stereoisomers`** (D13): every stereoisomer a part's
  stereo description allows (`stereoisomer_index`, `stereo_smiles`, canonical
  isomeric SMILES, hash-indexed); none for parts with more than 1,024.
- **`structure_molecule_sources`** (`comp_id` → `structure_molecule_id`),
  **`activity_molecule_sources`** (`chembl_molregno`, `chembl_id` →
  `activity_molecule_id`): which source molecules a molecule stands for. Source
  molecules with the same InChIKey share one molecule; each build reports
  these cases (`DATA_DIR/builds/<side>/molecule_duplicates.csv`) and the
  molecules that could not be standardized (`standardization_failures.csv`).

### Sequences and targets

- **`structure_sequences`**, **`activity_sequences`**: unique protein
  sequences (`sequence`, `length`, `sequence_md5` unique).
- **`structure_targets`**: all protein chains of a PDB entry (D1), as the set
  of their distinct SEQRES sequences. Entries with the same set share a target
  (`sequence_set_md5` unique, `n_sequences`).
- **`activity_targets`**: one per ChEMBL target with protein components, and
  one per (target, variant) used by an assay (`chembl_tid`,
  `chembl_variant_id`, `mutation`, name, type, organism). In a variant target
  the variant sequence replaces the component with the same accession (or the
  only component), or is added to a complex.
- **`structure_target_sequences`**, **`activity_target_sequences`**: target ↔
  sequence (n:m); on the activity side with the ChEMBL component, accession,
  and `is_variant`.

### Entries

- **`structure_entries`**: one per (PDB ID, molecule), with the entry's
  target. `n_instances` counts the ligand copies;
  `is_subject_of_investigation` (RCSB ligand of interest) and `is_covalent`
  are true if any copy has them. Ligand codes with status `exclude` (D5) and
  PDB entries without protein chains give no entries. The chains close to each
  ligand copy are in `pdb_staging.ligand_chain_contacts`.
- **`activity_entries`**: one per ChEMBL activity that could be linked: its
  compound has a structure that could be standardized and its target has a
  protein sequence. Only what linking needs: `activity_entry_id`,
  `chembl_activity_id` (the measurement), `activity_molecule_id`,
  `activity_target_id` (split 2026-12-01).
- **`activity_entry_details`**: everything else about the activity, 1:1 by
  `activity_entry_id`: assay and document, the ChEMBL compound
  (`chembl_molregno`) and record, the measurement as published (`type`,
  `relation`, `value`, `units`, …) and as standardized by ChEMBL
  (`standard_*`, `pchembl_value`), and curation fields (`activity_comment`,
  `data_validity_comment` and its description, `potential_duplicate`, …).
- **`activity_assays`**: description, assay type (with its description),
  test type, category, organism, strain, tissue, cell type, BAO format (with
  label), confidence score and relationship type (with descriptions), source,
  and the assay's target.
- **`activity_documents`**: title, authors, abstract, journal, year, DOI,
  PubMed ID, patent ID, source.

### Provenance

- **`build_info`** (`side`, `key`, `value`): source release (PDB release,
  ChEMBL version), build time, code, RDKit, and `chembl_structure_pipeline`
  versions, row counts, and duplicate and failure counts.

## `derived` (molecule links implemented)

- **`molecule_link_types`** (implemented): `molecule_link_type_id` (also the
  rank, most specific first), `name`, `description`: `identical`, `parent`,
  `set_subset`, `stereo_different`, `scaffold` (D2).
- **`molecule_links`** (implemented, `bioactivity-linker link molecules`):
  one row per (`structure_molecule_id`, `activity_molecule_id`) with its most
  specific `molecule_link_type_id`, the matching parts
  (`structure_molecule_part_id`, `activity_molecule_part_id`; NULL for
  `identical`), `subset_direction` for `set_subset`, and `same_inchi`. A
  build of either side empties it (`TRUNCATE ... CASCADE`), because the keys
  change.
- **`sequence_alignments`**: BLAST hits between structure and activity
  sequences: percent identity, alignment length, coverage of query and
  subject, mismatches, gaps, E-value, bit score, run.
- **`target_links`**: structure target, activity target, best identity,
  number of linked sequences on each side, run. All links that pass the
  identity rule are kept; best-match selection comes later.
- **`entry_links`**: structure entry, activity entry, molecule link type,
  target link (identity, number of linked sequences), whether the linked
  structure chains are close to the ligand, run. Rebuilt per run (D6).
- **`pipeline_runs`**: component, code version, tool versions (RDKit,
  `chembl_structure_pipeline`, BLAST+), configuration including thresholds,
  and the source releases used. Every derived row references a run.

Later sources (BindingDB, PDBbind) need a decision on whether they get their
own tables or a `source` column in the existing ones, and how measurements
that BindingDB imports from ChEMBL are grouped (`measurement_duplicates`).
