# Data model

The PostgreSQL schema of the `linker` database. It implements the linking
model in the [README](../README.md#linking-model) and depends on
[`decisions.md`](decisions.md). Staging schemas (`pdb_staging`) and the ChEMBL
databases are described in the
[ingestion README](../src/linktothevast/ingestion/README.md).

## `core` (implemented)

Defined in [`db/models.py`](../src/linktothevast/db/models.py), created
by Alembic (`migrations/versions/`, from `0002_*` on), and filled by
`linktothevast build structure` and `build activity`. Each command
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
`targets`) proposed earlier. Linking compares the two sides by registration hash
and further representations (D2, D19), and by BLAST between `structure_sequences`
and `activity_sequences`.

```
structure_molecules ─┐                    ┌─ activity_molecules
  (one per reg. hash)│                    │    (one per source + reg. hash)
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
          ^ structure_chains (pdb_id, asym_id)
```

### Molecules

- **`structure_molecules`**, **`activity_molecules`**: `structure_molecule_id`
  / `activity_molecule_id`, `registration_hash` (D19, migration 0017: RDKit's
  registration hash of the canonical tautomer, or of the drawn form if the tautomer
  loses defined stereo, `registered_drawn_form`; unique; on the activity side unique
  per `source`, D17: the sources are not merged), `inchi`, `inchikey` (indexed, no
  longer unique: a racemate and one enantiomer share it). Registered
  ([`molecules/registration.py`](../src/linktothevast/molecules/registration.py)):
  RDKit standardization of the CCD's stereo SMILES, ChEMBL's `canonical_smiles`
  or BindingDB's CXSMILES, **without** splitting salts or mixtures; the InChI is
  generated from the standardized drawn form. Also (D11): `smiles` (canonical
  CXSMILES with enhanced stereo: drawn stereo absolute, an AND group for ChEMBL's
  curated racemates), and the mixture annotation `is_mixture`, `n_fragments`,
  `n_parts`, `n_organic_parts`. Until 2026-12-09: `chembl_structure_pipeline`,
  the ChEMBL molfile with its chiral flag, one molecule per InChIKey.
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
  **`activity_molecule_sources`** (`activity_molecule_source_id`, `source`;
  `chembl_molregno`, `chembl_id` for ChEMBL, `comp_id` for PDBbind →
  `activity_molecule_id`): which source molecules a molecule stands for. Source
  molecules with the same InChIKey share one molecule; each build reports
  these cases (`DATA_DIR/builds/<side>/molecule_duplicates.csv`) and the
  molecules that could not be standardized (`standardization_failures.csv`).
- **`activity_chembl_molecules`** (2026-12-11, migration 0021): the ChEMBL family
  (`molecule_hierarchy`: the parent and every form with that parent) of each kept ChEMBL
  source molecule, also forms without a linkable activity: `chembl_molregno` (unique),
  `chembl_id`, `pref_name`, `parent_molregno`, `molecule_type`, `max_phase`, `full_mwt`,
  and ChEMBL's own `smiles`/`inchikey`. **`activity_molecule_names`**: their preferred
  names (`name_type` `PREFERRED`) and synonyms (ChEMBL's `syn_type`). Both are filled by
  `build activity`, so the explorer's name search and its parent/salt-form table need no
  ChEMBL database.

### Sequences and targets

- **`structure_sequences`**, **`activity_sequences`**: unique protein
  sequences (`sequence`, `length`, `sequence_md5` unique).
- **`structure_chains`** (D15): every polymer chain of a kept PDB entry (since D23 every
  entry with a protein chain, also without a usable ligand),
  `(pdb_id, asym_id)` with `auth_asym_id`, `entity_id`, `polymer_type`,
  `organisms`, `taxonomy_ids`, and the `structure_sequence_id` it carries
  (NULL for chains that are not protein). The join from a ligand contact,
  which names its chain by the *label* ID, to a sequence.
- **`structure_targets`**: all protein chains of a PDB entry (D1), as the set
  of their distinct SEQRES sequences. Entries with the same set share a target
  (`sequence_set_md5` unique, `n_sequences`).
- **`structure_pdb_entries`** (D23, migration 0022): one per PDB entry with a protein chain,
  `pdb_id` (primary key), its `structure_target_id`, and `n_structure_entries` (its usable
  ligand molecules; 0 for apo structures and entries with only excluded or unregistrable
  ligands). The entry -> target map for all entries; `structure_entries` has rows only for
  entries with a usable ligand.
- **`activity_targets`**: one per ChEMBL target with protein components, and
  one variant target per (target, distinct variant sequence) used by an assay
  (D16): `chembl_tid`, `chembl_variant_id` (smallest ChEMBL variant with that
  sequence), `mutation`, `name` (ChEMBL's `pref_name`, or
  `<pref_name>_variant<n>`), `variant_number` (n), `pref_name` (ChEMBL's),
  type, organism. In a variant target the variant sequence replaces the
  component with the same accession (or the only component), or is added to a
  complex. Assays on a variant are linked to the variant target only; a
  variant without a sequence (`UNDEFINED MUTATION`) is ignored.
  PDBbind targets (D17, `source = 'pdbbind'`, ChEMBL columns NULL): the
  distinct protein sequences of a PDB entry, one target per
  `sequence_set_md5` as on the structure side, `name` = the most frequent
  PDBbind protein name, `target_type` `SINGLE PROTEIN` or `PROTEIN COMPLEX`.
  BindingDB targets (D18): one per (target name, distinct chain sequences),
  `mutation` = the point mutations the name lists. The unique key is (`source`,
  `chembl_tid`, `chembl_variant_id`, `sequence_set_md5`, `name`).
- **`structure_target_sequences`**, **`activity_target_sequences`**: target ↔
  sequence (n:m); on the activity side with the ChEMBL component, accession,
  and `is_variant`.

### Entries

- **`structure_ligand_instances`** (D4, 2026-12-03): every copy of a
  structure entry's ligand: `pdb_id`, `asym_id` (label chain ID, as in the
  contact tables), `auth_asym_id`, `auth_seq_id`, `comp_id`, flags, and
  `n_neighbor_residues`. Entry links are made per copy.
- **`structure_entries`**: one per (PDB ID, molecule), with the entry's
  target. `n_instances` counts the ligand copies;
  `is_subject_of_investigation` (RCSB ligand of interest) and `is_covalent`
  are true if any copy has them. Ligand codes with status `exclude` (D5) and
  PDB entries without protein chains give no entries. The chains close to each
  ligand copy are in `pdb_staging.ligand_chain_contacts`.
- **`activity_entries`**: one per ChEMBL activity that could be linked: its
  compound has a structure that could be standardized and its target has a
  protein sequence; one per usable PDBbind complex (D17); and one per
  measurement of a usable BindingDB reactant set (D18). Only what linking
  needs: `activity_entry_id`, `source`, `chembl_activity_id`, `pdbbind_pdb_id`,
  or `bindingdb_reactant_set_id` (exactly one is set), `activity_molecule_id`,
  `activity_target_id` (split 2026-12-01).
- **`activity_entry_details`**: everything else about the activity, 1:1 by
  `activity_entry_id`: assay and document, the ChEMBL compound
  (`chembl_molregno`) and record, the measurement as published (`type`,
  `relation`, `value`, `units`, …) and as standardized by ChEMBL
  (`standard_*`, `pchembl_value`), and curation fields (`activity_comment`,
  `data_validity_comment` and its description, `potential_duplicate`, …).
  PDBbind rows fill the measurement the same way (nM, ChEMBL's pChEMBL rule
  and unit/endpoint IDs), `comp_id`, and PDBbind's note as
  `activity_comment`; assay, document, and ChEMBL fields are NULL.
  BindingDB rows likewise, with `bindingdb_monomer_id` and their document.
- **`activity_assays`**: description, assay type (with its description),
  test type, category, organism, strain, tissue, cell type, BAO format (with
  label), confidence score and relationship type (with descriptions), source,
  and the assay's target.
- **`activity_documents`**: title, authors, abstract, journal, year, DOI,
  PubMed ID, patent ID, source. BindingDB's curation sets (D18) are documents
  too (`source` `bindingdb`, `bindingdb_entry_doi`, no `chembl_doc_id`).

### Provenance

- **`build_info`** (`side`, `key`, `value`): source release (PDB release,
  ChEMBL version), build time, code, RDKit, and `chembl_structure_pipeline`
  versions, row counts, and duplicate and failure counts; since D20 also the data
  release label (`data_release`) and the counts of new public IDs (`public_ids_*`).

## `ids` (stable public IDs, D20, migration 0018)

Never truncated by a build; `core` rows point here (`public_molecule_id` on
`*_molecules` and `*_molecule_parts`, `public_target_id` on `*_targets`,
`public_activity_id` on `activity_entries`). Displayed with a prefix and no padding:
`VASTMOL12`, `VASTTAR12`, `VASTACT12`. Filled by `ingestion/public_ids.py` inside each
build.

- **`public_molecules`**: `public_molecule_id` (identity), `registration_hash`
  (unique; whole molecules and parts alike, both sides, all sources),
  `standardization`, `first_seen`, `replaced_by` (the ID that took over when no row
  uses this one any more; cleared when a later build uses it again).
- **`public_molecule_sources`** (`side`, `source`, `source_id` → `public_molecule_id`):
  the current whole-molecule ID of each source molecule (CCD code, ChEMBL ID,
  BindingDB monomer ID), replaced per side by every build.
- **`public_molecule_changes`**: a source molecule whose ID changed between builds
  (`old_public_molecule_id`, `new_public_molecule_id`, `changed_at`).
- **`public_targets`**: `public_target_id` (identity), `sequence_set_md5` (unique: MD5
  of the sorted, comma-joined MD5s of the distinct sequences), `n_sequences`,
  `first_seen`; shared by structure and activity targets.
- **`public_target_accessions`** (D21, migration 0019): primary key (`public_target_id`,
  `sequence_md5`, `accession`, `side`, `source`), plus `is_variant`; the UniProt
  accessions annotated to a target's sequences by `chembl`, `bindingdb` (activity side)
  and `sifts` (structure side, PDB chains with the sequence). Replaced per side by every
  build.
- **`public_activities`**: `public_activity_id` (identity), unique (`source`,
  `source_key`): ChEMBL activity ID, PDBbind PDB ID, BindingDB
  `<reactant_set_id>:<type>`.

## `derived` (molecule, target, and entry links implemented)

- **`molecule_link_types`** (implemented): `molecule_link_type_id` (also the
  rank, most specific first), `name`, `description`: `identical`, `processed_identical`,
  `stereo_subset`, `stereo_different`, `scaffold`, `similar` (D2; `parent` and
  `set_subset` until migration 0016; `similar` since 0023).
- **`molecule_links`** (implemented, `linktothevast link molecules`):
  one row per (`structure_molecule_id`, `activity_molecule_id`) with its most
  specific `molecule_link_type_id`, the matching parts
  (`structure_molecule_part_id`, `activity_molecule_part_id`; NULL for
  `identical`), `subset_direction` for `stereo_subset`, `same_inchi`, and
  `tautomeric_stereo_only` for `stereo_different` (stereo differs only at
  tautomeric atoms; migration 0016), and `tanimoto` (numeric(4,3), migration 0023):
  the compared parts' Tanimoto coefficient (Morgan radius 2, 2048 bits,
  stereo-free), 1 at levels 1–4, any value for `scaffold` (NULL where a part
  cannot be fingerprinted), at least the floor for `similar`.
  Scaffold links only for scaffolds with ≥ 7 heavy atoms or on the sugar
  allow-list (D2), similar links from Tanimoto 0.5; `derived.run_info`
  (component `molecule_links`) records the cutoff, the floor and the fingerprint. A build of either side empties it (`TRUNCATE ... CASCADE`),
  because the keys change.
- **`sequence_alignments`** (implemented, `linktothevast link sequences`;
  D15): one row per stored BLAST alignment (HSP) between a structure and an
  activity sequence, `hsp_index = 1` being the best by bit score: `identity`,
  `n_identical`, `alignment_length`, `n_mismatches`, `n_gap_opens`, `n_gaps`,
  `structure_start`/`structure_end`, `activity_start`/`activity_end`,
  `evalue`, `bit_score`, `score`, and `btop` (BLAST's trace-back, which
  reproduces the alignment residue by residue), and `is_chained` (the HSP belongs to
  the pair's chain, D3 amendment of 2026-12-11).
- **`sequence_matches`** (implemented): one row per sequence pair with its chained
  HSPs merged (D3 amendment, 2026-12-11) and the derived numbers for querying:
  `identity`, `n_identical`,
  `structure_coverage`, `activity_coverage`, `shorter_coverage` (the span of
  the alignment over the sequence's length), `evalue`, `bit_score`, `n_hsps`,
  `n_chained_hsps`, `best_hsp_identity`, `best_hsp_shorter_coverage`,
  and the flags `is_best_for_structure`, `is_best_for_activity`, `is_linked`
  (set by `link targets` from the thresholds it used).
- **`target_links`** (implemented, `linktothevast link targets`):
  structure target, activity target, the strongest linked sequence pair
  (`best_identity`, `best_coverage`, `best_evalue`, `best_bit_score`,
  `best_structure_sequence_id`, `best_activity_sequence_id`), how many
  sequence pairs and how many sequences of each side are linked, and how many
  sequences each target has. All links that pass the identity rule are kept;
  best-match selection comes later. A link does **not** say that the ligand is
  close to the matched chain -- that is entry linking's job (D4).
- **`entry_links`** (implemented, `linktothevast link entries`; D4):
  only the links: `entry_link_id`, `structure_entry_id`,
  `structure_ligand_instance_id` (one link per ligand copy),
  `activity_entry_id`. Linked when the molecules are linked and a linked
  sequence pair joins a chain the ligand copy touches to the activity target.
- **`entry_link_details`** (implemented; 1:1 with `entry_links`): a
  denormalized lookup row per link: `pdb_id`, `comp_id`, the ligand's chain
  and residue number, the copy's `is_subject_of_investigation` (RCSB ligand
  of interest) and `is_covalent` flags (recorded for filtering; they do not
  affect linking or selection), `activity_source` and `chembl_activity_id`,
  `pdbbind_pdb_id`, or `bindingdb_reactant_set_id`, both molecule IDs, the molecule
  link (`molecule_link_type_id`, `subset_direction`, `same_inchi`, `tanimoto`), both
  target IDs, the compared sequence pairs merged as one (`identity`,
  `shorter_coverage`, `bit_score`, the weakest `evalue`; D4), the strongest
  single pair (`structure_sequence_id`, `activity_sequence_id`,
  `best_pair_identity`), `compared_pairs` (`A:P49354 93.1 B:P49356 96.6`),
  completeness (`n_matched_structure_sequences` / `n_structure_sequences`,
  `n_matched_activity_sequences` / `n_activity_sequences`),
  `n_contact_chains`, `n_compared_chains`, and the binding-site comparison:
  `n_site_residues`, `n_site_identical`, `n_site_substituted`,
  `n_site_gaps`, `n_site_unaligned`, `n_site_other_chain_residues`,
  `site_coverage`, `site_outside_match` (no protein site residue compared, i.e.
  `site_coverage` 0; NULL without protein site residues; 2026-12-11),
  `has_site_mutation`, `site_mutations` (e.g. `A:I315T`), `target_type`, and the best-link annotation (D4), per activity source:
  `level_rank` (the link's rank among the copy's links of the same source and
  molecule link type: Tanimoto band of 0.1, then target, then Tanimoto; ranking B,
  migration 0023), `target_rank` (that rank at the copy's best molecule level in
  that source; NULL below it), `is_best_link` (rank 1 there), `n_best_targets`.
  The best links of all copies: `WHERE is_best_link` (partial index); ChEMBL's
  alone: `WHERE is_best_link AND activity_source = 'chembl'`. The best link left
  after a filter on the type or on `tanimoto` (at a step of 0.1): rank 1 at the
  most specific remaining level, `(structure_ligand_instance_id, activity_source,
  molecule_link_type_id)` indexed for it.
- **`run_info`** (implemented, `component`, `key`, `value`): what produced the
  current rows of a component -- tool versions (BLAST+), parameters,
  thresholds, row counts -- exactly as `core.build_info` does per side. It
  replaces the `pipeline_runs` table proposed earlier, and the derived rows
  carry no run key: every component is rebuilt completely (D15).

Further sources go into the existing activity tables with a `source` column,
as PDBbind (D17) and BindingDB (D18) do. BindingDB's imports from ChEMBL are
left out of the build (decided 2026-12-07); a paper curated by both stays in
both sources.

## `pdbbind_staging` (D17)

Filled by `linktothevast load pdbbind` from the registered index files
([`pdbbind/load.py`](../src/linktothevast/ingestion/sources/pdbbind/load.py)),
replaced as a whole by a schema rename:

- **`affinities`**: one row per line of `INDEX_general_PL_data` (key
  `line_number`): PDB code, resolution, release year, PDBbind's -logK, the
  measurement text, reference, ligand name, note, the parsed `comp_id`, the
  measurement in ChEMBL's fields, our `neg_log_value` and whether it differs
  from PDBbind's (`neg_log_mismatch`), `in_refined_set`, `skip_reason` (why a
  line can't become an activity), and the raw `line`.
- **`protein_names`**: PDB code, release year, UniProt ID, protein name.
- **`load_info`**: release, file hashes, counts.

## `bindingdb_staging` (D18)

Filled by `linktothevast load bindingdb` from the downloaded TSV archive
([`bindingdb/load.py`](../src/linktothevast/ingestion/sources/bindingdb/load.py)),
replaced as a whole by a schema rename. All lines, ChEMBL's imports included:

- **`reactant_sets`**: one row per line (key `reactant_set_id`): monomer ID,
  SMILES, InChI(Key), ligand and target name, organism, pH, temperature,
  curation source (`data_source`), article DOI, `entry_doi`, PMID, PubChem
  AID, patent number, authors, dates, institution, the PDB HET code and PDB
  IDs of the complex, cross references, the chain count, the
  `sequence_set_md5` of the distinct chain sequences, `named_mutations`, and
  `skip_reason`.
- **`measurements`**: one row per filled measurement column (key
  `reactant_set_id`, `type`): the text and the measurement in ChEMBL's
  fields, or `skip_reason = unparsed_value`.
- **`chains`**: one row per target chain (key `reactant_set_id`,
  `chain_number`): `sequence_md5` (or the `invalid_sequence` text), the
  chain's PDB IDs, UniProt names and IDs.
- **`sequences`**: the cleaned sequences by MD5.
- **`load_info`**: release, archive hashes, counts per curation source.
