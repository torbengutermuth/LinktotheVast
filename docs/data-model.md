# Initial data-model proposal

This is a starting point for the PostgreSQL schema, not an implemented or
finalized schema. The normalized core should include the four requested
entities—activities, targets, sequences, and molecules—plus structures and
derived-result tables required to make the linker queryable.

## Core entities

- **`activities`** — measured activity value, relation/operator (such as `=` or
  `<`), unit, activity type, assay context, and a foreign key to its source
  record. Do not discard the original value or unit during normalization.
- **`targets`** — source-independent target identity and target type, with
  source identifiers recorded separately.
- **`sequences`** — amino-acid sequence and sequence metadata. A target can have
  multiple sequences (for example, isoforms or constructs); model that
  relationship explicitly rather than assuming one sequence per target.
- **`molecules`** — source structure/identifiers and standardized chemical
  representations/registry identity. Preserve a path back to the submitted
  source representation.
- **`structures`** — PDB entry, chain, ligand/instance identifiers, and
  relationships to target sequences and molecule records.

Source record identifiers and provenance should be modeled so the same
normalized entity can be traced to one or more records from PDBBind, ChEMBL,
PDB, and BindingDB. Activity-to-target and activity-to-molecule associations
should be explicit and support records that are incomplete or ambiguous.

## Derived and relationship tables

- **Molecule relationships** — pairs of registered molecules, relation type
  (exact identity, parent/fragment or other configured partial relation), and
  method/version/evidence.
- **Sequence alignments** — query and subject sequences, alignment coordinates,
  identity, coverage, gaps, score, tool/version, and search parameters.
- **Mutation details** — residue-level differences linked to an alignment,
  including positions and the compared residues.
- **Structure/activity links** — links between a structure/chain and activity
  or source activity record, with existence/status and separate molecule and
  sequence evidence (identity, coverage, relation, and provenance).

Use stable primary keys for normalized entities, unique constraints for
source-system identifiers, and indexes on foreign keys and commonly queried
identifiers. Derived tables should identify the run/configuration that
generated results so they can be refreshed without losing source data.
