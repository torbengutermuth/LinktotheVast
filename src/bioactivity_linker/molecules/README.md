# Molecule registry and molecule linking

This package registers molecules and links them to each other. See decision
D2 in [`../../../docs/decisions.md`](../../../docs/decisions.md).

## Planned responsibilities

- Standardize source molecules (from ChEMBL, BindingDB, PDBbind, and the CCD
  for PDB ligands) with RDKit and `chembl_structure_pipeline`, and register
  them in `molecules`.
- Compute linking keys per molecule: structure key, parent key (salts,
  solvents, and isotopes removed), constitution key, stereo descriptor, and
  Bemis–Murcko scaffold key.
- Derive molecule links by joining on those keys:

  | Link type | Derived from |
  | --- | --- |
  | `identical` | Same structure key |
  | `parent` | Same parent key |
  | `set_subset` | Same constitution key, compatible stereo descriptors |
  | `stereo_different` | Same constitution key, conflicting stereo descriptors |
  | `scaffold` | Same scaffold key |

## Design notes

- Keep standardization and key computation as pure functions (molecule in,
  result dataclass out) so they can be unit tested without a database.
- Use CCD chemistry for PDB ligands; don't perceive bond orders from
  coordinates.
- Normalize charges and compare on standard InChIKeys, which also merges
  common tautomers.
- Record RDKit and `chembl_structure_pipeline` versions in each run.

`registry.py` is currently a placeholder.
