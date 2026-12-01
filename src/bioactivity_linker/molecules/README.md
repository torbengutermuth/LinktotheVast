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

## Implemented: standardization

[`standardize.py`](standardize.py) turns a ChEMBL molfile or a CCD stereo
SMILES into a standard InChI and InChIKey: `chembl_structure_pipeline`
`standardize_molblock` (no `get_parent`, so salts and mixtures are kept), then
`MolBlockToInchi` on the standardized molfile, as ChEMBL computes its
`standard_inchi`. SMILES go through an RDKit molfile first, so both sources
take the same path. When the InChI library rejects the molfile because of
dative metal–ligand bonds, they are removed and the InChI is generated again
(D10). The functions are pure and run in worker processes during `build
structure|activity`; the molecules land in `core.structure_molecules` and
`core.activity_molecules`.

`registry.py` (linking keys and molecule links) is still a placeholder.
