# Resources

## `unwanted_ligands.csv`

PDB chemical component codes that do not create structure entries: ions,
solvents, buffers, cryoprotectants, detergents, precipitants, and similar
crystallization or purification additives.

**Source:** Table S3 of the supporting information of Ehmki, Gutermuth,
Harren, Kurtz, and Rarey, "ActivityFinder: Toward the Fully Automatic
Integration of Structural and Binding Affinity Data", *J. Chem. Inf. Model.*
2026, 66, 1013–1034, [doi:10.1021/acs.jcim.5c02505](https://doi.org/10.1021/acs.jcim.5c02505)
(file `unwanted_ligands.csv` in SI archive `ci5c02505_si_002.zip`).

The SI lists 272 (code, category) rows covering 206 unique codes. Some codes
belong to several categories. This file has one row per code.

| Column | Meaning |
| --- | --- |
| `het_code` | CCD component ID |
| `categories` | `;`-separated ActivityFinder categories |
| `ccd_name`, `ccd_type` | Name and type in the CCD (RCSB lookup, 2026-11-26) |
| `status` | `exclude`, `review`, or `not_in_ccd` (see below) |
| `note` | Why a code is not plainly excluded |
| `source` | Where the entry came from. Add your own rows with a different source. |

### Status values

- **`exclude`**: the CCD component matches its category. Ligands with this code
  do not create structure entries.
- **`review`**: the CCD component with this code is a molecule that can be a
  genuine ligand, and often is not what the category describes. Examples: `STI`
  is imatinib, `BEN` is benzamidine, `TOL` is tolrestat, and `CHC` is
  obeticholic acid. Glutathione (`GSH`) and pyruvate (`PYR`) are also here
  because they are genuine substrates. **These codes are not excluded** until
  someone decides each one; change the status to `exclude` or remove the row
  after review.
- **`not_in_ccd`**: the code doesn't exist in the current CCD, so it never
  matches. This covers made-up names (`CHAPS`, `DDM`, `NP40`, …) and retired
  codes (`MAL`, `SUC`, `TRE`). Since the PDB's 2020 carbohydrate remediation,
  oligosaccharides such as maltose are represented as branched entities. Kept
  for traceability.

To refresh the CCD columns, query `https://data.rcsb.org/graphql` with
`chem_comps(comp_ids: [...]) { chem_comp { id name type } }`.

## `sample_extras.toml`

What every sample build (`build structure|activity --sample N`, decision D14)
includes on top of the bucket rule: `pdb_ids` (every ligand instance of these
PDB entries) and `chembl_targets` (every activity on these ChEMBL targets,
variant assays included, with their molecules). For cases that should be
checked by hand on every iteration; currently 3QRJ and CHEMBL1862. Both sides
must be rebuilt after a change, because `link` compares the recorded extras.

## `scaffold_allow_list.toml`

Bemis–Murcko scaffolds that get scaffold links although they are smaller than
the cutoff of `link molecules --min-scaffold-atoms` (default 7 heavy atoms,
decision D2): `C1CCOCC1` (pyranoses) and `C1CCOC1` (furanoses). Entries are
canonicalized with RDKit before comparison, so any valid SMILES of the ring
works. A change takes effect at the next `link molecules`; no rebuild needed.
