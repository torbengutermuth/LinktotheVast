# Molecule registry and molecule linking

This package registers molecules and links them to each other. See decision
D2 in [`../../../docs/decisions.md`](../../../docs/decisions.md).

Link types and their keys:

| Link type | Derived from |
| --- | --- |
| `identical` | Same registration hash of the whole molecule |
| `processed_identical` | Same registration hash of a linkable part |
| `stereo_subset` | Same stereo-free SMILES, one part's stereoisomers inside the other's |
| `stereo_different` | Same stereo-free SMILES, any other stereo relation |
| `scaffold` | Same Bemis–Murcko scaffold (≥ 7 heavy atoms or allow-listed) |
| `similar` | Tanimoto ≥ 0.5 between Morgan fingerprints (radius 2, 2048 bits) of the stereo-free canonical tautomers |

## Design notes

- Keep standardization and key computation as pure functions (molecule in,
  result dataclass out) so they can be unit tested without a database.
- Use CCD chemistry for PDB ligands; don't perceive bond orders from
  coordinates.
- Record the RDKit version and the standardization label (`STANDARDIZATION`) in
  each build (`core.build_info`); linking refuses builds that differ.

## Implemented: registration (D19)

[`registration.py`](registration.py) registers a source molecule (since
2026-12-09; before, `standardize.py` ran `chembl_structure_pipeline` on molfiles):

- **Inputs** are SMILES on every side (`KINDS`): the CCD's stereo SMILES (also
  for PDBbind), BindingDB's CXSMILES, ChEMBL's `canonical_smiles`. Drawn stereo is
  absolute; only ChEMBL's curated `chirality = 0` puts it into an AND group
  (`chembl_kind`). The molfile chiral flag is not used (`docs/cases.md` case 17).
- **Standardization:** RDKit `RemoveHs` (also hydrogens that define double-bond
  stereo), `Normalize`, the charge-balancing `Uncharger`; salts and mixtures kept.
- **Registration:** the canonical tautomer (D13) of the molecule and of each
  distinct part (isotopes removed, neutralized), with RDKit's `RegistrationHash`
  layers (tautomer hash v2) and full hash; each part also gets its stereoisomers
  and Bemis–Murcko scaffold. If the canonical tautomer has fewer defined stereo
  elements than the drawn form (it moved a double bond that carried E/Z, or the H
  of a defined centre), the **drawn form** is hashed instead
  (`registered_drawn_form`), so stereoisomers keep apart; the part's stereo-free
  SMILES, tautomer hash, stereoisomers and scaffold still come from the canonical
  tautomer (`Part.skeleton`).
- **InChI** is generated from the standardized drawn form (not the tautomer), so
  it matches ChEMBL's `standard_inchi_key`. [`inchi.py`](inchi.py) holds the
  InChI generation with the dative-bond fallback (D10).

`build_record` is the pool function of `build structure|activity`; molecules
without an InChI count as not registered. The molecules land in
`core.*_molecules`, deduplicated by hash, and their parts in
`core.*_molecule_parts`. `registry build|compare` (`../registry/`) writes the
same registrations into lwreg's table layout, as a cross-check.

## Implemented: representations (D11, D13)

[`representations.py`](representations.py) holds the helpers the registration
shares: canonical tautomer, enhanced-stereo CXSMILES, stereoisomers, scaffold.

[`counterions.py`](counterions.py) (D12) builds the reference keys of parts
excluded from linking: ChEMBL's salt and solvent lists, and the structures of
the unwanted ligands with status `exclude`. Whether a listed part counts as a
counter-ion depends on the rest of the molecule and is decided in SQL during
the build (`ingestion/entries.py`).

For molecule linking (D13) every part also gets, from RDKit's canonical
tautomer (stereo kept): its stereo-free SMILES (the registration's no-stereo
layer) and all stereoisomers its stereo description allows (up to 1,024;
`stereo_capped` above). The tautomer
search is limited to 100 tautomers and transformations by default
(`set_max_tautomers`, `build ... --max-tautomers N`); worker processes set it
in their pool initializer. The links
themselves are computed in SQL by `linking/molecule_links.py`.

[`scaffolds.py`](scaffolds.py) decides which scaffolds get scaffold links (D2):
at least 7 heavy atoms, or on `resources/scaffold_allow_list.toml` (pyranose
and furanose rings). It is applied at link time, so it needs no rebuild.

[`similarity.py`](similarity.py) holds the similarity search of level 6 (D2), pure numpy and
RDKit: Morgan fingerprints packed into 32 64-bit words, Tanimoto by popcount
(`np.bitwise_count`, about 11 million pairs per second and core, three times RDKit's
`BulkTanimotoSimilarity`), the targets sorted by bit count so that a query with `a` bits only
meets targets with `t·a ≤ b ≤ a/t` bits, blocks of queries in threads. Unit tests compare it
with RDKit and with a brute-force search. Like the scaffold rule it runs at link time.


