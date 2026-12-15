# To do

Only what is still open. Finished work is described in `docs/decisions.md` (rules),
`docs/reports/runs.md` (run numbers) and `docs/cases.md` (examples); the git history keeps the
old versions of this list.

## Decisions for the owner

1. **D9 (validation)** and the *Proposed* sub-points of D1, D5, D17 and D18 (one entry per
   ligand molecule, CCD chemistry and covalent ligands, the PDBbind and BindingDB technical
   rules) are still Proposed. D7 (no RDKit cartridge) stays Proposed
   until a substructure search is needed.
2. **Case 20** (`docs/cases.md`): 39 structure/activity pairs with the same InChIKey are not
   linked, because the registration (D19) tells them apart (e.g. cimetidine). Keep, or add a rule.

## Data and linking

1. **Rebuild without ChEMBL source 37** (D18, decided 2026-12-15, code on branch
   `experimental`): `build activity` on the sample, then on `linker`, and the link steps
   (`link sequences` searches again if the activity sequence set changes). Then a new run
   section in `docs/reports/runs.md`, the paper's numbers (`paper/make_numbers.py`; `bdbDuplicates`
   and the source counts describe the overlap that is now removed), new exports and dumps, and
   the server update.
2. **PDBbind's index notes.** The bracketed notes of the PDBbind index are kept
   (`pdbbind_staging.affinities.note`, the activity's `activity_comment`) but unused:

   | note | lines | what it could change |
   | --- | ---: | --- |
   | Nonstandard assay | 545 | flag; maybe leave out of the high-quality subset |
   | Different protein in assay | 300 | the measured protein is not the crystallized one |
   | Covalent complex | 197 | compare with the structure side's `is_covalent` |
   | Incomplete ligand | 156 | flag |
   | Different ligand in assay | 134 | 54 say "racemic mixture": register as a racemate (AND group) |
   | Uncommon element | 96 | probably nothing |
   | Multiple sites | 55 | flag |

   First step: classify the notes into flags in `ingestion/sources/pdbbind/index.py` (pure,
   testable); then decide per flag between linking, the high-quality subset, or an annotation
   only. Example: 6H7O's racemic cyanopindolol (case 21).
3. **Obsolete PDBbind ligand codes.** 264 of PDBbind's 16,470 complexes are not linked at levels
   1–4 (259 are the Venn's "PDBbind only" region, paper Figure 2):

   | reason | complexes |
   | --- | ---: |
   | obsolete code with `replaced_by`, linked under the new code (BAM→BEN, I6P→IHP, …) | 20 |
   | oligosaccharides retired in the 2020 carbohydrate remediation | 112 |
   | obsolete code without `replaced_by`, same ligand under a new code (TDP→TPP, …) | 19 |
   | no linkable part (D12: citrate, HIS tag, buffers, glycerol, Zn) | 64 |
   | index code not among the entry's ligands | 37 |
   | code not in the CCD | 11 |
   | PDB entry obsolete (1JT1) | 1 |

   - Venn: map obsolete codes through `pdb_staging.ccd_components.replaced_by` in
     `paper/analysis/venn_five.py`, then regenerate the figure and `paper/numbers.tex`.
   - PDBbind build: when the code is obsolete without replacement or not among the entry's
     ligands, look for a ligand of the entry with the same InChIKey as the code's CCD definition
     (recovers the 19 and some of the 37). Check on the sample first.
   - Oligosaccharides (branched entities) as ligands would be a separate design decision.
4. **PDBbind has no document and isn't deduplicated against ChEMBL.** The PDB entry's primary
   citation gives PDBbind's paper for 16,111 of 16,263 activities; 2,243 complexes have exactly
   the same measurement in ChEMBL from the same paper
   (`docs/reports/pdbbind-chembl-value-agreement-2026-12-07.md`). Options: fill
   `core.activity_documents` for PDBbind rows, or mark the duplicates. Changes D17. Any
   deduplication must compare `standard_value`, not `pchembl_value` (ChEMBL's stored pChEMBL
   is 0.01 off for 2.7 % of activities).
5. **Best-link noise to look at** (curation rules rather than code fixes):
   - N-glycans (NAG) dominate the scaffold-only best links through the sugar allow-list
     (case 9): exclude glycan copies from best links, or drop the allow-list there.
   - Reference-sequence artefacts (HIV-1 RT K103R, case 6) and cofactors (H4B, nucleotides,
     case 7) in best links.
6. **Later options:** scaffold IDs if users want to cite scaffold groups (D20 has none); a
   faster tautomer tie-break (enumerate again only when a stereo element lies on a tautomeric
   path) if the 30 % of registration time matter.

## Releases and the public site

1. **Hosting the exports:** a Zenodo DOI per data release, linked from the public explorer. Only
   the public variant (D22); the PDBbind variant stays internal.
2. **Load test on a staging server** before relying on the scaled explorer (D24,
   `explorer/deploy/loadtest/`).
3. **Per-IP request limit** for the explorer (a Caddy build with `caddy-ratelimit`).
4. **Legal:** the filled `explorer/deploy/legal/privacy.md` on the server, Hetzner's data
   processing agreement, and the Impressum (postponed by the owner).
