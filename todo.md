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

1. **After the rebuild without ChEMBL source 37 and with Tanimoto links** (D18, D2 level 6,
   D4 ranking B; branch `experimental`, `linker` rebuilt 2026-12-15): rebuild `linker_sample`
   the same way; the paper's numbers (`paper/make_numbers.py`; `bdbDuplicates` and the source
   counts describe the overlap that is now removed, and the link counts gain level 6); new
   exports and dumps; the server update, with `linker_access.sql` run again (migration 0023
   adds columns to viewed tables: drop the `pub_*` schemas first).
2. **Similarity links to look at** (2026-12-15): whether 0.5 is the right stored floor (the
   owner suggested a slider from about 0.5 to 0.9; 0.5 was chosen as the lowest step), and
   whether `similar` links should count in the paper's linked-complex numbers or stay apart
   like `scaffold`. On the full data they triple the entry links (10.8 million, 7.3 million `similar`,
   `linker` 39 GB): watch the public explorer's query times, and consider a higher stored floor
   (0.6 halves them). The Tanimoto search takes 60 min and logs no progress; a progress line per
   block and a tighter bound would help.
3. **PDBbind's index notes.** The bracketed notes of the PDBbind index are kept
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
4. **Obsolete PDBbind ligand codes.** 264 of PDBbind's 16,470 complexes are not linked at levels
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
5. **PDBbind has no document and isn't deduplicated against ChEMBL.** The PDB entry's primary
   citation gives PDBbind's paper for 16,111 of 16,263 activities; 2,243 complexes have exactly
   the same measurement in ChEMBL from the same paper
   (`docs/reports/pdbbind-chembl-value-agreement-2026-12-07.md`). Options: fill
   `core.activity_documents` for PDBbind rows, or mark the duplicates. Changes D17. Any
   deduplication must compare `standard_value`, not `pchembl_value` (ChEMBL's stored pChEMBL
   is 0.01 off for 2.7 % of activities).
6. **Best-link noise to look at** (curation rules rather than code fixes):
   - N-glycans (NAG) dominate the scaffold-only best links through the sugar allow-list
     (case 9): exclude glycan copies from best links, or drop the allow-list there.
   - Reference-sequence artefacts (HIV-1 RT K103R, case 6) and cofactors (H4B, nucleotides,
     case 7) in best links.
7. **Later options:** scaffold IDs if users want to cite scaffold groups (D20 has none); a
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
