# Run log: numbers behind the decisions

The decisions in [`../decisions.md`](../decisions.md) state the rules. This file keeps the
numbers of the runs that introduced or changed them, oldest first, so a rule can be checked
against what it did to the data. "Sample" is the 1/10 build in `linker_sample` (D14); "full" is
`linker`.

Old link-type names appear where the run predates the rename of 2026-12-09:
`parent` = `processed_identical`, `set_subset` = `stereo_subset` (D2).

## 2026-12-03: first full run

The whole pipeline on `linker` (PDB release 2026-11-26, ChEMBL 37 only, BLAST+ 2.16.0, 12
logical CPUs), with the rules of that day (old link-type names, best HSP only, molecules by
InChIKey). Link report: `docs/cases.md` case 9.

| Step | Time | Result |
| --- | --- | --- |
| `build structure` | 2 min | 47,338 molecules, 89,240 sequences, 595,962 chains, 200,013 entries, 740,916 ligand copies |
| `build activity` (10 workers) | 65 min | 1.92 million molecules, 15,745 targets, 14,308 sequences, 10.8 million entries |
| `link molecules` | 5 min | identical 11,918; parent 1,283; set_subset 12,723; stereo_different 5,134; scaffold 6.6 million |
| `link sequences --threads 10` | 17 min | 86,436 × 14,299 sequences, 3.7 million hits (1.9 GB), 167,950 stored pairs, 101,284 linked |
| `link targets` | 6 s | 254,059 target links |
| `link entries` | 16 min | 2.79 million entry links, 742,573 best links for 69,589 ligand copies |

## 2026-12-03: scaffold cutoff (D2)

Before the cutoff all scaffold links were stored: 93.3 million on the full data, 84.5 million
through benzene. The cutoff (≥ 7 heavy atoms or allow-listed) leaves about 6.6 million (7 %),
and keeps all but 125 of the ~14,200 scaffolds that occur on both sides.

## 2026-12-03: entry links on the sample (D4)

Requiring the ligand copy to touch a matched chain removes 44 % of the (copy, activity target)
pairs on the 1/10 sample. Ranking PDBbind together with ChEMBL gave PDBbind the best link of
16,641 copies, 7,289 of them with a perfect ChEMBL match; ranking per source (D4 step 4)
followed from that.

## 2026-12-03: PDBbind v2020.R1 (D17)

`load pdbbind` against PDB 2026-11-26: 19,037 lines, every measurement parsed (16,231 with `=`,
239 with `<`, `<=`, `~`). Not usable: 2,455 peptides, 98 several codes, 14 qualified codes, 131
obsolete codes without a replacement (mostly the carbohydrate remediation, e.g. `ACR` in 1AGM),
11 codes not in the CCD, 1 entry no longer in the PDB. About 16,300 remain before
standardization; 38 of them name a code that is no longer in the entry (e.g. 1TYR `REA`, now
`9CR`).

Full run: 16,263 PDBbind activity entries; results, validation and the best-link side effect in
[`pdbbind-integration-report-2026-12-03.md`](pdbbind-integration-report-2026-12-03.md).

ChEMBL 37 variants (D16): 2,965 (target, variant) pairs with a sequence, about 20,000 assays.

## 2026-12-08: BindingDB 202612 (D18)

`load bindingdb`: 3,247,008 lines, 1,658,234 of them from ChEMBL; the others are 1,351,383 US
patents, 102,553 PubChem, 93,088 curated from the literature, 27,715 PDSP Ki, 9,953 WIPO, 2,990
D3R, 818 CSAR, 274 from the Taylor group. 11,392 distinct sequences; not usable: 131 invalid
sequences, 2,136 lines without a measurement, 75 without SMILES; 6 values not parsed.

Full run: 1,590,196 BindingDB activities, 94,535 of them linked. +1,409 PDB entries with a link
(+3.2 %), +1,202 at high quality (+4.2 %). ChEMBL's and PDBbind's links are unchanged. Details in
[`bindingdb-integration-report-2026-12-08.md`](bindingdb-integration-report-2026-12-08.md).

Validation against BindingDB's own complexes (D9): on the full data 3,252 of 3,353 reactant sets
with one (97 %) link to it, 3,146 as `identical`; most misses are targets below D3's thresholds
(BindingDB allows 85 % identity). On the sample 363 of 382 (95 %).

## 2026-12-09: molecule registration (D19)

### Registry cross-check on the sample

284,474 source molecules (ChEMBL 198,937, BindingDB 79,647, PDB 4,634, PDBbind 1,256) give
228,923 distinct molecules, 227,552 parts and 132,384 scaffolds (360,144 structures), no errors,
in 14 minutes with 10 workers. 7,644 source molecules are mixtures. Against the links of the old
pipeline (`docs/cases.md` case 17):

- The registry finds every existing link.
- ChEMBL `set_subset` (1,285): 636 move up (550 `identical`, 86 `parent`), all with chiral flag
  0; 160 move down to `stereo_different` (ChEMBL drew the other enantiomer).
- The imine-H fix turns 38 ChEMBL `scaffold` links into `identical` (22), `parent` (6),
  `set_subset` (4) or `stereo_different` (6). 13 pairs had no link at all (ChEMBL 10,
  BindingDB 3); the 6 that become `identical` are imine-H cases (`ALG`, `LVO`, `4HX`, `ZRG`).
- A separate `tautomer` level adds nothing: the canonical tautomer already merges every tautomer
  pair the tautomer hash finds.
- PDBbind unchanged. BindingDB: 4 of 133 `stereo_subset` links become `identical` (case 16, e.g.
  `8E1`, `HYM`), 5 `scaffold` links move up and 3 new pairs appear (imine H).
- `stereo_different` pairs whose stereo differs only at tautomeric atoms: 9 in the registry, 7 in
  `derived.molecule_links`.

### Second step: the core builds register (sample)

Structure 19 s, activity 16 min with 10 workers, link molecules 3 s.

| | before | after |
| --- | ---: | ---: |
| `identical` | 3,026 | 3,603 |
| `processed_identical` | 125 | 209 |
| `stereo_subset` | 1,420 | 652 |
| `stereo_different` | 722 | 872 |
| `scaffold` | 78,286 | 78,393 |
| `tautomeric_stereo_only` | 7 | 11 |
| entry links | 71,242 | 71,281 |

- No pair loses its link. ChEMBL: 552 `stereo_subset` → `identical`, 84 → `processed_identical`,
  167 → `stereo_different` (the stereo rule), 21 `stereo_different` → `stereo_subset`, 38
  `scaffold` links move up (imine H), 10 new pairs. BindingDB: 4 `stereo_subset` → `identical`,
  5 `scaffold` up, 3 new. PDBbind: unchanged except `DOU` → `APC`.
- Deduplication: 932 activity hashes shared by 1,970 source molecules; 93 of these groups have
  different InChIKeys. 10 are tautomers that standard InChI keeps apart (case 16). 83 differ only
  in the stereo layer: the canonical tautomer moved a double bond and dropped its stereo (Z/E
  5-benzylidene thiohydantoins CHEMBL1956800/CHEMBL3623270, Z/E dehydroamino-acid amides,
  deuterated (R)/(S) bupropion). Resolved by the third step.

### Third step: the drawn form when the tautomer loses stereo (sample)

| | second step | third step |
| --- | ---: | ---: |
| `identical` | 3,603 | 3,597 |
| `processed_identical` | 209 | 211 |
| `stereo_subset` | 652 | 667 |
| `stereo_different` | 872 | 874 |
| `scaffold` | 78,393 | 78,433 |
| `tautomeric_stereo_only` | 11 | 13 |
| entry links | 71,281 | 71,281 |

- Activity merges: 839 hashes shared by 1,781 source molecules; 5 with different InChIKeys
  (was 93): 4 tautomers as in case 16, and BindingDB 704137/704138, an (R)/(S) cyclohexene where
  the tautomer rules shift the ring double bond (a known edge case).
- 13 `identical` and 1 `processed_identical` become `stereo_subset` (equal sets): ligands with
  stereo at a tautomeric bond, now hashed as drawn on one or both sides (case 18).
- Entry links 71,281 (`identical` 41,229, `processed_identical` 1,339, `stereo_subset` 6,348,
  `stereo_different` 3,819, `scaffold` 18,546); best links 37,228.
- `registry compare` agrees with `derived.molecule_links` on every pair.

### Full run with the third step

The full `linker` migrated (0015 → 0017) and rebuilt: `build structure` 2 min 41 s,
`build activity` 2 h 54 min (registration of 2,734,237 activity source molecules 2 h 19 min with
10 workers), `link molecules` 9.5 min, `link sequences` 28 min (new search, 86,435 × 23,115
sequences), `link targets` 16 s, `link entries` 26 min; 4 h 1 min in all. Target links unchanged
(552,436).

| molecules | before | after |
| --- | ---: | ---: |
| structure | 47,338 | 47,350 |
| ChEMBL | 1,921,215 | 1,920,741 |
| BindingDB | 789,910 | 790,069 |
| PDBbind | 12,520 | 12,522 |

Molecule links (ChEMBL / BindingDB / PDBbind):

| | before | after |
| --- | --- | --- |
| `identical` | 11,918 / 5,712 / 12,508 | 17,469 / 5,793 / 12,513 |
| `processed_identical` | 1,283 / 46 / 2 | 2,108 / 47 / 2 |
| `stereo_subset` | 12,723 / 1,577 / 43 | 5,416 / 1,545 / 39 |
| `stereo_different` | 5,134 / 1,325 / 1,052 | 6,523 / 1,332 / 1,058 |
| `scaffold` | 6,620,202 / 1,053,675 / 228,376 | 6,618,680 / 1,053,745 / 228,658 |

By (CCD code, source molecule), 46,219 of the 54,293 non-scaffold pairs keep their type. ChEMBL
`stereo_subset` pairs move to `identical` (5,432), `processed_identical` (777) and
`stereo_different` (1,549); 208 `stereo_different` become `stereo_subset`; 656 pairs are new
(367 `identical`) and 22 drop to `scaffold` or no link.

| entry links | all, before | after | best, before | after |
| --- | ---: | ---: | ---: | ---: |
| `identical` | 483,266 | 588,716 | 293,094 | 363,624 |
| `processed_identical` | 11,571 | 15,106 | 1,003 | 1,880 |
| `stereo_subset` | 198,670 | 89,013 | 112,574 | 27,639 |
| `stereo_different` | 35,485 | 41,181 | 7,165 | 6,215 |
| `scaffold` | 2,713,725 | 2,713,149 | 522,763 | 515,113 |

3,447,165 entry links; 914,471 best links for 99,184 ligand copies (ChEMBL 720,556, BindingDB
126,059, PDBbind 67,856). Merges by registration hash: structure 168 hashes for 344 CCD codes
(22 with different InChIKeys), activity 8,904 for 18,924 source molecules (455 with different
InChIKeys, mostly tautomers InChI keeps apart, case 16). 15 groups differ only in the stereo
layer; 14 are stereoisomers the canonical tautomer merged (case 19), fixed by the fourth step.

## 2026-12-10: the closest stereo form (D19 fourth step), public IDs (D20), UniProt (D21)

### Sample

The case-19 molecules were added through `sample_extras.toml` (`inchikey_blocks`) and the sample
rebuilt before and after the fourth step:

| sample | before | after |
| --- | ---: | ---: |
| molecules: structure / ChEMBL / BindingDB / PDBbind | 4,624 / 198,930 / 78,735 / 1,256 | 4,626 / 198,932 / 78,745 / 1,256 |
| merges with different InChIKeys: structure / activity | 2 / 17 | 0 / 5 |
| of them only the stereo layer differs | 15 | 1 (BindingDB 3158/3159, not an enantiomer pair) |
| non-scaffold (CCD code, source molecule) pairs | 5,474 | 5,474, none changes type |
| entry links | 71,281 | 71,281 |
| activity registration (10 workers) | 14 min 0 s | 18 min 3 s |

All 14 case-19 groups split. 27 source molecules got another `VASTMOL`: the 14 split-off ones;
5 open-chain aldoses (`GLO`, `XLS`, …) that the alphabetical tie-break had registered from the
other chain end; the H-phosphinates `BR3` and `PM4`; and 6 cis-4,5-diaryl-2-imidazolines, whose
(4R,5S) and (4S,5R) forms are one compound through the amidine tautomerism and now depend on the
drawing again. `PickCanonical(Enumerate(m))` instead of `Canonicalize` changed 45 unrelated
hashes in a trial build (`test_tie_break_keeps_rdkit_canonical_tautomer`).

UniProt accessions on the sample (SIFTS release of the download day, 1,052,437 rows):

| side | source | rows | `VASTTAR`s | accessions |
|---|---|---:|---:|---:|
| structure | SIFTS | 44,322 | 8,358 | 10,529 |
| activity | ChEMBL | 10,563 | 8,190 | 7,002 |
| activity | BindingDB | 4,377 | 3,883 | 2,924 |

17,971 `VASTTAR`s have an accession: 8,360 of 8,604 structure targets (97 %) and 13,353 of 13,369
activity targets. 235 have accessions from both sides; for 13 sequences the sides name different
accessions for the same protein (another strain, *M. tuberculosis* CDC1551 P9WJ61 vs H37Rv
P9WJ60; another gene product, SARS-CoV-2 pp1ab P0DTD1 vs pp1a P0DTC1). UniProt 2026_04: 16,600
accessions in about two minutes (16,404 current, 193 deleted, 2 secondary, 1 demerged).
ChEMBL's non-variant sequences equal UniProt's in 9,645 of 9,650 rows, BindingDB's in 3,256 of
4,377. 1FK9 against Q72547 shows R103K, R275K, R350K: a strain difference, not a mutation.

### PDBbind values on other complexes (full build)

Queries `pb_other_*` in `paper/analysis/validation.py`. Of 16,263 PDBbind activities 16,251 link
at all: 29,907 links to their own complex (several ligand copies); 7,520 activities also link
to other PDB entries (106,901 links, 16,169 entries, any level).

- At levels 1–4: 3,973 activities, 39,062 links (19,503 best links), 8,039 other PDB entries
  (37,679 `identical`, 38 `stereo_subset`, 1,345 `stereo_different`); plus 67,839 `scaffold`.
- Other entries per activity: 0 for 12,290, 1 for 1,920, 2–5 for 1,357, 6–20 for 500, 21–100
  for 179, 126 for 17 (PDBbind's benzamidine–trypsin complexes).
- 23,303 of the 39,062 links (60 %) are clean (level 1–3, ≥ 95 % identity, no site mutation,
  full site coverage), 11,168 have a binding-site mutation.
- 2,812 PDB entries are linked at levels 1–4 only through the PDBbind value of another complex:
  27 % of the 10,439 entries that only PDBbind links at levels 1–4.

### Full run

The full `linker` migrated (0017 → 0019) and rebuilt: `load pdb` (with SIFTS) 4 min,
`build structure` 3 min 39 s, `build activity` 3 h 53 min (registration 2 h 55 min, +26 %),
`link molecules` 14 min, `link sequences --reload-only` 2 min, `link targets` 22 s,
`link entries` 23.5 min, `download|load uniprot` 2 min; 4 h 43 min in all.

| full | 2026-12-09 (third step) | 2026-12-10 (fourth step) |
| --- | ---: | ---: |
| molecules: structure / ChEMBL / BindingDB / PDBbind | 47,350 / 1,920,741 / 790,069 / 12,522 | 47,352 / 1,920,744 / 790,080 / 12,522 |
| merges with different InChIKeys: structure / activity | 22 / 455 | 20 / 443 |
| of them only the stereo layer differs | 15 | 1 (BindingDB 3158/3159) |
| `stereo_subset` links, ChEMBL | 5,416 | 5,417 |
| `stereo_different` links, ChEMBL | 6,523 | 6,525 |
| other molecule links | | unchanged |
| entry links / best links | 3,447,165 / 914,471 | unchanged, every type |

Public IDs, first allocation (data release `2026.12`): 2,286,145 `VASTMOL`s (47,411 structure,
2,238,734 activity; molecules and parts), 80,346 `VASTTAR`s (63,144 structure targets; 27,846
activity targets share 24,253, of which 7,051 with a structure target), 12,443,225 `VASTACT`s.

UniProt accessions (SIFTS `2026/12/06`, 1,052,437 rows):

| side | source | rows | `VASTTAR`s | accessions | variants |
|---|---|---:|---:|---:|---:|
| structure | SIFTS | 217,016 | 60,894 | 40,021 | |
| activity | ChEMBL | 19,405 | 15,579 | 11,642 | 2,934 |
| activity | BindingDB | 6,289 | 5,562 | 3,950 | 0 |

78,100 `VASTTAR`s have an accession: 60,903 of 63,144 structure targets (96 %) and 24,111 of
24,253 activity targets; 951 from both sides. UniProt 2026_04: 47,454 accessions (47,139
current, 308 deleted, 5 secondary, 1 demerged P01562, 1 not found W5Q7Q6).

## 2026-12-11: chained HSPs (D3 amendment), `site_outside_match` (D4), exports (D22)

Overlap limit for chaining, on the full data: a limit of 10 residues linked 4 more pairs than
the best HSP alone, 30 linked 406, 50 linked 843, 75 linked 852 (A2a-BRIL 4EIY and 6OHR need 31).

Sample: 630 sequence pairs now link (GluA/kainate S1S2, Kit without its kinase insert, DDB1ΔBPB,
BACE1 isoforms, A2a-BRIL, PDBbind constructs); 4 no longer link (best HSP 90–92 % over 72–83 %,
the chain 88–90 % over 98–100 %). Linked pairs 28,179 → 28,805, entry links 71,281 → 77,082.

Full (`link sequences --reload-only`, `link targets`, `link entries`):

| | before | chained |
| --- | ---: | ---: |
| linked sequence pairs | 284,532 | 288,535 (4,049 new, 46 lost) |
| target links | 552,436 | 559,554 |
| entry links | 3,447,165 | 3,502,330 |
| entry links, levels 1–4, without PDBbind | 665,162 | 693,057 |
| entry links, levels 1–4, all sources | 734,016 | 763,202 |
| best links | 914,471 | 930,810 |

Examples: cases 22–25 in `docs/cases.md`. `site_outside_match` marks 1,531 links (572 ChEMBL, 11
BindingDB, 948 PDBbind).

Exports (`export`, about 4 minutes per variant), at revision 0021 (first run at 0019 in
parentheses):

| table | public | internal (with PDBbind) |
|---|---:|---:|
| `ligand_activities` | 3,363,861 (3,310,357) | 3,502,330 (3,447,165) |
| of these at levels 1–4 | 693,057 (665,162) | 763,202 (734,016) |
| high quality | 223,478 (215,817) | 276,626 (267,937) |
| best links | 862,175 (846,615) | 930,810 (914,471) |
| PDB entries | 35,116 (34,477) | 45,477 (45,207) |
| `pdb_chain_targets` | 2,354,445 (2,325,880) | 2,354,445 (2,325,880) |
| `molecules` | 148,041 (145,826) | 152,378 (150,259) |
| `molecule_sources` | 204,518 (201,685) | 222,602 (219,940) |
| `target_sequences` | 125,749 (125,182) | 130,008 (129,568) |
| `documents` | 32,358 (31,827) | 32,358 (31,827) |

The public variant is the internal one without its 138,469 PDBbind links (ChEMBL 2,847,652,
BindingDB 516,209); 353 MB (Parquet 128 MB, TSV.gz 242 MB), the internal one 366 MB.

## 2026-12-12: every PDB entry with a protein chain (D23)

| sample | before | after |
|---|---:|---:|
| PDB entries on the structure side | 14,204 | 38,818 (24,614 without a usable ligand) |
| `structure_chains` | 98,353 | 204,524 |
| `structure_sequences` | 16,563 | 44,978 (43,158 of ≥ 30 residues searched) |
| `structure_targets` | 8,604 | 27,545 (10,593 linked) |
| linked sequence pairs | 28,805 | 54,391 |
| `target_links` | 45,794 | 93,108 |
| structure entries / molecule links / entry links / best links | 15,080 / 83,794 / 77,082 / 40,358 | unchanged |

16,913 sample PDB entries have a link to a ChEMBL target, 9,298 of them without a usable ligand;
1,522 of the 5,085 linked ChEMBL targets are linked only through such entries. BLAST 5 min.

| full (PDB release 2026-11-26) | before | after |
|---|---:|---:|
| PDB entries on the structure side | 136,228 | 258,547 (122,319 without a usable ligand) |
| `structure_chains` | 595,961 | 1,181,368 |
| `structure_sequences` | 89,239 | 190,099 (178,835 of ≥ 30 residues searched) |
| `structure_targets` | 63,144 | 147,617 (62,862 linked; 84,163 new VASTTAR) |
| linked sequence pairs | 288,535 | 392,091 |
| `target_links` | 559,554 | 827,886 |
| structure entries / molecule links / entry links / best links | 200,048 / 7,954,931 / 3,502,330 / 930,810 | unchanged |

114,763 PDB entries have a link to a ChEMBL target, 40,085 of them without a usable ligand; 1,710
of the 12,610 linked ChEMBL targets are linked only through such entries. 81 min in all, BLAST
43 min (90 chunks, `data/blast/0f55433a197c`).

## 2026-12-14: dumps and exports of the D23 build

In `data/backups/` (not in git): the server dump `linker_2026.12_0022_2026-12-14/` (contains
PDBbind, private) and the shareable PDBbind-free plain SQL dump
`linker_public_2026.12_0022_2026-12-14/` (`explorer/deploy/export_shareable.sh`), each with its
D22 file export. `pdb_chain_targets` has 3,045,561 rows for 118,158 PDB entries, 41,200 of them
without a ligand; `ligand_activities` is unchanged (3,363,861 public, 3,502,330 internal).

## 2026-12-15: explorer load test (D24)

Workstation, one Streamlit process, the sample's public copy: 4 visitors cold 12.6 s to open,
22 s for a PDB entry; warm median 0.7 s. 20 very active visitors: median 1.5 s per step, 95th
percentile 13 s. Resident memory 520 → 773 MB, about 12 MB per session. Estimate for 1000 open
sessions: 8–10 replicas on a server with about 16 cores, 64 GB and 240 GB NVMe.

## 2026-12-15: similar molecules (D2 level 6) and ranking B (D4)

Branch `experimental`, migration 0023. The 2026-12-10 activity build (still with ChEMBL source
37: the rebuild without it was stopped) and the 2026-12-12 structure build; only `link molecules`
and `link entries` ran again. Floor 0.5, Morgan radius 2, 2048 bits, stereo-free canonical
tautomer.

Sample (`linker_sample`, still with source 37): 4,447 × 212,864 fingerprinted parts, 22,805 part
pairs ≥ 0.5 (search 54 s with 2 threads), 23,593 `similar` molecule links, 52,286 `similar`
entry links next to 77,082 at levels 1–5; `link molecules` 2 min, `link entries` 2.3 min.

| full | before | after |
| --- | ---: | ---: |
| molecule links (levels 1–5 unchanged) | 7,954,931 | 10,391,090 (2,436,159 `similar`) |
| part pairs with Tanimoto ≥ 0.5 | | 2,069,063 (45,508 × 2,059,826 parts) |
| ligand copies with a molecule link | 478,619 | 572,861 |
| entry links | 3,502,330 | 10,837,585 (7,335,255 `similar`) |
| best links (ligand copies) | 930,810 (99,913) | 577,417 (116,183) |
| best links ChEMBL / BindingDB / PDBbind | 735,050 / 127,125 / 68,635 | 441,322 / 64,657 / 71,438 |
| best links at levels 1–4 | unchanged | unchanged (e.g. 373,293 `identical`) |
| `linker` database | 31 GB | 39 GB (`entry_link_details` 8.1 GB) |

- `similar` entry links per Tanimoto band: 0.5: 4,411,192; 0.6: 2,055,430; 0.7: 699,297;
  0.8: 143,086; 0.9: 21,398; 1.0: 4,852 (868,633 at ≥ 0.7). Scaffold links now carry their
  coefficient too: 977,569 of 2,739,128 are below 0.5, 1,356 have none (a part RDKit cannot
  fingerprint).
- Best links fell although copies rose: ranking B breaks the ties among a scaffold copy's targets
  by the coefficient (ChEMBL scaffold best links 16.9 per copy before, 2.4 now). 16,270 more
  copies have a best link; for ChEMBL 15,375 copies have their best link at level 6.
- Times (10 workers): fingerprints 70 s, scaffold links with coefficients 6 min, Tanimoto search
  60 min (about 8.6 cores busy; the sample predicted 18 min), `link molecules` 70 min in all;
  `link entries` 47 min (binding sites 21 min, entry links 10 min, best links with `level_rank`
  for every link 15 min).
- Explorer: "best links only" under a level or Tanimoto filter by one grouped pass over
  (copy, source, level), 135 ms on the sample against 2.9 s for a correlated subquery.


## 2026-12-16: activity build without ChEMBL source 37 (D18)

Branch `experimental`, migration 0023, local `linker` only (the server and the 2026-12-15 dumps
still hold the build with source 37). New activity build (`build_info.chembl_excluded_sources =
37:BINDINGDB`) on the 2026-12-12 structure build, then every link step. The first attempt
(2026-12-15) stopped at 2 GB free disk while numbering the activities: the build keeps the old
and the new activity tables until it commits and needs about 30 GB of free space.

| full | with source 37 (2026-12-15) | without |
| --- | ---: | ---: |
| activity entries ChEMBL / BindingDB / PDBbind | 10,836,726 / 1,590,236 / 16,263 | 8,414,702 / 1,590,236 / 16,263 |
| activity molecules (fingerprinted parts) | (2,059,826) | 2,300,933 (2,051,770) |
| activity sequences compared | | 23,113 (BLAST searched again: `data/blast/b9d5e84eac02`) |
| molecule links | 10,391,090 | 9,841,040 |
| `identical` / `scaffold` / `similar` molecule links | 35,775 / 7,901,083 / 2,436,159 | 35,443 / 7,606,879 / 2,181,157 |
| part pairs with Tanimoto ≥ 0.5 | 2,069,063 | 2,066,725 |
| ligand copies with a molecule link | 572,861 | 572,861 |
| entry links | 10,837,585 | 7,961,525 (5,076,103 `similar`) |
| best links (ligand copies) | 577,417 (116,183) | 555,532 (116,177) |
| best links ChEMBL / BindingDB / PDBbind | 441,322 / 64,657 / 71,438 | 419,437 / 64,657 / 71,438 |
| `linker` database | 39 GB | 34 GB |

- The ChEMBL side lost exactly the 2,422,024 activities that D18 predicted from the 2026-12-14
  build; BindingDB and PDBbind are unchanged, and so are their best links.
- `similar` entry links per Tanimoto band: 0.5: 2,992,963; 0.6: 1,448,464; 0.7: 502,779;
  0.8: 109,000; 0.9: 18,378; 1.0: 4,519. 50,696 ligand copies have a ChEMBL or BindingDB link at
  levels 1–4.
- Times (10 workers): `build activity` 173 min, `link molecules` 69 min (Tanimoto search
  57 min), `link sequences` 46 min (blastp 42 min), `link targets` 40 s, `link entries` 59 min
  (binding sites 21 min, best links 30 min); 5 h 49 min in all.
