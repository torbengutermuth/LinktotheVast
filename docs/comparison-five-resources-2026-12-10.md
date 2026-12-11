# ActivityFinder, BioChemGraph, BindingDB, PDBbind and LinktotheVast (2026-12-10)

This report compares five resources on the same links. The reference set is the triplets
behind the ActivityFinder publication.

> **Superseded numbers (2026-12-11).** This report describes the build before the D3
> amendment (chained HSPs). The manuscript now uses the rerun on the chained build
> (`data/builds/paper_2026-12-11/`, same scripts). The main changes:
>
> | | 2026-12-10 | 2026-12-11 |
> | --- | ---: | ---: |
> | BioChemGraph triplets recovered | 19,984 (92.6 %) | 20,851 (96.6 %) |
> | BioChemGraph misses, coverage < 70 % | 860 | 54 |
> | ActivityFinder triplets at levels 1–4 | 57.5 % | 61.8 % |
> | ActivityFinder misses, coverage < 70 % | 3,157 | 158 |
>
> The groups in §4.2 that chaining resolves are the S1S2 ligand-binding domains and the GPCR
> fusions. The remaining coverage misses are:
> - GPCRs with truncated termini (66–69 %);
> - GluK3 ligand-binding domains, whose HSPs overlap by 58 residues;
> - concanavalin A, a circular permutation.

The five resources:

- **ActivityFinder** (Ehmki, Gutermuth et al., *J. Chem. Inf. Model.* 2026, 66, 1013–1034).
  Its published links come from its ActivityDB dump.
- **BioChemGraph**: bioactivity report of 2026-11-29.
- **BindingDB**: its complex lists, release 202612.
- **PDBbind**: v2020.R1.
- **LinktotheVast**: the D19 build of 2026-12-10, which includes the case-19 fix, public IDs
  and UniProt data. The data release is `2026.12`.

The comparison asks two questions:

1. For each published ActivityFinder triplet, which resource has it?
2. Why does LinktotheVast miss the triplets that BioChemGraph finds?

It replaces the comparisons of 2026-12-03 ([`status-report-2026-12-03.md`](status-report-2026-12-03.md)
§4–5) and 2026-12-08
([`comparison-activityfinder-biochemgraph-2026-12-08.md`](comparison-activityfinder-biochemgraph-2026-12-08.md)).
Both of those compared ActivityFinder by its *published entity counts*, because its link list
was not available. The manuscript (`paper/main.tex`, section "Comparison with Other
Resources") uses the numbers given here.

Data:

- the `linker` database at migration 0019 (D19 with the fourth step, D20, D21);
- PDB release 2026-11-26, ChEMBL 37, PDBbind v2020.R1, BindingDB 202612;
- SIFTS 2026-12-06, UniProt 2026_04;
- ActivityFinder's ActivityDB dump of 2025-04-25: ChEMBL 35, the PDB mirror of that day, FDR
  record 10.25592/uhhfdm.18143, `activitydb_chembl35_pdbmirror_25042025-dump.sql`, MD5
  `c1eccc436792c7a98a602cd318928971`;
- BioChemGraph's `bioactivity_report_simple.tsv` and `bioactivity_report_full.tsv` of
  2026-11-29 (`data/biochemgraph/2026-11-29/`).

## 1. Summary

- **ActivityFinder's published links are 50,465 triplets** (PDB entry, ChEMBL molecule,
  ChEMBL target) in 20,197 PDB entries. They were reconstructed from the dump (§2). The paper's
  figure of 46,287 triplets could not be reproduced with any definition tried, but every other
  published count could be (51,330 quadruplets, 20,197 PDB entries, 13,734 PDB ligands,
  2,585 targets, 17,829 ChEMBL molecules).
- **LinktotheVast's ChEMBL links contain**:

  | | triplets | share |
  | --- | ---: | ---: |
  | at any molecule level | 31,164 | 61.8 % |
  | at levels 1–4 | 29,006 | 57.5 % |
  | at high quality | 15,115 | 30.0 % |

  - Counted as (PDB entry, ligand) pairs, with any activity source and any target,
    **46,008 (91.2 %) are linked at levels 1–4**, and 40,752 (80.8 %) without PDBbind.
  - Most of the gap is deliberate: ActivityFinder links proteins from 80 % identity and
    molecules on InChI connection layers. LinktotheVast does neither.
- **The other resources have fewer of ActivityFinder's triplets:**
  - BioChemGraph has 15,355 of them (30.4 %).
  - BindingDB lists 12,392 of the PDB entry–molecule pairs as complexes (24.6 %).
  - PDBbind has a value for 17,670 of the PDB entry–ligand pairs (35.0 %).
  - 3,016 triplets (6.0 %) are found by no other resource at any level.
- **LinktotheVast recovers 19,984 of BioChemGraph's 21,583 triplets (92.6 %).**
  - 1,495 of the 1,599 misses are targets that SIFTS maps to the same UniProt accession but
    whose BLAST alignment fails our rule. These are segment-joined ligand-binding domains,
    fusion proteins and constructs with deleted loops (§4.2).
  - The other 104 misses: ligands that touch no linked chain (33), BIRD ligands (29),
    molecules (19), excluded ligands (16), and components RCSB does not list as non-polymer
    instances (7).
- **18 of the 19 molecule misses have the same InChIKey on both sides but different
  registration hashes.** Over the whole dataset this concerns 39 of 35,944 molecule pairs with
  the same InChIKey. This is [case 20](cases.md) (cimetidine, `SD9`) and needs the owner's
  decision.
- **PDBbind as a self-test:** 16,242 of 16,263 PDBbind activities link to their own complex.
  All 21 misses are ligand codes that the PDB has since remediated.
- **BindingDB as a self-test:** of 3,353 reactant sets with a complex in both of BindingDB's
  lists, 3,263 (97.3 %) link to it. Most of the 90 misses are targets below our thresholds.

## 2. Reconstructing ActivityFinder's links

ActivityFinder's paper reports these counts:

- 51,330 "quadruplets" (PDB entry, PDB ligand, ChEMBL ligand, ChEMBL target);
- 20,197 PDB entries, 13,734 PDB ligands, 2,585 targets and 17,829 ChEMBL ligands;
- 46,287 triplets.

ActivityDB computes them in `mv_presence_union_counts`: the union of the Component and Variant
routes at ≥ 80 % identity, where the PDB chain that carries the ligand is the aligned chain
(`f_component_sequence_presence(80, false, 0.8, false, 0.8)` and
`f_variant_sequence_presence(...)` over `mv_pdb_ligand_assay_link`).

**The dump's functions do not reproduce the published counts.**

- Their `ROW_NUMBER()` is partitioned by (PDB sequence, ChEMBL sequence) and ordered by
  alignment columns only.
- So of all PDB entries, chains and ligands that share one sequence pair, a single arbitrary
  row survives.
- On the restored dump this gives 51,494 rows, 13,988 PDB entries and 22,445 quadruplets.

**Reconstruction** (`paper/analysis/activityfinder_triplets.sql`):

- take the best HSP per sequence pair first;
- rank it the way the functions do: identity, query coverage, hit coverage;
- keep every ligand–assay row on it.

This reproduces every published entity count exactly:

| | published | reconstructed |
| --- | ---: | ---: |
| PDB entries | 20,197 | 20,197 |
| targets | 2,585 | 2,585 |
| ChEMBL ligands | 17,829 | 17,829 |
| PDB ligands | 13,734 | 13,734 |
| quadruplets | 51,330 | 51,330 |
| triplets | 46,287 | **50,465** |

**The 46,287 triplets were not found with any definition tried** on the reconstructed set:

| definition | count |
| --- | ---: |
| (PDB, ChEMBL target, ChEMBL ligand), internal keys | 50,465 |
| the same in ChEMBL IDs, or with InChIKeys | 50,465 |
| (PDB, ChEMBL target, internal `tid`) | 50,465 |
| Component route only | 49,645 |
| identity ≥ 90 % | 43,597 |
| identity ≥ 95 % | 38,809 |
| without the connection-layer level | 41,106 |
| levels canonical SMILES and up | 38,516 |
| both coverages ≥ 0.8 | 50,463 |
| (PDB, PDB ligand, target) | 34,304 |
| (PDB, PDB ligand, ChEMBL ligand) | 36,203 |
| (PDB ligand, ChEMBL ligand, target) | 30,442 |

The comparison therefore uses the 50,465 triplets of the set that matches every other count.
Each triplet carries the PDB ligand codes and ActivityFinder's best ligand level. The levels
(`small_molecule_matching_confidence_level`) are:

| AF level | rule |
| --- | --- |
| a | InChIKey |
| b | canonical SMILES with stereo |
| c | canonical SMILES without stereo |
| d | InChI cut after the H layer |
| e | InChI cut after the connection layer |

The dump was restored into an isolated container (`af-postgres`, volume `af_pgdata`), never
into `linker`: it is foreign SQL. The extracted file is
`data/activityfinder/2025-04-25/af_quadruplets.tsv`, with 51,330 rows.

## 3. ActivityFinder's triplets

Script: `paper/analysis/compare_triplets.py` → `data/builds/paper_2026-12-10/compare_triplets_linker.json`.

A triplet counts as found by LinktotheVast's ChEMBL links when an entry link meets all of
these conditions:

- it comes from a ChEMBL activity whose molecule carries the ChEMBL ID;
- the target carries the ChEMBL target ID, variant targets included;
- it is in the PDB entry.

Molecules are deduplicated by registration hash, so every ChEMBL ID of a registered molecule
counts. The "pair" columns ask only whether the (PDB entry, ligand) pair is linked at all, by
any source and to any target. PDBbind and BindingDB rows have no ChEMBL IDs, so they cannot
match triplets.

### 3.1 Coverage, by ActivityFinder's ligand level

| AF level | triplets | LtV ChEMBL, any | LtV ChEMBL, 1–4 | LtV ChEMBL, HQ | LtV pair 1–4 | pair 1–4 without PDBbind | BCG triplet | BindingDB pair | PDBbind pair | no other resource |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| a InChIKey | 27,125 | 19,471 | 19,302 | 11,732 | 25,462 | 22,380 | 13,671 | 9,732 | 9,957 | 795 |
| b SMILES with stereo | 1,267 | 997 | 956 | 619 | 1,164 | 1,116 | 549 | 323 | 566 | 69 |
| c SMILES without stereo | 10,124 | 7,402 | 7,360 | 2,145 | 9,437 | 8,468 | 599 | 1,814 | 3,745 | 459 |
| d InChI + H layer | 2,590 | 1,279 | 13 | 7 | 2,247 | 1,764 | 3 | 1 | 1,141 | 256 |
| e InChI connection layer | 9,359 | 2,015 | 1,375 | 612 | 7,698 | 7,024 | 533 | 522 | 2,261 | 1,437 |
| **all** | **50,465** | **31,164** | **29,006** | **15,115** | **46,008** | **40,752** | **15,355** | **12,392** | **17,670** | **3,016** |

Notes on the levels:

- **Level d** almost never matches at our levels 1–4: 13 of 2,590.
  - Its molecules agree in the connection and H layers, so they differ in charge, stereo or
    isotopes.
  - Where LinktotheVast links them, it is as `scaffold` (1,266).
- **Level e** agrees only in the connection layer. Its molecules may also differ in hydrogen
  positions and bond orders.

By ActivityFinder's sequence identity:

| AF identity | triplets | LtV ChEMBL, 1–4 | LtV ChEMBL, HQ | LtV pair 1–4 |
| --- | ---: | ---: | ---: | ---: |
| 100 % | 30,919 | 21,138 | 12,613 | 28,664 |
| 95–100 % | 7,890 | 5,853 | 2,502 | 7,382 |
| 90–95 % | 4,788 | 2,015 | 0 | 4,259 |
| 80–90 % | 6,868 | 0 | 0 | 5,703 |

By route:

- the Component route alone: 47,231 triplets, of which 26,750 at levels 1–4;
- the Variant route: 3,234 triplets, of which 2,256 at levels 1–4.

### 3.2 ActivityFinder's level against ours

For every triplet, this table shows the best molecule link level of LinktotheVast's ChEMBL
links for that triplet ("none": no ChEMBL link of the triplet at all) next to ActivityFinder's
level:

| AF level | identical | processed_identical | stereo_subset | stereo_different | scaffold | none |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| a InChIKey | 17,239 | 1,034 | 920 | 109 | 169 | 7,654 |
| b SMILES with stereo | 523 | 24 | 395 | 14 | 41 | 270 |
| c SMILES without stereo | 674 | 52 | 2,815 | 3,819 | 42 | 2,722 |
| d InChI + H layer | 3 | – | 9 | 1 | 1,266 | 1,311 |
| e InChI connection | 736 | 66 | 322 | 251 | 640 | 7,344 |

What the table shows:

- **Same InChIKey, but not `identical`.** Of the triplets with the same InChIKey, 920 are
  `stereo_subset` and 109 `stereo_different`. The CCD definition and ChEMBL disagree on
  stereo that InChI does not see. Examples:
  - the phosphate phosphorus in nucleotides (ATP, NAD);
  - enhanced stereo (`AND`/`OR` groups) from ChEMBL's curated racemates.
- **Level e is sometimes `identical`.** 736 triplets at ActivityFinder's level e are
  `identical` for us. ActivityFinder builds its ligands from the coordinates. A plausible
  reason is that a ligand built this way differs from the CCD definition beyond the
  connection layer, but this was not checked case by case.

### 3.3 Why LinktotheVast's ChEMBL links miss 19,301 triplets

Each missed triplet is assigned to the first pipeline step that loses it:

| class | triplets | PDB entries | pair linked at levels 1–4 (any source, any target) |
| --- | ---: | ---: | ---: |
| target not linked | 10,388 | 3,809 | 8,547 |
| molecule not linked | 8,113 | 3,207 | 6,034 |
| molecule not on the activity side | 259 | 138 | 224 |
| ligand excluded | 216 | 33 | 0 |
| ligand touches no linked chain | 216 | 126 | 179 |
| no activity for the pair | 56 | 25 | 19 |
| target not on the activity side | 29 | 29 | 29 |
| not a non-polymer instance at RCSB | 18 | 5 | 0 |
| PDB entry not in our release | 6 | 3 | 0 |

**Target not linked (10,388).**

| best alignment | triplets | ChEMBL targets |
| --- | ---: | ---: |
| identity 80–90 % | 6,177 | 728 |
| identity ≥ 90 %, coverage < 70 % (or E-value) | 3,157 | 129 |
| identity 70–80 % | 552 | 97 |
| no stored alignment (< 70 % identity or < 50 % coverage) | 502 | 112 |

- **80–90 %: below D3's threshold, deliberately.** The orthologues and paralogues among the
  top targets:
  - KDM4E (84.5 %), vitamin D receptor (83.5 %), BRD3 (84.8 %);
  - tankyrase-1 (89.8 %), RXR-β/γ (87–88 %);
  - ADH1A, brain glycogen phosphorylase, COX-2, PNMT.
- **Coverage < 70 %: almost all ionotropic glutamate receptors.**
  - The ligand-binding-domain constructs (S1S2) join two discontinuous segments.
  - BLAST's best single HSP covers 52–61 % of them at 92–100 % identity.
  - Top targets:
    - AMPA (`CHEMBL2093871`, 285 triplets);
    - GluA1–4 (`CHEMBL4016`, `CHEMBL3753`, `CHEMBL3503`–`CHEMBL3505`, …, about 200 each);
    - kainate and NMDA receptors.
  - The adenosine A2A receptor (94.8 %, coverage 56.6 %) is the first GPCR among them.

**Molecule not linked (8,113).**

| AF level | triplets |
| --- | ---: |
| a InChIKey | 730 |
| b SMILES with stereo | 32 |
| c SMILES without stereo | 348 |
| d InChI + H layer | 671 |
| e InChI connection layer | 6,332 |

7,003 of them (levels d and e) depend on InChI layers that ignore stereo, charge and bond
orders. LinktotheVast does not use these, deliberately.

The 730 at the InChIKey level, compared with the CCD component (`af_molecule_not_linked_vs_ccd`):

- **619: ActivityFinder's ligand is another molecule than the CCD component it is named after.**
  - ActivityFinder builds its ligands from the coordinates, so a ligand can span several
    residues (peptidic inhibitors) or a covalent adduct.
  - Its InChIKey is then that of the assembly, which matches the ChEMBL compound.
  - The CCD component is a fragment.
  - Examples: `1A5G:00L`, `1BSJ:MLN`, `1ZE8:HGB`, `2XCG:XCG`, `3C31:KAI` and the BE7 series
    (`1Z9Y`, `1ZFK`, …).
  - LinktotheVast links one CCD component per ligand copy, so these are out of reach without
    coordinates (decision: no PDB coordinate files).
- **66: ActivityFinder's ligand is the CCD component, and we still have no link.**
  - They include the same-InChIKey cases of §5 (`DP9`, `DP2`, `D7P`, `2QG`, `5JL`, `XZB`,
    `H1B`, `WXL`, `6H5`, `GXU`).
  - They also include bisphosphonates such as `ZOL` (`1ZW5`, `2F8C`, `3N45`, …) and `152`,
    which are not among the same-InChIKey pairs. These were not examined individually.
- **45: same skeleton, other stereo or protonation.** Examples: `JQ1` (`3MXF`, `3ONI`, …),
  `OLA`, `43A`, `N1Z`.

**Smaller classes.**

- **Ligand excluded (216):** bicarbonate (`BCT`), malonate (`MLA`) and oxalate (`OXD`). These
  are counter-ions or unwanted parts (D12), mostly in carbonic anhydrase.
- **Ligand touches no linked chain (216).** The ligand's RCSB neighbours are only chains that
  are not linked to the target. Examples:
  - ritonavir (`RIT`, `4EYR`) and saquinavir (`ROC`, `3EKQ`, `1C6Z`, `5KR2`) with HIV-1
    protease;
  - staurosporine (`STU`) in `4QFR`/`5T5T`.
- **Molecule not on the activity side (259)** and **no activity for the pair (56).** The
  ChEMBL compound, or an activity of it on the target, is not in our ChEMBL 37 activity
  build. Examples: `5Y2R:CO2`, `1HUG:AUC`, `3ERD:DES`, `6DK1:GM4`.
- **Not a non-polymer instance (18):** RCSB does not list the component as a non-polymer
  instance of the entry, for example `GLU` (14).
- **PDB entry not in our release (6).**

**For 15,032 of the 19,301 missed triplets (77.9 %), LinktotheVast links the (PDB entry,
ligand) pair at levels 1–4 in another way:**

- 10,333 through PDBbind;
- 4,554 through BindingDB;
- 9,746 through another ChEMBL target.

12,710 of them are high quality.

### 3.4 What LinktotheVast has beyond ActivityFinder

Over X-ray structures at levels 1–4, LinktotheVast's ChEMBL links have 37,277 triplets:

- 8,306 of them are not ActivityFinder triplets;
- 2,887 of those are high quality;
- they lie in 5,394 PDB entries;
- 3,505 of those PDB entries have no ActivityFinder link at all;
- only 707 of these were released after ActivityFinder's PDB mirror (2025-04-25).

Why ActivityFinder lacks the other entries was not examined.

Entity counts, X-ray, levels 1–4 (`compare_sources.py`):

| | ActivityFinder | ChEMBL | +BindingDB | +PDBbind | all three |
| --- | ---: | ---: | ---: | ---: | ---: |
| PDB entries | 20,197 | 21,097 | 22,890 | 31,746 | 32,956 |
| CCD ligands | 13,734 | 13,681 | 15,038 | 19,276 | 20,248 |
| molecules | 17,829 | 16,435 | 18,368 | 22,899 | 24,430 |
| structure targets | – | 7,510 | 7,874 | 11,974 | 12,163 |
| activities | – | 105,497 | 118,257 | 121,647 | 134,407 |

ActivityFinder's 17,829 molecules are ChEMBL ligands. The LinktotheVast columns count
registered molecules of all sources.

## 4. BioChemGraph

BioChemGraph links a PDB chain and its CCD ligand to a ChEMBL target and molecule under two
conditions: the InChIKeys are identical, and SIFTS maps the chain to the target's UniProt
accession.

Its simple report has:

- 21,583 triplets (PDB entry, ChEMBL target, ChEMBL molecule);
- 17,072 PDB entries;
- 17,679 (PDB entry, ligand) pairs;
- 10,939 ligands and 1,959 targets.

15,355 of its triplets are also ActivityFinder triplets, and 14,242 of those are found by
LinktotheVast too. For comparison, ActivityFinder's paper reports 19,333 BioChemGraph triplets
of an earlier release, an overlap of 14,771, and 4,562 triplets unique to BioChemGraph.

### 4.1 Coverage

| | triplets | share |
| --- | ---: | ---: |
| LtV ChEMBL, any level | 19,984 | 92.6 % |
| LtV ChEMBL, levels 1–4 | 19,971 | 92.5 % |
| LtV ChEMBL, high quality | 12,710 | 58.9 % |
| ActivityFinder | 15,355 | 71.1 % |
| BindingDB complex list (triplet) | 8,577 | 39.7 % |

Over the (PDB entry, ligand) pairs, LinktotheVast links at levels 1–4:

- 16,762 of 17,679 (94.8 %) with ChEMBL;
- 17,204 (97.3 %) with all three sources.

Of the 1,599 missed triplets, 874 have a link at levels 1–4 for their pair through a source
other than ChEMBL (778 through PDBbind), and 769 at high quality.

### 4.2 Why BioChemGraph finds triplets that LinktotheVast misses

| first failing step | triplets | PDB entries |
| --- | ---: | ---: |
| target: identity ≥ 90 %, coverage < 70 % | 860 | |
| target: identity 80–90 % | 386 | |
| target: identity 70–80 % | 88 | |
| target: no alignment with ≥ 70 % identity and ≥ 50 % coverage | 161 | |
| *target, total* | *1,495* | *831* |
| ligand touches no linked chain | 33 | 11 |
| BIRD or cluster ligand | 29 | 28 |
| molecule not linked | 19 | 19 |
| ligand excluded as unwanted | 16 | 16 |
| not a non-polymer instance at RCSB | 7 | 7 |
| **total** | **1,599** | |

By method, 1,276 of the target misses are X-ray structures and 212 cryo-EM.

**Targets (1,495).** SIFTS maps the chain to the same UniProt accession, but the sequences
fail our alignment rule (D3: ≥ 90 % identity over ≥ 70 % of the shorter sequence in one HSP).
Three kinds of construct dominate.

1. **Ligand-binding domains assembled from two segments (coverage).**
   - Ionotropic glutamate receptors:
     - AMPA (`CHEMBL2093871` 102, `CHEMBL3503` 92, `CHEMBL2096669` 88);
     - NMDA (`CHEMBL1907608` 62, `CHEMBL2096680` 43, `CHEMBL330`, …);
     - kainate.
   - The S1S2 constructs join two pieces of the extracellular domain by a Gly-Thr linker.
   - BLAST aligns them at up to 100 % identity, but the best single HSP covers only 51–58 % of
     the construct.
   - Example: `5VII`, glycine with five NMDA receptor targets.
2. **GPCR fusions (coverage).** The adenosine A2A (`CHEMBL251`, 62 triplets, 97.6 %
   identity, 59.0 % coverage) and β2-adrenergic receptors (`CHEMBL210`, 22 triplets, 97.4 %,
   56.2 %) were crystallized with T4 lysozyme or BRIL inserted into a loop.
   - Other GPCRs fail the same way, at 96–100 % identity over 51–68 % coverage:
     - orexin 1 and 2;
     - melatonin;
     - substance-P;
     - 5-HT2A (`7WC4` with serotonin);
     - muscarinic M2.
   - Their constructs were not checked one by one.
   - The α7 nicotinic receptor fails just below the threshold (99.1 %, 69.9 %).
3. **Constructs with deleted or replaced segments (identity 70–90 %).** The gaps lower the
   identity of the single alignment:
   - VEGFR2 (`CHEMBL279`, 87.0 %) and CSF1R (`CHEMBL1844`, 87.8 %) kinase domains without
     their kinase insert;
   - Bcl-2 (`CHEMBL4860`, 73.4 %) and Bcl-xL (`CHEMBL4625`, 80.9 %) with their long loop
     replaced;
   - the vitamin D receptor ligand-binding domain without its insertion region (`CHEMBL1977`,
     `CHEMBL3150`, 83–85 %).

   Other targets in this range were not examined: GABA-A receptor subtypes (85–89 %),
   endoplasmin (84.8 %), p300, CB1.
4. **Fusions with a large partner (no alignment).** Mcl-1 (`CHEMBL4361`, 18 triplets) was
   crystallized as a fusion with maltose-binding protein, 518 residues in all. The Mcl-1 part
   covers less than half of the full-length protein, which is the shorter of the two
   sequences.

In all four groups an accession-based mapping judges better than our coverage rule. Our rule
takes the best single HSP, which is too strict for constructs. Merging HSPs that align
consecutive parts of the same sequence would recover groups 1, 2 and 4. That would be a change
to D3 and needs the owner's decision (§7).

**Ligand touches no linked chain (33).** Most are cryo-EM structures:

- GABA (`ABU`) in the GABA-A receptor structures `9QJX`, `9QJY` and `9TPQ`, where the GABA
  sites lie between subunits whose chains are not linked;
- staurosporine in `6C9F` and `6C9J`.

**BIRD or cluster ligands (29):** `PRD_900027`, `PRD_900006` and other multi-component
ligands, and `CLC_*` clusters. LinktotheVast links CCD components only.

**Molecules (19).**

- 18 have the same standard InChIKey on both sides but different registration hashes (§5).
- The nineteenth (`2AYP:43A`) differs in the stereo layer.
- Examples:
  - `9R10:SD9`, cimetidine;
  - `4O12:2QG`;
  - `4UIV:XZB`, `4UIW:H1B`;
  - `3ZYX:MBT`;
  - `1ZZQ`/`1ZZR`/`1P6N`/`1ZZT:DP9`;
  - `4N1Z:N1Z`, `5E3D:5JL`, `8SX4:WXL`, `5J6D:6H5`.

**Excluded as unwanted (16):** azide (`AZI`), the detergent `C8E`, free cysteine (`CYS`) and
oxalate (`OXD`).

**Not a non-polymer instance (7):** `GLC` (`1P29`, `1P2B`, `1P2G`), `RNQ` (`1KJL`, `1A3K`)
and `CGS` (`1EUB`, `1BM6`). RCSB does not list these as non-polymer instances of the entry.

### 4.3 What the shared triplets say

Of the 19,984 shared triplets:

- **Clean: 18,827 (94.2 %),** meaning level 1–3, ≥ 95 % identity and no site mutation.
- **769 carry a binding-site mutation in every link,** although the UniProt accession matches.
  These are engineered or natural variants of:
  - carbonic anhydrase 2;
  - SARS-CoV-2 main protease;
  - STING;
  - EGFR.
- **376 are below 95 % identity.**
- **1,311 are not `identical` at our level although the InChIKey matches:**
  - 1,267 `stereo_subset`, mostly nucleotides and cofactors (ATP, ADP, NAD, NADP).
    - Their CCD definition assigns a configuration to the phosphate phosphorus atoms.
    - InChI ignores it, and ChEMBL leaves it undefined.
    - Examples: `5FWM:ATP`, `3K5E:ADP`, `8U7Q:NAD`.
  - 31 `stereo_different`. Examples: the A1A* series in `7GZ*`/`7H*`, `2OC2:RX3`.
  - 13 `scaffold`, for example `4UPR:7LN` and `3WD4:A1L`.

LinktotheVast's ChEMBL links have high-quality links beyond BioChemGraph:

| sources | (PDB entry, ligand) pairs not in BioChemGraph | PDB entries BioChemGraph lacks |
| --- | ---: | ---: |
| ChEMBL | 4,002 | 3,504 |
| ChEMBL + BindingDB | 5,853 | 5,304 |
| all three | 16,380 | 15,506 |

## 5. Same InChIKey, not linked (case 20)

[`cases.md`](cases.md) case 20 has the details and the options.

Over the whole build, 35,944 pairs of a structure molecule and an activity molecule share
their standard InChIKey. 39 of them are linked only as `scaffold` (7) or not at all (32):

| source | pairs | identical | levels 2–4 | scaffold only | not linked |
| --- | ---: | ---: | ---: | ---: | ---: |
| ChEMBL | 17,598 | 17,363 | 211 | 3 | 21 |
| BindingDB | 5,819 | 5,747 | 60 | 4 | 8 |
| PDBbind | 12,527 | 12,512 | 12 | 0 | 3 |

The causes are the four of case 20:

- **E/Z drawn on an amidine or guanidine C=N on one side only.** The double-bond stereo
  blocks the tautomer, so the skeletons differ. Examples: cimetidine `SD9`, `VCL`, `2QG`,
  `H1B`, `XZB`, `DP2`, `DP9`, `D7P`, `6H5`, `7LN`.
- **A charge on another atom of a delocalized cation, or a charge-separated group.**
  Examples: imidazolium bisphosphonates `BH3`, `BH5`, `BH8`, `N1Z`; methylene blue `MBT`;
  `[S+][O-]` in `7L5`; `[P+][O-]` in `GCP`.
- **Thiophosphate P=S against P(=O)SH:** `SP1`, `ZEV`, `GS`.
- **Thione against thiol, probably at the tautomer limit of 100:** `5JL`.

InChI's normal form covers all four, and RDKit's standardization does not.

## 6. PDBbind and BindingDB

Script: `paper/analysis/validation.py` → `data/builds/paper_2026-12-10/validation_linker.json`.

### 6.1 PDBbind

**Self-test.** Each PDBbind activity names its own complex, so it should link to that ligand
copy.

| | activities |
| --- | ---: |
| PDBbind activities | 16,263 |
| linked to their own complex | 16,242 (99.9 %) |
| as `identical` | 16,231 |
| as `stereo_subset` / `stereo_different` / `scaffold` | 2 / 5 / 4 |
| at 100 % identity | 16,233 |
| with a binding-site mutation | 0 |
| a best link | 16,189 |

All 21 misses are ligand codes that no longer occur in the entry: the PDB has remediated them
since PDBbind v2020. Examples: `1N7M:NMP`, `2FRD:NAD`, `2ZG3:SIA`, `3RME:RME`, `5GWY:PRD`,
`6F34:ALA`. Every PDBbind ligand still in its entry is found.

**How much of PDBbind ChEMBL finds.** 16,226 PDBbind complexes have a structure entry in our
release:

| ChEMBL links the PDBbind ligand copy | complexes | share |
| --- | ---: | ---: |
| at any level | 9,120 | 56.2 % |
| at levels 1–4 | 7,996 | 49.3 % |
| at high quality | 6,246 | 38.5 % |

By best level:

| level | complexes |
| --- | ---: |
| `identical` | 6,942 |
| `processed_identical` | 137 |
| `stereo_subset` | 786 |
| `stereo_different` | 131 |
| `scaffold` | 1,124 |

8,230 complexes are not found at levels 1–4:

| reason | complexes |
| --- | ---: |
| the ligand is not in ChEMBL at all | 4,385 |
| ChEMBL has the same InChIKey, but no activity on a linked target | 3,382 |
| ChEMBL has another stereo, charge or isotope form (same connectivity block) | 463 |

**Values.** From `pdbbind_chembl_values.py`; the method is in
[`pdbbind-chembl-value-agreement-2026-12-07.md`](pdbbind-chembl-value-agreement-2026-12-07.md).

- 5,784 complexes have a value for the same endpoint in both resources.
  - ChEMBL's value equals PDBbind's in nM for 4,594 (79 %).
  - It agrees within the reported precision for 4,841 (84 %).
- 16,111 PDBbind activities can be assigned a paper through the primary citation of the
  reference entry, and 6,785 of these (42 %) are ChEMBL documents.
- Of the 1,190 disagreeing complexes:
  - 736 have ChEMBL values from other papers only;
  - 195 have the paper in ChEMBL but no identical-molecule activity linked to the complex;
  - 183 have different numbers from the same paper, 22 of them off by a factor of 1000.

**Links to other complexes** (`validation.py`, `pb_other_*`; details in `todo.md` item 5):

- 3,973 PDBbind activities (24 %) also link at levels 1–4 to other PDB entries: 39,062 links
  in 8,039 entries.
- 60 % of these links are clean, and 29 % have a binding-site mutation.
- They reach 8,200 complexes, 2,696 of which have a PDBbind value of their own. 3,111 (in
  3,059 entries) have neither their own value nor a ChEMBL or BindingDB link.
- 2,812 of the 10,439 PDB entries that only PDBbind links at levels 1–4 (27 %) owe their link
  to the value of another complex.

**Gain.** PDBbind adds 11,376 PDB entries at any level (+35 %) and 12,344 at high quality
(+77 %) to ChEMBL.

### 6.2 BindingDB

**Self-test.** BindingDB lists, per reactant set, the PDB entries that contain the ligand and
those of the target chains. An entry in both lists is a complex.

| | reactant sets |
| --- | ---: |
| with a ligand PDB list | 19,457 |
| with a complex (entry in both lists) | 3,353 |
| linked to that complex | 3,263 (97.3 %) |
| as `identical` | 3,154 |
| at levels 1–4 | 3,263 |

The 90 misses:

| molecule linked | target linked | reactant sets |
| --- | --- | ---: |
| yes | no | 76 |
| yes | yes, but no entry link in the complex | 12 |
| no | yes | 2 |

Most misses are targets that BindingDB accepts (from 85 % identity) but that fall below our
sequence rule.

**Why so few BindingDB activities link.** 94,602 of 1,590,236 BindingDB activities (5.9 %)
link to any structure. For ChEMBL the share is 429,701 of 10,836,726 (4.0 %), and for PDBbind
16,251 of 16,263.

| status | activities | share | molecules |
| --- | ---: | ---: | ---: |
| molecule not in the PDB, target linked | 1,235,826 | 77.7 % | 646,421 |
| neither molecule nor target linked | 135,617 | 8.5 % | 89,975 |
| target not linked, molecule linked | 21,483 | 1.4 % | 12,148 |
| both linked, never together in contact | 102,708 | 6.5 % | 48,270 |
| linked at scaffold level only | 80,258 | 5.0 % | 48,681 |
| linked at levels 1–4 | 14,344 | 0.9 % | 5,616 |

- Of 790,080 BindingDB molecules, 94,506 (12.0 %) have any molecule link, and only 8,105
  (1.0 %) a link at levels 1–4.
- The data are dominated by patents. By curation source:

  | source | activities |
  | --- | ---: |
  | US patents | 1,351,635 |
  | WIPO | 9,318 |
  | PubChem | 102,523 |
  | curated from the literature by BindingDB | 95,302 |
  | PDSP Ki | 27,538 |
  | D3R | 3,001 |
  | CSAR | 818 |
  | Taylor Research Group, UCSD | 101 |

  Patents (US and WIPO) make up 86 % of the activities.

**Gain and overlap.**

- BindingDB adds 1,407 PDB entries to ChEMBL and PDBbind at any level (+3.2 %), and 1,194 at
  high quality (+4.2 %).
- It brings 203 UniProt accessions that no linked ChEMBL target has.
- 875,240 of its activities (55 %) are patent rows that ChEMBL also imported (Q12;
  [`bindingdb-integration-report-2026-12-08.md`](bindingdb-integration-report-2026-12-08.md)).
  At levels 1–4, 14,344 BindingDB activities are linked, and 10,412 without these duplicates.

## 7. Open points for the owner

1. **Coverage rule for constructs (D3).** Merging HSPs that align consecutive, non-overlapping
   parts of the same pair would recover:
   - most of the 860 BioChemGraph and 3,157 ActivityFinder coverage misses (S1S2 domains,
     GPCR fusions);
   - the MBP–Mcl-1 fusions.

   `sequences/merge.py` already merges several compared sequence pairs per target. Merging
   HSPs within one pair would be new.
2. **Same-InChIKey pairs (case 20).** Three options:
   - drop the stereo of C=N in tautomeric systems before the enumeration;
   - add charge-normalization rules;
   - add a fallback level `same_inchikey`.

   Or accept the 39 pairs as a documented limitation.
3. **ActivityFinder's 46,287.** If the authors can name their triplet definition, §2 can be
   closed.

## 8. Reproducing

```bash
# ActivityFinder (isolated container, never linker):
docker run -d --name af-postgres -e POSTGRES_USER=af -e POSTGRES_DB=activitydb \
  -e POSTGRES_HOST_AUTH_METHOD=trust -v af_pgdata:/var/lib/postgresql \
  -v "$PWD/data/activityfinder/2025-04-25:/dump:ro" postgres:18
docker exec af-postgres psql -U af -d activitydb -f /dump/activitydb_chembl35_pdbmirror_25042025-dump.sql
docker exec -i af-postgres psql -U af -d activitydb < paper/analysis/activityfinder_triplets.sql
docker cp af-postgres:/tmp/af_quadruplets.tsv data/activityfinder/2025-04-25/

# LinktotheVast side (read-only; session temp tables only):
uv run python paper/analysis/run_numbers.py linker
uv run python paper/analysis/compare_sources.py linker
uv run python paper/analysis/compare_triplets.py linker
uv run python paper/analysis/validation.py linker
uv run --with matplotlib python paper/analysis/venn_five.py linker   # §9
uv run python paper/make_numbers.py          # -> paper/numbers.tex
```

The outputs live in `data/builds/paper_2026-12-10/`, which is not in git: they contain PDBbind
rows.

## 9. All five resources in one diagram

Script: `paper/analysis/venn_five.py`. It writes:

- the figure `paper/figures/venn_five.pdf` and `.png` (Figure 2 of the manuscript, section
  "Summary of the Comparison", with the `vn*` macros of `make_numbers.py`);
- `data/builds/paper_2026-12-10/venn_five_linker.json` and `.tsv`: the counts of all 31
  regions, the figure's table view.

**The unit is the complex, a (PDB entry, ligand code) pair.** The five resources have no
common triplet:

- PDBbind and BindingDB rows carry no ChEMBL target;
- BioChemGraph's targets are UniProt accessions;
- in our common units, a structure target is a function of the PDB entry, so a triplet
  (PDB entry, structure target, molecule) is a pair anyway.

Each set:

| resource | complexes | definition |
| --- | ---: | --- |
| ActivityFinder | 21,578 | PDB entry and HET code of its published links (§2) |
| BioChemGraph | 17,679 | `PDB` and `LIG` of the simple report |
| BindingDB | 6,604 | PDB entry in both of a reactant set's lists (ligand and target chain), with its ligand HET ID; all curations, ChEMBL imports included |
| PDBbind | 16,470 | PDB entry and ligand code of each index line |
| LinktotheVast | 38,315 | entry links at levels 1–4, all three sources, all methods, including PDBbind values linked to other complexes (§6.1) |

The union is 40,791 complexes.

The PDBbind set holds only the complexes PDBbind curated. LinktotheVast's set also holds the
other complexes its PDBbind values link to (owner's decision, 2026-12-10: they are part of
LinktotheVast). Without them, LinktotheVast would have 35,176 complexes, 3,932 of them only
in LinktotheVast.

**BindingDB's ligand list alone is not a complex list.** It names any PDB entry that contains
the ligand:

- 59,787 (PDB entry, ligand) pairs;
- only 6,604 of them are entries in the target chain list too;
- 23,093 have a ligand code that is not a ligand of the entry in our build at all.

The diagram therefore uses the stricter definition, which is also the one of §6.2. Table 7 of
the paper (§3.1, "BindingDB complex list") uses the ligand list with a molecule and accession
match.

| resource | complexes | also in LinktotheVast | only in this resource |
| --- | ---: | ---: | ---: |
| ActivityFinder | 21,578 | 19,718 (91.4 %) | 1,553 |
| BioChemGraph | 17,679 | 17,204 (97.3 %) | 187 |
| BindingDB | 6,604 | 6,329 (95.8 %) | 140 |
| PDBbind | 16,470 | 16,206 (98.4 %) | 259 |
| LinktotheVast | 38,315 | – | 6,700 |

- 1,913 complexes are in all five.
- The five regions with PDBbind but without LinktotheVast are empty: PDBbind is an activity
  source of LinktotheVast, and 99.9 % of its activities link to their own complex (§6.1).
- LinktotheVast contains PDBbind's and BindingDB's own links. Its overlap with these two is
  therefore partly by construction. §6 measures the independent recovery (ChEMBL links of
  PDBbind complexes).

