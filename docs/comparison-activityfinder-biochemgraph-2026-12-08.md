# Comparison with ActivityFinder and BioChemGraph, all three sources (2026-12-08)

The status report of 2026-12-03
([`status-report-2026-12-03.md`](status-report-2026-12-03.md) §4 and §5)
compared LinktotheVast's ChEMBL links with ActivityFinder and BioChemGraph.
This document repeats that comparison with all three activity sources:
ChEMBL 37, PDBbind v2020.R1 (D17) and BindingDB 202612 (D18). The old
comparison stays as it is.

Data:

- the `linker` database after the second BindingDB run of 2026-12-08, with
  BindingDB stereo read as absolute
  ([`bindingdb-integration-report-2026-12-08.md`](bindingdb-integration-report-2026-12-08.md));
- PDB release 2026-11-26;
- BioChemGraph's bioactivity report of 2026-11-29;
- ActivityFinder's numbers from the paper, as in the status report.

The script and its output are in `data/builds/comparison_2026-12-08/` (not in
git; see §5).

## 1. Summary

- **Over X-ray at specific levels, ActivityFinder's comparable subset, all
  three sources together reach 32,826 PDB entries.** ActivityFinder has
  20,197 and ChEMBL alone 20,646. So the dataset is 63 % larger than
  ActivityFinder's, mostly through PDBbind (+10,961 PDB entries). BindingDB
  alone adds 1,796 to ChEMBL.
- **Over all methods: 36,031 PDB entries, 20,925 CCD ligands, 25,528
  molecules and 151,444 activities at specific levels.** 12,622 PDB entries
  are reached only through PDBbind or BindingDB: 10,758 only via PDBbind,
  1,268 only via BindingDB, and 596 via both.
- **The high-quality core grows from 15,746 to 29,595 PDB entries.** With
  ChEMBL and BindingDB alone, which can be redistributed, it is 17,672.
- **BioChemGraph:** recovery in BioChemGraph's own units (triplets of ChEMBL
  IDs) is unchanged at 92.3 %. The new sources have no ChEMBL IDs. At the
  level of (PDB entry, ligand) pairs, the share of BioChemGraph's pairs we
  link rises from 94.5 % (ChEMBL) to **97.3 %**. Of the 1,669 BioChemGraph
  triplets ChEMBL misses, 902 now have a link at specific levels for their
  PDB entry and ligand, 800 of them through PDBbind.
- **What we add beyond BioChemGraph:** PDB entries with a high-quality link
  that are absent from BioChemGraph rise from 3,376 (ChEMBL) to 5,149 with
  BindingDB and to **15,521** with all three sources.

Overview (LinktotheVast at levels 1–4; BioChemGraph links by identical
InChIKey, so it corresponds to our upper levels; it has no quality grading):

| | ActivityFinder | BioChemGraph | ChEMBL | ChEMBL + BindingDB | All three |
| --- | --- | --- | --- | --- | --- |
| PDB entries, X-ray | 20,197 | 15,159 | 20,646 | 22,442 | **32,826** |
| CCD ligands, X-ray | 13,734 | 10,410 | 13,405 | 14,773 | **20,155** |
| PDB entries, all methods | – | 17,072 | 23,409 | 25,273 | **36,031** |
| CCD ligands, all methods | – | 10,939 | 14,163 | 15,551 | **20,925** |
| PDB entries, high quality | – | – | 15,746 | 17,672 | **29,595** |

(ActivityFinder is X-ray only. BioChemGraph's entries by method come from our
PDB release: 15,159 X-ray, 1,856 EM, 42 NMR, 15 other.)

The caveats are the same as on 2026-12-03 (different releases, ligands
counted as CCD definitions). Three are new:

- PDBbind's links are mostly its own value for exactly that complex (D17),
  and PDBbind may not be redistributed. Every number with PDBbind is
  therefore given next to one without it.
- About half of BindingDB's activities are also in ChEMBL, through ChEMBL's
  import of BindingDB's patent data (Q12). Activity counts are also given
  without these duplicates.
- Triplets are counted in other units than on 2026-12-03 (§2).

## 2. Units

ActivityFinder and BioChemGraph count ChEMBL molecule and target IDs, and the
comparison of 2026-12-03 did the same. PDBbind and BindingDB rows have
neither. So here:

- **molecule** = the standard InChIKey of the activity molecule;
- **target** = the PDB-side target the link goes through (`structure_target`,
  one per distinct set of chain sequences);
- **triplet** = (PDB entry, structure target, InChIKey);
- **quadruplet** = (PDB entry, CCD code, InChIKey, structure target).

The ChEMBL column below is recomputed in these units. Its entity counts
(PDB entries, ligands, molecules, ChEMBL targets, activities) equal those of
2026-12-03. Its triplets are fewer: 28,505 instead of 36,433 for X-ray at
levels 1–4. The reason is that one structure target can link to several
ChEMBL targets (families, complexes, variants), and the old units counted
each of them. ChEMBL target IDs and UniProt accessions are reported besides.
ChEMBL and BindingDB targets carry accessions, PDBbind's don't.

"High quality" is defined as in status report §3.6. PDBbind and BindingDB have
no assay confidence and no validity comment, so for them only the structural
criteria and a pChEMBL value apply.

## 3. ActivityFinder

### 3.1 X-ray, levels 1–4 (the comparable subset)

| | ActivityFinder | ChEMBL | ChEMBL + BindingDB | ChEMBL + PDBbind | All three |
| --- | --- | --- | --- | --- | --- |
| PDB entries | 20,197 | 20,646 | 22,442 | 31,607 | **32,826** (+63 %) |
| PDB ligands (CCD codes) | 13,734 | 13,405 | 14,773 | 19,171 | **20,155** (+47 %) |
| Molecules (ActivityFinder: ChEMBL molecules) | 17,829 | 16,103 | 18,040 | 22,699 | **24,234** (+36 %) |
| ChEMBL targets | 2,585 | 2,442 | 2,442 | 2,442 | 2,442 |
| UniProt accessions (ChEMBL, BindingDB) | | 1,997 | 2,182 | 1,997 | 2,182 |
| Structure targets | | 7,408 | 7,771 | 11,929 | 12,118 |
| Triplets (PDB, structure target, molecule) | 46,287 (ChEMBL units) | 28,505 | 31,625 | 41,259 | 43,744 |
| Activities | > 1 million data points | 104,185 | 116,824 | 120,331 | 132,970 |
| without Q12 duplicates | | | 113,203 | | 129,349 |

ActivityFinder's triplets are in ChEMBL units, and ours were 36,433 in those
units on 2026-12-03. The triplet counts can't be compared directly; the
entity counts can.

The new sources add structures more than chemistry or targets:

- PDBbind brings complexes whose ligands ChEMBL doesn't have (§3.3 of the
  PDBbind report);
- BindingDB brings 185 UniProt accessions that no linked ChEMBL target has;
- neither changes the ChEMBL target count, because they have no ChEMBL
  targets.

### 3.2 All methods

| | ActivityFinder | ChEMBL | ChEMBL + BindingDB | ChEMBL + PDBbind | All three |
| --- | --- | --- | --- | --- | --- |
| **Levels 1–4** | | | | | |
| PDB entries | 20,197 | 23,409 | 25,273 | 34,763 | **36,031** (+78 %) |
| CCD ligands | 13,734 | 14,163 | 15,551 | 19,920 | 20,925 |
| Molecules | 17,829 | 17,330 | 19,334 | 23,926 | 25,528 |
| UniProt accessions | | 2,503 | 2,707 | 2,503 | 2,707 |
| Structure targets | | 8,953 | 9,351 | 13,680 | 13,895 |
| Triplets | | 33,413 | 36,765 | 46,621 | 49,334 |
| Activities (with pChEMBL) | | 120,987 (71,355) | 135,202 (84,201) | 137,229 (87,359) | 151,444 (100,205) |
| without Q12 duplicates | | | 131,284 | | 147,526 |
| **High quality** | | | | | |
| PDB entries | | 15,746 | 17,672 | 28,393 | **29,595** |
| CCD ligands | | 10,798 | 12,156 | 17,679 | 18,574 |
| Molecules | | 12,228 | 13,888 | 19,741 | 20,939 |
| Triplets | | 19,230 | 21,873 | 32,975 | 34,881 |
| Activities | | 53,562 | 63,510 | 69,518 | 79,466 |
| **All levels incl. scaffold** | | | | | |
| PDB entries | | 32,206 | 34,260 | 43,733 | 45,142 |
| Activities | | 428,844 | 523,379 | 445,091 | 539,626 (489,558 without Q12 duplicates) |

By method (all three sources, levels 1–4; ChEMBL alone on 2026-12-03 in
brackets):

| Method | PDB entries | CCD ligands | Molecules | Triplets | Activities |
| --- | --- | --- | --- | --- | --- |
| X-ray | 32,826 (20,646) | 20,155 | 24,234 | 43,744 | 132,970 |
| EM | 2,998 (2,667) | 1,002 | 1,632 | 5,322 | 25,556 |
| NMR | 155 (66) | 119 | 153 | 198 | 1,549 |
| Multiple methods | 43 | 40 | 54 | 60 | 1,076 |
| Neutron | 9 | 9 | 10 | 10 | 896 |

PDBbind is mostly X-ray, and so is BindingDB's gain. The non-X-ray share
therefore drops a little, from 12 % to 9 % of the PDB entries.

### 3.3 What only the new sources reach (levels 1–4, all methods)

| | Only through PDBbind or BindingDB |
| --- | --- |
| PDB entries | 12,622 (10,758 only PDBbind, 1,268 only BindingDB, 596 both) |
| CCD ligands | 6,762 |
| Molecules (InChIKeys) | 8,198 |
| Structure targets | 4,942 |
| Triplets | 15,921 |

Per source alone, at levels 1–4:

| Source | PDB entries | CCD ligands | Molecules | Triplets | Activities |
| --- | --- | --- | --- | --- | --- |
| ChEMBL | 23,409 | 14,163 | 17,330 | 33,413 | 120,987 |
| PDBbind | 21,373 | 12,637 | 12,509 | 22,191 | 16,242 |
| BindingDB | 7,750 | 4,752 | 5,547 | 9,805 | 14,215 (10,297 without Q12 duplicates) |

### 3.4 What this means for the comparison

On 2026-12-03, ChEMBL alone was about as large as ActivityFinder over X-ray.
Over all methods it was larger in PDB entries (+16 %) and targets (+17 %).
With PDBbind and BindingDB, the dataset is clearly larger in structures and
ligands: +63 % PDB entries and +47 % CCD ligands over X-ray. The remaining
differences from status report §4.3 still hold:

- ActivityFinder's 80 % identity floor;
- its InChI connection-layer matches;
- its ligands built from coordinates;
- its reconciliation of SEQADV sequences.

ActivityFinder's activities can't be compared now either: it copies whole
assays.

## 4. BioChemGraph

### 4.1 Triplets in ChEMBL IDs (BioChemGraph's units)

BioChemGraph has 21,583 triplets (PDB entry, ChEMBL target, ChEMBL molecule)
in 17,072 PDB entries, with 17,679 (PDB entry, CCD ligand) pairs. We recover
**19,914 (92.3 %)**, unchanged from 2026-12-03, because ChEMBL's links didn't
change. PDBbind and BindingDB can't add to this number, because their rows
have no ChEMBL molecule or target ID.

### 4.2 (PDB entry, ligand) pairs

Measured in source-independent units, as the share of BioChemGraph's 17,679
(PDB entry, CCD ligand) pairs that have a link:

| Linked through | Any level | Levels 1–4 | High quality |
| --- | --- | --- | --- |
| ChEMBL | 16,710 (94.5 %) | 16,496 (93.3 %) | 12,517 (70.8 %) |
| ChEMBL + BindingDB | 16,722 (94.6 %) | 16,528 (93.5 %) | 12,672 (71.7 %) |
| ChEMBL + PDBbind | | | 14,141 (80.0 %) |
| **All three** | **17,199 (97.3 %)** | **17,106 (96.8 %)** | **14,225 (80.5 %)** |

489 pairs have a link only through the new sources.

### 4.3 The 1,669 triplets ChEMBL misses

On 2026-12-03, each BioChemGraph triplet ChEMBL doesn't recover was assigned
a reason (status report §5.2). Most of them were targets that don't link:
ligand-binding-domain constructs with less than 70 % coverage, and identity
below 90 %. With the new sources:

- for **931 of the 1,669**, the PDB entry and ligand have a link from PDBbind
  or BindingDB;
- for 902 of them at levels 1–4 and for 796 at high quality;
- by source at levels 1–4: PDBbind 800, BindingDB 106.

PDBbind's target is the entry's own chain set and BindingDB's the measured
construct, so the coverage problem of the ChEMBL target doesn't arise. The
link has another target than BioChemGraph's ChEMBL target, but it gives a
value for the same complex.

### 4.4 What we add

PDB entries and (PDB entry, ligand) pairs that BioChemGraph doesn't have:

| Linked through | Pairs absent from BioChemGraph, high quality | PDB entries absent from BioChemGraph, high quality | the same at levels 1–4 |
| --- | --- | --- | --- |
| ChEMBL | 3,871 | 3,376 | 7,423 |
| ChEMBL + BindingDB | 5,692 | 5,149 | 9,260 |
| ChEMBL + PDBbind | 15,224 | 14,402 | 18,193 |
| **All three** | **16,390** | **15,521** | **19,446** |

The 15,521 PDB entries by method (ChEMBL alone in brackets):

- X-ray: 14,729 (2,961);
- EM: 661 (391);
- NMR: 99 (19);
- multiple methods: 26 (3);
- neutron: 6 (2).

ChEMBL alone gave 3,376 entries with a high-quality link that BioChemGraph
lacks. BindingDB adds 1,773 more and remains redistributable. PDBbind adds
most, about 11,000 more, but it is PDBbind's own curation of those complexes,
and it may not be redistributed. For a public dataset, the column "ChEMBL +
BindingDB" is therefore the relevant one: 5,149 PDB entries beyond
BioChemGraph, and 12,672 of BioChemGraph's pairs at high quality.

## 5. How the numbers were made

- `data/builds/comparison_2026-12-08/compare.py <database>` →
  `compare_linker.json`, log `compare_linker.log`. It builds one row per
  entry link and marks high quality and the Q12 duplicates. It counts every
  subset for each source combination, loads BioChemGraph's simple report
  (`data/biochemgraph/2026-11-29/`), and compares triplets in ChEMBL IDs and
  (PDB entry, CCD code) pairs.
- `compare_linker_first.json`: the first run, without the "ChEMBL + BindingDB"
  combination. Otherwise it gives the same numbers.
- The script ran on the 1/10 sample (`compare_linker_sample.json`) first.
- ActivityFinder's numbers are from the paper (Ehmki, Gutermuth et al.,
  *J. Chem. Inf. Model.* 2026, 66, 1013–1034), as in the status report.
