# PDBbind integration report, 2026-12-03

What adding PDBbind v2020.R1 as a second activity source (decision D17) does to
the linked dataset. The comparison is against the first full run of the same
day ([`status-report-2026-12-03.md`](status-report-2026-12-03.md)): same PDB
release (2026-11-26), same ChEMBL 37, same structure build. Only the activity
side was rebuilt, with PDBbind, and all link steps were run again.

Data: `data/pdbbind/2020/index.tar.gz` (PDBbind+ "v2020.R1" index package,
updated 2025-08-04). The scripts and raw output are in
`data/builds/pdbbind_report_2026-12-03/` (not in git); the baseline is the
table `public.baseline_entry_links`, a snapshot of `derived.entry_link_details`
taken before the run (unlogged scratch table, found empty and dropped on 2026-12-10).

## 1. Summary

- **ChEMBL's links are unchanged.** All 2,794,696 ChEMBL entry links are still
  there, link for link, at the same molecule level.
- **PDBbind adds structures, not activities.** It brings 16,263 activities
  (+3.8 % of the linked activities) but links them to **11,527 PDB entries
  that had no link before (+36 %)**:

  | Subset | PDB entries before | after | gain |
  | --- | --- | --- | --- |
  | All links | 32,206 | 43,733 | +11,527 (+36 %) |
  | Specific levels (1–4) | 23,409 | 34,763 | +11,354 (+49 %) |
  | High quality (§3.6 of the status report) | 15,746 | 28,393 | +12,647 (+80 %) |

- **The pipeline reproduces PDBbind.** 16,237 of the 16,263 PDBbind activities
  (99.8 %) link to their own complex, 16,221 of them as `identical` and at
  100 % identity, none with a binding-site mutation. The 26 misses are explained:
  21 ligand codes that are no longer in the entry and 5 molecules that don't
  link.
- **ChEMBL recovers about half of PDBbind** (the validation of D9): of the
  16,226 PDBbind complexes with a structure entry, 7,793 (48 %) have a ChEMBL
  link at specific levels and 6,057 (37 %) a high-quality one. The rest is
  mostly chemistry that ChEMBL doesn't have: 4,378 ligands aren't in ChEMBL at
  all.
- **Where both have the complex, they mostly have the same number.** For 4,729
  of 6,108 overlapping (complex, endpoint) pairs (77 %), ChEMBL has exactly
  PDBbind's value: the same measurement from the same paper.
- **PDBbind won the best-link selection by construction; resolved.** Ranked
  together, 16,641 ligand copies lost their ChEMBL best link to PDBbind, 7,289
  of them a perfect match; the cause was the ranking, not the data (§5). Best
  links are now ranked **per activity source** (decided 2026-12-03): ChEMBL's
  best links are again exactly the status report's (742,573 on 69,589 copies,
  identical link for link), and PDBbind has its own (67,834 on 52,272 copies).
- Runtime of the whole rebuild (migration, activity build, all link steps):
  **2 h 01 min**.

## 2. What was loaded

| | |
| --- | --- |
| PDBbind lines | 19,037 (v2020 complexes still in v2024, binding data revised in 2025) |
| Measurements parsed | all 19,037 (Kd, Ki, IC50; fM–mM) |
| Activity entries made | **16,263** (85 %) |
| … with a pChEMBL value (`=`) | 16,025: 6,630 IC50, 4,894 Kd, 4,501 Ki |
| … censored or approximate (`<`, `<=`, `~`) | 238 |
| Molecules (CCD components) | 12,520 |
| Targets (distinct sequence sets of the entries) | 6,372: 5,498 single protein, 874 complexes (203 with more than two sequences) |
| New activity sequences | 6,737 of the 6,981 PDBbind target sequences aren't ChEMBL sequences |
| Experimental method of the entries | 16,131 X-ray, 99 NMR, 17 EM, 16 other |

Lines left out (`data/builds/activity/pdbbind_skipped.csv`):

| Reason | Lines |
| --- | --- |
| Peptide ligand (`n-mer`) | 2,455 |
| Obsolete CCD code without a successor (mostly sugars, carbohydrate remediation) | 131 |
| Several codes (`SIA-GAL`, `KDA&KDO`, …) | 98 |
| No linkable part (only counter-ions or unwanted ligands, D12) | 64 |
| `FMN ox/sq/hq` (skipped by decision) | 14 |
| Code not in the CCD | 11 |
| Entry no longer in the PDB | 1 |

37 entries are kept although their code isn't among the entry's ligands any
more (renamed since 2020, e.g. 1TYR `REA` → `9CR`,
`pdbbind_ligand_not_in_entry.csv`).

The new sequences are the reason for the larger BLAST step: 20,853 activity
sequences instead of 14,299, 6.9 million hits instead of 3.7 million, and
233,579 sequence pairs that pass the identity rule instead of 101,284.
PDBbind's sequences are PDB constructs, so they match many structure chains
exactly.

## 3. Gains, in detail

### 3.1 Totals

| | before | after | PDBbind links alone |
| --- | --- | --- | --- |
| **All links** | | | |
| Entry links | 2,794,696 | 2,931,486 | 136,790 |
| Ligand copies | 69,589 | 96,543 (+39 %) | 52,272 |
| PDB entries | 32,206 | 43,733 (+36 %) | 26,128 |
| CCD ligands | 18,724 | 23,730 (+27 %) | 14,254 |
| Activities | 428,844 | 445,091 (+4 %) | 16,247 |
| **Specific levels (1–4)** | | | |
| Entry links | 609,151 | 677,989 | 68,838 |
| Ligand copies | 45,471 | 70,325 (+55 %) | 41,325 |
| PDB entries | 23,409 | 34,763 (+49 %) | 21,373 |
| CCD ligands | 14,163 | 19,920 (+41 %) | 12,637 |
| Activities | 120,987 | 137,229 (+13 %) | 16,242 |
| **High quality** | | | |
| Entry links | 186,181 | 238,295 | 52,114 |
| Ligand copies | 29,614 | 55,680 (+88 %) | 37,881 |
| PDB entries | 15,746 | 28,393 (+80 %) | 19,789 |
| CCD ligands | 10,798 | 17,679 (+64 %) | 12,357 |
| Activities | 53,562 | 69,518 (+30 %) | 15,956 |

High quality is the status report's definition (level ≤ 3, ≥ 95 % identity,
no site mutation, whole site compared, pChEMBL value, and for ChEMBL assay
confidence ≥ 8 and no validity comment). PDBbind has no assay confidence or
validity comment, so for it only the structural criteria and the pChEMBL value
apply. Its own complexes pass them almost automatically (§4.1), which makes
the high-quality gain the most generous of the three numbers.

### 3.2 Where the new structures come from

The 11,354 PDB entries that gain specific-level links had, before:

- no link at all: 9,862;
- only scaffold links: 1,492.

They get them through:

- **their own PDBbind measurement:** 8,317 entries;
- **only through PDBbind measurements of other entries** (same ligand, same
  protein): 3,037 entries.

The second group is PDBbind's genuinely transferred information. In total,
PDBbind activities link to 16,165 PDB entries other than their own (106,890
links): 8,036 at specific levels, 5,721 high quality. Of those, 4,586 (specific)
and 4,036 (high quality) had no such link before.

Of the 12,647 entries that gain high-quality links, 9,092 had no link at all,
2,138 had specific links that weren't high quality, and 1,417 only scaffold
links. Their release years follow PDBbind's coverage: mostly 1994–2019, rising
to about 950 per year by 2016–2019. Only about 750 are from 2020–2026
(by RCSB release date). PDBbind v2020 collects structures up to 2019, so those
come in mostly through transfer.

### 3.3 Which proteins

Named through the ChEMBL target their sequences link to best, the PDB entries
that gain high-quality links are:

| ChEMBL target | PDB entries |
| --- | --- |
| *(no linked ChEMBL target at all)* | **4,409** |
| Gag-Pol polyprotein (HIV protease) | 522 |
| Serine protease 1 (trypsin) | 307 |
| Genome polyprotein (HCV, flavivirus proteases) | 186 |
| Proteasome subunit beta type-2 | 111 |
| Transitional ER ATPase (p97/VCP) | 108 |
| Beta-lactamase | 79 |
| Tryptophan synthase, acetylcholinesterase, streptavidin, CA II, … | 50–70 each |

**4,409 entries are on proteins that ChEMBL doesn't reach at all** in sequence
space at ≥ 90 % identity: bacterial and viral enzymes, engineered constructs,
proteins from organisms ChEMBL hardly covers. That's the clearest new
coverage. The rest are well-studied targets where ChEMBL has data but not for
these ligands: polyprotein constructs, older structures, and ligands from
papers ChEMBL didn't curate.

## 4. Validation (D9)

### 4.1 PDBbind against its own complexes

| | PDBbind activities |
| --- | --- |
| Total | 16,263 |
| Linked to their own complex | 16,237 (99.8 %) |
| … `identical` | 16,221 |
| … `set_subset` / `stereo_different` / `scaffold` | 7 / 5 / 4 |
| … at 100 % identity | 16,228 |
| … with a binding-site mutation | 0 |
| … best link of that copy | 16,184 (99.7 %; per-source ranking, §5) |
| Not linked to their own complex | 26: 21 code no longer in the entry, 5 molecules not linked |

This is a check of the pipeline, not a result: ligand and target come from the
same entry, so they have to match. They do. With both sources ranked together,
1,241 self-links lost to a higher-ranked ChEMBL target, as in **1IEP**
(imatinib's ChEMBL ABL1 target aligns with bit score 615, 1IEP's own PDBbind
target with 614). Ranked per source (§5), only 53 aren't best: another PDBbind
target of the same copy ranks higher.

### 4.2 Does ChEMBL find PDBbind's complexes?

Of the 16,226 PDBbind complexes whose ligand is a structure entry:

| ChEMBL links the same ligand copy … | Complexes | Share |
| --- | --- | --- |
| at any level | 9,073 | 56 % |
| at specific levels (1–4) | 7,793 | 48 % |
| … with a pChEMBL value | 7,289 | 45 % |
| high quality | 6,057 | 37 % |

By the best ChEMBL level: identical 4,565, parent 44, set_subset 3,036,
stereo_different 148, scaffold only 1,280. The many `set_subset` matches are
the known CCD-absolute-stereo against ChEMBL-racemate case (status report
§3.2).

Why the other 8,433 aren't recovered at specific levels:

| Ligand in ChEMBL? | Complexes |
| --- | --- |
| Not in ChEMBL at all | 4,378 |
| Same InChIKey in ChEMBL, but no ChEMBL activity links to this complex | 3,557 |
| Same connectivity, other stereo/charge/isotope form | 498 |

So half of the gap is chemistry ChEMBL doesn't have. The other half is
compounds ChEMBL has, but measured on other proteins, or on targets whose
sequence doesn't pass the identity rule against the crystallized construct.

### 4.3 Do the values agree?

Where a ligand copy has both a PDBbind value (own complex, `identical`) and
ChEMBL values of the same endpoint at `identical`, ≥ 95 % identity, no
mutation:

- 6,108 (copy, endpoint) pairs; for **4,729 (77 %) ChEMBL has exactly
  PDBbind's value**. Both curated the same number from the same paper.
  *Correction (2026-12-07):* this count used pChEMBL equality and no identity
  filter. On the nM values, per complex, it is 81 % exact and 85 % within
  reported precision. PDBbind's papers can be identified through the
  reference entry's citation, which allows deduplication by paper. See
  [`pdbbind-chembl-value-agreement-2026-12-07.md`](pdbbind-chembl-value-agreement-2026-12-07.md).
- Against ChEMBL's median value per copy: median difference 0.0 log units,
  79 % within 0.3, 92 % within 1.

For about half of PDBbind, then, the new activity is a duplicate of a ChEMBL
activity. The two aren't merged: PDBbind has no document identifiers.
(*2026-12-07:* it has them indirectly. The reference PDF names a PDB entry
whose primary citation has a DOI or PubMed ID for 16,111 of 16,263 activities;
2,243 complexes have the same measurement from the same paper in ChEMBL.
[Follow-up](pdbbind-chembl-value-agreement-2026-12-07.md).)

## 5. Side effect on the best-link selection (resolved)

**Decision (2026-12-03): best links are ranked per activity source.** The
numbers in this section's first part are from the run with both sources
ranked together, which showed the problem; the fix is at the end.

| | before | after, ranked together |
| --- | --- | --- |
| Best links | 742,573 | 596,168 |
| Ligand copies with a best link | 69,589 | 96,543 |
| … only ChEMBL best links | 69,589 | 51,543 |
| … only PDBbind best links | – | 43,595 |
| … both (tie) | – | 1,405 |
| ChEMBL activities that are a best link | 142,976 | 103,968 |

**16,641 copies that had a ChEMBL best link now have only PDBbind best
links**, 12,208 of them in the PDBbind entry's own complex; 202,625 ChEMBL
links lost the best flag. The ChEMBL links they lost were mostly good: 10,048
were clean (level ≤ 3, ≥ 95 %, no mutation), 8,502 high quality, and in
7,289 the target matched perfectly (100 % identity, whole site, no mutation).

Why, at the two selection steps (D4):

1. **Molecule level.** A PDBbind molecule is the CCD component itself, so it
   is always `identical`. 6,470 copies had a `set_subset` best link to a
   ChEMBL racemate and now have an `identical` PDBbind one; 2,607 had only
   scaffold links.
2. **Target.** When both are `identical` (5,236 copies), the target ranking
   decides: site coverage, mutations, matched sequences, then **bit score**.
   A PDBbind target is the crystallized construct itself (tags, linkers,
   fusion partners included), so its alignment is longer and its bit score
   higher than that of the UniProt sequence ChEMBL uses. Example **1BL6**
   (p38α with SB6): ChEMBL's MAPK14 matches at 100 % identity over the whole
   site, bit score 752; PDBbind's 1BL6 target scores 792 and wins. In 1IEP it
   goes the other way by one point.

So the selection rewarded PDBbind for being self-consistent, not for being
better data, and "best link" no longer meant the same thing as in the status
report. Of the options (per source; ChEMBL first; no bit-score tie-break
between perfect matches), the owner chose **best link per source**
(D4 step 4, `linking/selection.py`). It was applied to the existing links
with `link entries --selection-only` (64 s):

| Best links, per source | Links | Ligand copies |
| --- | --- | --- |
| ChEMBL | 742,573 | 69,589 |
| PDBbind | 67,834 | 52,272 |
| Together | 810,407 | 96,543 (2,662 with tied targets in a source) |

- ChEMBL's best links are **identical to the status report's**: none of the
  2,794,696 ChEMBL links differs from the baseline in `is_best_link` or
  `target_rank`.
- Copies with best links from ChEMBL only: 44,271; from PDBbind only: 26,954
  (the copies PDBbind adds); from both: 25,318.
- 1BL6 now has both: MAPK14 is the best ChEMBL link (rank 1), 1BL6 the best
  PDBbind link (rank 1).
- A single best link per copy across both sources can still be derived from
  the per-source ones when needed, but isn't stored.

## 6. Effect on the complete dataset, in my opinion

**What PDBbind adds is coverage of structures.** The number of activities
barely moves (+4 %), but the number of structures with usable activity data
grows by a third, and the high-quality core almost doubles (15,746 → 28,393
PDB entries). For structure-based work, a training set for affinity
prediction or a benchmark that needs a ligand pose, that's the quantity that
matters, and PDBbind delivers it where ChEMBL is weakest:

- proteins ChEMBL doesn't cover (4,409 high-quality entries without any
  linked ChEMBL target);
- ligands ChEMBL doesn't have (4,378 complexes);
- 1990s–2000s structures and their papers.

**But much of it is PDBbind repeating itself, and its quality is
different.**

- **Circularity.** About three quarters of the new structures (8,317 of 11,354
  at specific levels) are linked only through their own PDBbind measurement.
  That's PDBbind, not a new link: a dataset built from it reproduces PDBbind
  and inherits its curation choices. The transferred links (3,037 new entries
  at specific levels, 4,036 high quality) are the part that is genuinely new.
- **Duplicates.** Where ChEMBL also has the complex, 77 % of the values are
  identical. Anything that counts measurements, averages per pair, or splits
  train/test must deduplicate PDBbind against ChEMBL, or the same number
  counts twice. (Corrected 2026-12-07: 81 % exact on the nM values, and
  deduplication by paper is possible;
  [follow-up](pdbbind-chembl-value-agreement-2026-12-07.md).)
- **One number per complex, without assay context.** No assay type,
  confidence, or document; 41 % are IC50. The high-quality filter can't check
  PDBbind like ChEMBL, so a PDBbind high-quality link is a weaker statement
  than a ChEMBL one.
- **Frozen in 2019.** PDBbind v2020 ends with 2019 structures; newer entries
  profit only through transfer (about 750 high-quality entries).
- **Licence.** PDBbind may not be redistributed. A public release of the
  dataset must leave the PDBbind rows out. ChEMBL's part is unchanged and can
  still be released; `activity_source` separates the two everywhere.

**Recommendation.** Keep PDBbind in, but as a clearly separate layer:

1. ~~Decide the best-link question (§5).~~ Done: best links per source, so
   the ChEMBL dataset is exactly as reported and PDBbind is an addition, not
   a replacement.
2. Report and use two numbers wherever it matters: ChEMBL-supported links,
   and PDBbind-only links (own complex vs transferred).
3. Use the PDBbind self-links as the validation set they are (§4). The 48 %
   ChEMBL recovery at specific levels is the first real D9 number, and its
   gap analysis (missing chemistry vs. targets that don't link) shows what the
   remaining linking work can still gain, and what it can't.

## 7. How the numbers were made

- `data/builds/pdbbind_run_2026-12-03.log`: the run: migration 0014 (35 s),
  `build activity` (74 min), `link molecules` (6 min), `link sequences`
  (24 min, new search), `link targets` (13 s), `link entries` (18 min).
- `data/builds/pdbbind_report_2026-12-03/pdbbind_report.py` → `report.json`:
  totals, gains, self-links, validation, transfer, best-link displacement,
  value agreement.
- `data/builds/pdbbind_report_2026-12-03/followup.py` → `followup.json`:
  displacement details, why complexes aren't recovered, what gained
  structures had before, target names.
- Baseline: `public.baseline_entry_links` (snapshot before the run). The
  structure build and ChEMBL's keys were unchanged, so links compare by
  (ligand copy, ChEMBL activity ID).
