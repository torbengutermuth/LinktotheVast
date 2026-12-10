# Status report: LinktotheVast, 2026-12-03

State of the repository after the first full run, an overview of the linked
dataset, and a comparison with ActivityFinder (Ehmki, Gutermuth et al.,
*J. Chem. Inf. Model.* 2026, 66, 1013–1034, `ci5c02505.pdf`) and with the
current BioChemGraph release.

Data: PDB release 2026-11-26, ChEMBL 37, BioChemGraph bioactivity reports of
2026-11-29 (PDBe FTP). All numbers are from the `linker` database. The scripts
and their raw output are in `data/builds/report_2026-12-03/` (not in git).

## 1. Summary

- **The pipeline works end to end on the full data.** It covers download,
  load, both `core` builds, molecule, sequence, target and entry links, and
  the best-link selection. It runs in **1 h 46 min** on a 6-core desktop.
  ActivityFinder needs 123.5 h on a 28-thread server.
- **Size of the dataset.**
  - Links: 2.79 million entry links between 69,589 ligand copies in **32,206
    PDB entries** and 428,844 ChEMBL activities.
  - Specific molecule levels (identical, parent, set_subset,
    stereo_different): **23,409 PDB entries**, 14,163 CCD ligands, 17,330
    ChEMBL molecules, 3,019 ChEMBL targets and 120,987 activities.
  - High-quality core (§3.6): 15,746 PDB entries and 53,562 activities.
- **Compared with ActivityFinder**, the X-ray subset at specific levels is
  about the same size: 20,646 against 20,197 PDB entries. Over all
  experimental methods it is larger: **23,409 PDB entries (+16 %) and 3,019
  targets (+17 %)**, with about as many ligands and molecules (§4.1). On top
  of that it adds:
  - cryo-EM and NMR structures (2,763 more PDB entries, 577 targets that no
    X-ray structure reaches);
  - covalent ligands;
  - stereo levels that separate racemates from contradicting stereo;
  - multi-sequence complex targets;
  - a best-link selection.

  ActivityFinder is still ahead in some respects:
  - lower identity (80 %) and InChI connection-layer matches;
  - ligands built from coordinates rather than the CCD definition;
  - SEQADV-reconciled sequences.
- **Compared with BioChemGraph**, we recover **92.3 % of its links** (19,914 of
  21,583 PDB–target–molecule triplets). We add **8,203 high-quality triplets
  it lacks**, including 3,376 PDB entries that are not in BioChemGraph at all,
  plus about half a million lower-confidence (mostly scaffold) triplets.
- **Two fixable losses** explain most of what we miss:
  - **Sequence coverage** is taken from a single BLAST HSP. Ligand-binding-domain
    constructs (e.g. iGluR S1S2) and fusion receptors therefore fail the 70 %
    rule. This accounts for 859 BioChemGraph triplets, and at least 815 PDB
    entries would gain target pairs.
  - **An explicit imine hydrogen** stays in 986 CCD molecules (amidines,
    guanidines), so the SMILES never match ChEMBL. This loses or degrades
    about 250 BioChemGraph pairs and affects up to 908 PDB entries.

## 2. State of the repository

| Component | State |
| --- | --- |
| PDB download and load (CCD, SEQRES, RCSB GraphQL ligands/contacts) | implemented, full release loaded (263,889 entries) |
| ChEMBL download and restore (PostgreSQL dump, topic schemas) | implemented, ChEMBL 37 |
| `core` structure side | 47,338 molecules, 89,240 sequences, 200,013 entries, 740,916 ligand copies |
| `core` activity side | 1.92 million molecules, 15,745 targets (incl. 1,331 variant targets, D16), 10.8 million activities |
| Molecule standardization (RDKit, ChEMBL structure pipeline, canonical tautomer, enhanced stereo) | implemented (D11, D13) |
| Molecule links, 5 levels | implemented (D2): identical, parent, set_subset, stereo_different, scaffold (≥ 7 heavy atoms or sugar allow-list) |
| BLAST comparison and target links | implemented (D3, D15): ≥ 90 % identity, ≥ 70 % coverage of the shorter sequence, E ≤ 1e-10 |
| Entry links with binding-site comparison | implemented (D4): per ligand copy, contact-chain requirement, mutation labels |
| Merged multi-sequence metrics, completeness, best-link selection | implemented (D4) |
| BindingDB, PDBbind adapters | placeholders |
| Validation against PDBbind | not started (roadmap item 13) |

- **Code and tests.** About 8,900 lines of code and 3,500 lines of tests:
  170 offline unit tests and 14 PostgreSQL integration tests.
- **Decisions.** 17 decisions (D1–D16, D6a) and two open questions: Q10, the
  34 `review` unwanted-ligand codes, and Q11, experimental methods.
- **Runtime of the full run.**

  | Step | Time |
  | --- | --- |
  | build structure | 2 min |
  | build activity (standardizing 1.9 million ChEMBL structures) | 65 min |
  | link molecules | 5 min |
  | link sequences (BLAST) | 17 min |
  | link targets | 6 s |
  | link entries | 16 min |

- **Caching.** The BLAST hits are cached by fingerprint, so a rebuild of
  `core` needs only `link sequences --reload-only`.

## 3. The linked dataset

Unit of a link: one ligand copy (a CCD ligand instance in a PDB entry)
against one ChEMBL activity, through a linked molecule pair and a linked
sequence pair on a chain the copy touches.

### 3.1 Totals

| | All links | Specific levels (1–4) | Best links | High quality |
| --- | --- | --- | --- | --- |
| PDB entries | 32,206 | 23,409 | 32,206 | 15,746 |
| Ligand copies | 69,589 | 45,471 | 69,589 | 29,614 |
| CCD ligands | 18,724 | 14,163 | 18,724 | 10,798 |
| ChEMBL molecules | 121,957 | 17,330 | 36,522 | 12,228 |
| ChEMBL targets (incl. variant targets) | 3,387 (4,685) | 3,019 (4,149) | 2,418 (2,651) | 1,683 (2,100) |
| Activities | 428,844 | 120,987 | 142,976 | 53,562 |
| ... with a pChEMBL value | 213,684 | 71,355 | 78,267 | 53,562 |
| Assays / documents | 94,901 / 27,200 | 72,372 / 22,934 | 62,334 / 20,956 | 33,755 / 15,442 |
| PDB–ligand–molecule–target quadruplets | 536,792 | 47,658 | 125,681 | 20,747 |

Of the inputs, 23.6 % of the 136,229 PDB entries with a ligand are linked
(17 % at specific levels), and 4.0 % of the 10.8 million ChEMBL activities.

### 3.2 Molecule level

Each PDB entry, CCD ligand and ChEMBL molecule is counted once, at the most
specific level it reaches:

| Level | PDB entries | Ligand copies | CCD ligands | ChEMBL molecules | Links (all) |
| --- | --- | --- | --- | --- | --- |
| identical | 13,841 | 25,806 | 8,022 | 8,006 | 377,243 |
| parent (salt/isotope stripped) | 164 | 486 | 118 | 428 | 10,978 |
| set_subset (stereo compatible, e.g. racemate) | 8,712 | 17,747 | 5,587 | 7,375 | 190,898 |
| stereo_different | 692 | 1,432 | 436 | 1,521 | 30,032 |
| scaffold only | 8,797 | 24,118 | 4,561 | 104,627 | 2,185,545 |

Most of `set_subset` is not a different compound. 3,256 of the pairs that
BioChemGraph links by identical InChIKey are `set_subset` here, because the
ChEMBL record has no chiral flag: D11 reads its stereo as relative or racemic,
while the CCD stereo is absolute. This is stricter than an InChIKey match.

The scaffold level is broad (6.6 million molecule links) and is meant for
exploration. A quarter of the copies whose best link is a scaffold
(6,121 of 24,118) come from the sugar allow-list, mostly N-glycans
(case 9).

### 3.3 Sequence identity

Merged identity of the link (several sequences pooled for complex targets):

| Identity | Links | Best links | PDB entries (at their best identity, levels 1–4) |
| --- | --- | --- | --- |
| 100 % | 1,067,973 (38 %) | 338,002 (46 %) | 12,694 (54 %) |
| 99 – < 100 % | 799,059 (29 %) | 236,646 (32 %) | 6,328 (27 %) |
| 95 – < 99 % | 602,581 (22 %) | 122,742 (17 %) | 3,107 (13 %) |
| 90 – < 95 % | 325,083 (12 %) | 45,183 (6 %) | 1,280 (5 %) |

Best links by molecule level and identity (ligand copies):

| Level | 100 % | 95 – < 100 % | 90 – < 95 % |
| --- | --- | --- | --- |
| identical | 13,385 | 11,259 | 1,162 |
| parent | 238 | 235 | 13 |
| set_subset | 9,162 | 7,345 | 1,240 |
| stereo_different | 801 | 554 | 77 |
| scaffold | 10,786 | 10,962 | 2,370 |

### 3.4 Binding sites, variants and covalent ligands

- **Binding-site mutations.**
  - 13.3 % of all links and 10.2 % of best links carry a binding-site
    mutation.
  - 4,425 ligand copies in 2,605 PDB entries keep a mutation in every best
    link, because no mutation-free target with data exists.
  - The most frequent best-link mutation is K103R in HIV-1 RT, an artefact of
    ChEMBL's reference sequence (case 6).
- **Variant targets.**
  - 1,331 variant targets (D16) are used in links.
  - They are the best target for 2,999 ligand copies in 1,630 PDB entries
    (48,325 best links), as in 3QRJ (case 1).
- **Covalent ligands.**
  - 8,491 copies in 3,037 PDB entries are covalent, 944 entries of them at
    specific levels.
  - They are flagged (`is_covalent`), not dropped.
- **Complex targets.**
  - Best links reach PROTEIN COMPLEX (1,000 PDB entries), PROTEIN COMPLEX
    GROUP (432), PROTEIN-PROTEIN INTERACTION (125) and PROTEIN NUCLEIC-ACID
    COMPLEX (72).
  - 2.6 % of best links match several activity sequences at once.

### 3.5 Structures and activities

PDB entries linked at specific levels, by method:

| Method | PDB entries |
| --- | --- |
| X-ray | 20,646 |
| EM | 2,667 |
| NMR | 66 |
| Multiple methods | 25 |
| Neutron | 5 |

PDB entries linked at specific levels, by resolution:

| Resolution | PDB entries |
| --- | --- |
| ≤ 1.5 Å | 2,828 |
| 1.5 – 2.0 Å | 7,482 |
| 2.0 – 2.5 Å | 6,549 |
| 2.5 – 3.0 Å | 3,960 |
| > 3.0 Å | 2,523 |

Best links by activity type:

| Activity type | Best links | With pChEMBL |
| --- | --- | --- |
| IC50 | 233,245 | 192,327 |
| Ki | 108,751 | 94,391 |
| Inhibition | 78,143 | – |
| Activity | 61,433 | – |
| EC50 | 40,284 | 35,041 |
| Kd | 30,457 | 26,318 |

The selection raises the share of best links with assay confidence ≥ 8 from
82 % to 94 %, without using confidence as a criterion.

### 3.6 High-quality core

The high-quality core is a definition for this report, not a stored flag. A
link is high quality if all of the following hold:

- molecule level identical, parent or set_subset;
- merged identity ≥ 95 %;
- no binding-site mutation, and the whole binding site is compared
  (`site_coverage` = 1);
- a pChEMBL value;
- assay confidence ≥ 8;
- no data validity comment.

That gives 186,181 links: **15,746 PDB entries, 10,798 CCD ligands, 12,228
ChEMBL molecules, 1,683 ChEMBL targets and 53,562 activities**. 99 % of
those PDB entries (15,575) also have a best link inside the core.

## 4. Comparison with ActivityFinder

*The comparison with all three activity sources (ChEMBL, PDBbind, BindingDB)
is in [`comparison-activityfinder-biochemgraph-2026-12-08.md`](comparison-activityfinder-biochemgraph-2026-12-08.md).
This section is the ChEMBL-only comparison of 2026-12-03.*

ActivityFinder's numbers are from the paper (ChEMBL 35, PDB of 2025-04-25,
X-ray only, ≥ 80 % identity). Its five ligand levels are:

- InChIKey;
- SMILES with stereo;
- SMILES without stereo;
- InChI connection + H layer;
- InChI connection layer.

Our closest subset is X-ray structures at levels 1–4: identical and parent
correspond to its "identical" levels, set_subset and stereo_different to
"achiral". Its two InChI connection-layer levels have no counterpart here.
Our scaffold level is looser and is not counted.

| | ActivityFinder | LinktotheVast, X-ray, levels 1–4 | LinktotheVast, all methods, levels 1–4 |
| --- | --- | --- | --- |
| PDB entries | 20,197 | 20,646 | 23,409 |
| PDB ligands (HET/CCD codes) | 13,734 | 13,405 | 14,163 |
| ChEMBL molecules | 17,829 | 16,103 | 17,330 |
| ChEMBL targets | 2,585 | 2,442 | 3,019 |
| PDB–ligand–molecule–target quadruplets | 51,330 | 36,640 | 47,658 |
| PDB–target–molecule triplets | 46,287 | 36,433 | 47,439 |
| Activities | "over 1 million data points" | 104,185 | 120,987 |
| Runtime | 123.5 h (28 threads, 128 GB) | – | 1 h 46 min, whole pipeline (12 logical CPUs, 15 GB) |

The entity counts are close. The 29 % fewer quadruplets are expected:

- In ActivityFinder, the InChI connection-layer level alone holds half of all
  structure pairs (Table 6 of the paper). We deliberately don't link at that
  level.
- Its identity floor is 80 % against our 90 %.

The activity counts can't be compared directly. ActivityFinder copies whole
assays of linked targets into its database, while we count only the
activities of linked molecule–target pairs.

### 4.1 Without the X-ray restriction

ActivityFinder only takes X-ray structures. Our pipeline takes every
experimental method, so this section compares ActivityFinder's published
numbers with our full output.

| | ActivityFinder | Levels 1–4, all methods | Best links at levels 1–4 | High quality (§3.6) | All levels incl. scaffold |
| --- | --- | --- | --- | --- | --- |
| PDB entries | 20,197 | 23,409 (+16 %) | 23,409 | 15,746 | 32,206 |
| PDB ligands (CCD codes) | 13,734 | 14,163 (+3 %) | 14,163 | 10,798 | 18,724 |
| ChEMBL molecules | 17,829 | 17,330 (−3 %) | 15,540 | 12,228 | 121,957 |
| ChEMBL targets | 2,585 | 3,019 (+17 %) | 2,157 | 1,683 | 3,387 |
| Quadruplets (PDB, ligand, molecule, target) | 51,330 | 47,658 (−7 %) | 28,498 | 20,747 | 536,792 |
| Triplets (PDB, target, molecule) | 46,287 | 47,439 (+2 %) | 28,333 | 20,631 | 529,473 |
| Activities (with pChEMBL) | > 1 million data points | 120,987 (71,355) | 89,201 (54,506) | 53,562 | 428,844 (213,684) |

Levels 1–4 split into ActivityFinder's two upper groups:

| ActivityFinder group | Our levels | PDB entries | CCD ligands | ChEMBL molecules | Triplets |
| --- | --- | --- | --- | --- | --- |
| "Identical" (InChIKey, SMILES with stereo) | identical, parent | 14,005 | 8,140 | 8,434 | 23,419 |
| "Achiral" (SMILES without stereo) | set_subset, stereo_different | 11,282 | 6,443 | 8,984 | 24,043 |

(A PDB entry or molecule can be in both rows.)

What each method contributes (levels 1–4):

| Method | PDB entries | CCD ligands | ChEMBL molecules | Targets | Triplets | Activities |
| --- | --- | --- | --- | --- | --- | --- |
| X-ray | 20,646 | 13,405 | 16,103 | 2,442 | 36,433 | 104,185 |
| EM | 2,667 | 952 | 1,505 | 918 | 10,831 | 23,359 |
| NMR | 66 | 53 | 79 | 52 | 121 | 1,322 |
| Multiple methods + neutron (summed) | 30 | 29 | 38 | 26 | 54 | 1,651 |

The structures that aren't X-ray add:

- 758 CCD ligands, 1,227 ChEMBL molecules and **577 ChEMBL targets** that no
  X-ray structure reaches;
- 2,517 new target–molecule pairs and 16,802 activities.

The EM entries are mostly membrane proteins and assemblies: tubulin, AMPA,
NMDA and GABA-A receptors, GPCRs. A third of them link to complex or
complex-group targets (PROTEIN COMPLEX 613, PROTEIN COMPLEX GROUP 552 PDB
entries). By resolution: 1,026 EM entries at ≤ 3.0 Å, 992 at 3.0–3.5 Å, 422
at 3.5–4.0 Å and 227 above 4 Å.

Over all methods we link more PDB entries (+16 %) and targets (+17 %) than
ActivityFinder. The number of ligands and molecules is about the same. The
paper's own analysis puts most of ActivityFinder's extra pairs in its
lowest-confidence levels and below 95 % identity, and we leave those out:

- 7 % fewer quadruplets than ActivityFinder over all methods;
- 29 % fewer over X-ray only.

Comparing PDB entries and targets at the highest confidence:

- Our identical + parent group alone gives 14,005 PDB entries.
- ActivityFinder's InChIKey level has 16,514 PDB ligands and 18,665 pairs
  before the activity filter (Table 6). The paper doesn't report the matching
  number of PDB entries after the activity filter.

Including the scaffold level, our output grows to 32,206 PDB entries and
428,844 activities, but those extra links are exploratory (§3.2).

The comparison is still approximate:

- the releases differ (ChEMBL 35 against 37, PDB of April 2025 against
  November 2026);
- ActivityFinder counts ligands as modelled in coordinates, we count them as
  CCD definitions.

### 4.2 What the new workflow does better

1. **All experimental methods.** Cryo-EM, NMR and neutron structures are
   linked and labelled: 2,763 PDB entries at specific levels, 3,463 cryo-EM
   entries in total. ActivityFinder dropped 37,000 non-X-ray entries. That
   restriction was also its largest source of BioChemGraph links it missed
   (3,110 of 4,562).
2. **Covalent ligands are kept and flagged.** ActivityFinder excluded them;
   here 3,037 PDB entries have covalent linked copies.
3. **Stereo is split the way the paper proposed as future work.**
   - Enhanced stereo (CXSMILES) is used, which ActivityFinder planned for a
     later release.
   - "Without stereo" is split into `set_subset` (compatible: racemate,
     unspecified centre) and `stereo_different` (contradicting).
4. **Salts and mixtures are recorded, not discarded.**
   - Molecules keep their parts, and counter-ions and unwanted parts are
     flagged (D12).
   - `parent` says that a salt form was matched, which the paper also listed
     as an improvement.
5. **Variant sequences become their own targets (D16).** Assays on an
   engineered mutant only link to the matching structure. 3QRJ reproduces
   the paper's showcase: the best link is ABL1 T315I, 100 %, without a
   binding-site mutation.
6. **Complex targets.**
   - Several chains are matched at once.
   - Identity, bit score and coverage are merged.
   - Completeness is recorded on both sides.
7. **The binding-site check is per ligand copy.** It uses RCSB's contact
   residues and labels mutations, gaps, unaligned residues and residues on
   other chains. A link must go through a chain the ligand touches (the
   paper's second query mode is the default here).
8. **Best-link selection.** For each ligand copy it keeps the most specific
   molecule level, then the best-fitting target. This turns 2.8 million
   links into 743,000 ranked ones.
9. **Engineering.**
   - Open, idempotent and resumable, with a manifest per download.
   - Partial results are never exposed.
   - Tested (184 tests), with a 1/10 sample database for fast iteration.
   - It runs about 70 times faster (on different hardware and data), and a
     `core` rebuild reuses the BLAST hits.

### 4.3 Where ActivityFinder is still ahead

- **Lower identity floor** (80 %) and **InChI connection-layer** matches.
  These give more links, but the paper itself rates the extra links as noisy.
- **Ligands from coordinates.** ActivityFinder builds the ligand that was
  actually modelled, so it detects incomplete or mis-modelled ligands. We use
  the CCD definition (like BioChemGraph) and can't see modelling problems.
  That follows from the "no coordinate files" decision.
- **ATOM / SEQRES / SEQADV sequences.** We align the SEQRES sequence only.
  Engineered mutations documented in SEQADV are not reconciled, though they
  do show up as binding-site mutations.
- **Remote ChEMBL tautomer forms** (e.g. keto–enol) that ActivityFinder found
  through clipped InChI layers. We only match them if both sides
  canonicalize to the same tautomer.

## 5. Comparison with BioChemGraph

*With all three activity sources: see
[`comparison-activityfinder-biochemgraph-2026-12-08.md`](comparison-activityfinder-biochemgraph-2026-12-08.md) §4.*

### 5.1 The two datasets

BioChemGraph's "simple" report links a PDB entry, chain, CCD ligand and
UniProt accession to a ChEMBL molecule and target through identical InChIKey
and UniProt mapping (SIFTS). It contains:

- 35,131 rows: **21,583 triplets** in **17,072 PDB entries**;
- 10,939 ligands, 10,927 ChEMBL molecules and 1,959 targets.

Every molecule and target ID in it exists in our ChEMBL 37.

| | BioChemGraph | LinktotheVast (levels 1–4) | Both |
| --- | --- | --- | --- |
| PDB entries | 17,072 | 23,409 | 15,986 |
| ChEMBL molecules | 10,927 | 17,330 | 10,328 |
| ChEMBL targets | 1,959 | 3,019 | 1,871 |
| Triplets | 21,583 | 47,439 | 19,688 |

Including the scaffold level, we recover **19,914 of 21,583 triplets
(92.3 %)**. ActivityFinder recovered 76 % (14,771 of 19,333).

On the molecule–target pairs both have, the activity counts agree: BioChemGraph
has 76,690 distinct measurements and we have 78,009. Both sides take all of
ChEMBL's activities for a linked pair.

### 5.2 What we miss, and why

Each of the 1,669 missing triplets is assigned to the first pipeline step
that loses it. 1,385 of them have pChEMBL data.

| Reason | Triplets | PDB entries | What it is |
| --- | --- | --- | --- |
| Target not linked: identity ≥ 90 %, but coverage < 70 % | 859 | | Ligand-binding-domain constructs and fusions: BLAST splits them into several HSPs and we take coverage from the best single HSP. Mostly ionotropic glutamate receptors (GluA2 S1S2, 264 of 883 residues, 55 % covered; NMDA GluN1 LBD), A2a-BRIL. **Fixable.** |
| Target not linked: identity 80–90 % | 384 | | below our identity rule (D3), by design |
| Target not linked: identity < 80 % | 249 | | SIFTS maps the UniProt ID, but the sequence differs (chimeras, other isoforms); the paper's Figure 11 shows the same |
| Molecule not linked | 92 | 89 | 87 have an identical standardized InChIKey: **explicit imine H bug** (§6). 5 have a genuine tautomer/protonation difference |
| Ligand doesn't touch a linked chain | 33 | 11 | e.g. GABA (ABU) in 9QJY: complex targets whose matched subunit isn't in contact with the ligand. Correct by D4 |
| BIRD/cluster ligands (`PRD_*`, `CLC_*`) | 29 | 28 | peptide-like and multi-residue ligands; we link per CCD component only |
| Ligand excluded as unwanted (D5) | 16 | 16 | CYS, AZI, C8E (`exclude` status), OXD |
| Not a non-polymer instance at RCSB | 7 | 7 | GLC, CGS, RNQ: part of a polymer or branched entity |

These targets-not-linked triplets are almost entirely X-ray (1,273) and EM
(212).

### 5.3 How good the shared links are

For the 19,914 triplets both resources contain, our annotations show:

- **18,398 (92.4 %) are clean:** molecule level identical, parent or
  set_subset; ≥ 95 % identity; no binding-site mutation.
- **768 (3.9 %) have a binding-site mutation in every link**, although the
  UniProt ID matches. Carbonic anhydrase 2 (61), SARS-CoV-2 Mpro (33), STING
  (26), EGFR (21) and others: engineered or natural variants that
  BioChemGraph can't distinguish.
- **375 (1.9 %) are below 95 % identity.**
- **6,734 (34 %) are not `identical`** although the InChIKey matches:
  - 3,256: absolute CCD stereo against a ChEMBL record without chiral flag
    (§3.2);
  - 166: the explicit-H bug;
  - the rest: salt forms or enhanced-stereo differences.
- **3,371 are not our best link** for that ligand copy. Our selection prefers
  another target, typically a variant target or a better-covered complex,
  as in 3QRJ.

### 5.4 What we add

Triplets that BioChemGraph doesn't have:

| Subset | Triplets | PDB entries | ChEMBL molecules | Targets | Activities (pChEMBL) |
| --- | --- | --- | --- | --- | --- |
| All levels | 509,559 | 28,345 | 116,254 | 3,150 | 1,385,275 (602,199) |
| Levels 1–4 | 27,751 | 12,643 | 8,689 | 2,375 | 173,822 (86,676) |
| Clean: level ≤ 3, ≥ 95 %, no site mutation | 16,701 | 9,214 | 5,842 | 1,878 | 118,255 (55,717) |
| **High quality (§3.6)** | **8,203** | **6,002** | **4,305** | **1,115** | **32,347** |

(Activities are summed over triplets, so a measurement linked to several PDB
entries counts once per entry.)

The 8,203 high-quality extra triplets break down as follows:

| Reason not in BioChemGraph | Triplets | PDB entries | Example |
| --- | --- | --- | --- |
| PDB entry absent from BioChemGraph | 4,197 | 3,376 | 2YJA (estradiol, ERα), 8U02/8TZQ (L-DOPA, D2 receptor, EM), 1T7R… (DHT, androgen receptor) |
| Same PDB and target, other ChEMBL molecule | 2,569 | 1,942 | rosiglitazone (BRL) in 1FM6, 2PRG, 3DZY…: BioChemGraph links one stereo form (CHEMBL121106); we also link the racemate CHEMBL121, 240 activities |
| Same PDB and molecule, other ChEMBL target | 948 | 776 | complexes, families and variant targets with the same protein |
| Other ligand or target in an entry BioChemGraph has | 489 | 398 | |

By level: 2,201 identical, 609 parent and 5,393 set_subset.

Novelty against BioChemGraph's whole vocabulary:

- 3,376 new PDB entries (2,961 X-ray, 391 EM);
- 3,574 new ChEMBL molecules and 389 new targets;
- 840 triplets in which the PDB entry, molecule and target are all new.

The new PDB entries are spread evenly over release years (about 170–230 per
year since 2019), so this is coverage, not a recency effect.

## 6. Issues found, in priority order

1. **Explicit imine hydrogen on the structure side (bug).**
   - Cause: RDKit keeps hydrogens that define C=N double-bond stereo, so CCD
     amidines and guanidines come out as `[H]/N=C(\N)…`. ChEMBL has no such
     stereo. The explicit atom also blocks tautomer canonicalization.
   - Impact:
     - 986 CCD molecules are affected;
     - 321 of them have a ChEMBL molecule with the same InChIKey but no
       specific link, in up to 908 PDB entries;
     - 253 BioChemGraph pairs are lost or degraded to scaffold.
   - Examples: ITF (CHEMBL19439), metformin MF8 (CHEMBL1431), 2QG, 0VA.
   - Fix: remove stereo on C=N bonds to an NH (or remove those hydrogens)
     before standardization, then rebuild structure and relink. The
     structure build takes 2 min.
2. **Coverage from a single HSP.**
   - Use the union of HSPs (≥ 90 % identity) on the shorter sequence for the
     70 % rule.
   - At least 1,449 sequence pairs and 815 PDB entries would gain target
     links, mainly glutamate-receptor LBDs, and 859 BioChemGraph triplets
     would be recovered.
   - This changes D3/D15 (owner decision), and pairs below the 50 %
     storage threshold need the hit files re-read.
3. **Scaffold level noise from the sugar allow-list** (case 9). N-glycans
   (NAG) dominate the scaffold-only best links. Consider excluding glycan
   (branched-entity) copies, or dropping the allow-list for best links.
4. **Chiral flag strictness.** 3,256 InChIKey-identical pairs become
   `set_subset` because ChEMBL has no chiral flag. This is correct by D11,
   but users filtering on `identical` will miss them. Document it, or add a
   flag for "same InChI, stereo only relative in ChEMBL".
5. **Reference-sequence artefacts** (HIV-1 RT K103R, case 6) and
   **cofactors** (H4B, nucleotides) in best links. These need curation rules,
   not code fixes.

## 7. How the numbers were made

- **Dataset overview:** `overview.py`, `xray.py` and `all_methods.py` build one row per entry
  link with molecule level, identity, mutation, ChEMBL IDs, activity details
  and PDB method. They write `overview.json`. The rows are kept in
  `public.report_links` in the `linker` database, a scratch table (unlogged, found
  empty and dropped on 2026-12-10; the scripts recreate it).
- **BioChemGraph comparison:** `compare_bcg.py`, `investigate.py`,
  `final.py` and `lvl3.py` load both BioChemGraph reports, compare triplets
  `(PDB ID, ChEMBL target ID, ChEMBL molecule ID)` and classify each missing
  triplet by the first pipeline step that loses it. A variant target counts
  as its parent's ChEMBL target ID. The outputs are `bcg.json` and
  `final.json`.
- **Impact estimates:** `explicit_h.py` (imine hydrogen) and `hsps.py`
  (HSP coverage).
- **Input files:** the BioChemGraph reports are in
  `data/biochemgraph/2026-11-29/` with `SHA256SUMS`. They come from
  `https://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/additional_data/bioactivity_reports/`.
