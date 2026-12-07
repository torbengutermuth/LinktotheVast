# PDBbind against ChEMBL on PDBbind's own complexes, 2026-12-07

A follow-up to §4.3 of the
[PDBbind integration report](pdbbind-integration-report-2026-12-03.md), which
said that for 77 % of the overlapping complexes ChEMBL has exactly PDBbind's
value. Two questions:

1. **The other 23 %:** why do they differ, and do PDBbind and ChEMBL take
   different values from the same paper?
2. **Agreement despite a weak link:** where PDBbind and ChEMBL have the same
   value, how often is the ChEMBL link to the complex itself weak, in the
   molecule or in the sequence?

Same data as the integration report: PDB release 2026-11-26, ChEMBL 37,
PDBbind v2020.R1, all links of 2026-12-03. Script, CSV files, and summary:
`data/builds/pdbbind_chembl_agreement_2026-12-07/` (not in git; the CSV files
contain PDBbind values, so keep them private).

## 1. Summary

- **PDBbind does have document identifiers, indirectly.** PDBbind's reference
  is a PDF named after a PDB entry (`4hki.pdf`), and that entry's primary
  citation has a DOI or PubMed ID for 16,111 of the 16,263 PDBbind activities.
  6,018 of these papers (37 %) are ChEMBL documents. So the claim in the
  integration report that "PDBbind has no document identifiers" is wrong: the
  two sources can be deduplicated by paper.
- **The 77 % is too low. Comparing the nM values gives 81 % exact and 85 %
  within reported precision.** The original comparison used pChEMBL with a
  0.005 tolerance. ChEMBL's stored pChEMBL is 0.01 off the correctly rounded
  value for 2.7 % of its activities (96,389 of 3.5 million), so identical
  numbers counted as disagreements (624 nM is pChEMBL 6.20 in PDBbind and 6.21
  in ChEMBL).
- **Of the 735 complexes that really disagree, 536 (73 %) compare different
  papers.** PDBbind's paper isn't in ChEMBL, so ChEMBL's value comes from
  another study.
- **Yes, they take different values from the same paper.** For 138
  complexes, PDBbind and ChEMBL have a different number for the same molecule
  and endpoint from the same paper:
  - 22 differ by a factor of 1000 (unit errors, on either side);
  - 28 come from papers that report several values, and PDBbind picked one
    that ChEMBL doesn't have;
  - 79 have one ChEMBL value that simply differs;
  - 9 differ in number and qualifier (`=` against `>`).

  In 72 of the 138, PDBbind's number does occur in the paper, but ChEMBL
  assigns it to another compound, target, or endpoint. A further 100
  complexes have the same number recorded differently (other endpoint label,
  precision, or qualifier).
- **Agreement despite a weak link is common.** For 4,030 PDBbind complexes,
  ChEMBL has PDBbind's value, but not through a strong link (identical
  molecule, clean target match); for 2,853 of them the value comes from the
  same paper. Even by the status report's high-quality definition, 1,836
  complexes (1,288 from the same paper) have only links that fail it. The
  causes:
  - stereo: ChEMBL lacks the CCD's stereo;
  - scaffold links that are probably the same compound;
  - ChEMBL assigned the measurement to an ortholog or a different protein;
  - ChEMBL target-assignment errors (3VQU).

## 2. Method

**PDBbind's paper.** `pdbbind_staging.affinities.reference` is
`<pdb>.pdf`. For 7,352 activities it names another entry than the complex
itself (a series of structures from one paper). The named entry's
`pdb_staging.entries.doi` / `pubmed_id` is matched to
`core.activity_documents` by DOI (case-insensitive) or PubMed ID.

| PDBbind activities | 16,263 |
| --- | --- |
| reference entry with DOI or PubMed ID | 16,111 |
| … paper is a ChEMBL document | 6,018 |

**Which ChEMBL links count.** The ChEMBL entry links on the ligand copies of
the PDBbind complex, i.e. the copies the PDBbind activity links to in its own
entry at its best molecule level. One row per (PDBbind activity, ChEMBL
activity), from the copy with the strongest link.

**Same value.** Same standardized endpoint (Ki, Kd, IC50), compared on the
standardized nM value:

- *exact*: |log10(ChEMBL / PDBbind)| < 0.002;
- *within precision*: < 0.05, the same number reported with other precision
  (1.53 nM against 1.5 nM).

PDBbind's pChEMBL values are correctly rounded
(`ingestion/sources/pdbbind/index.py`). ChEMBL's are not always, so pChEMBL
is not used for equality.

**Reproduction.** The 6,108 / 4,729 of the integration report are
reproduced exactly (`followup.json`). They count (ligand copy, endpoint)
pairs, at `identical`, but, unlike the report's text says, **without** the
≥ 95 % identity and no-mutation filter (that filtered count is 5,559, in
`report.json`). Below, everything is counted per PDBbind complex.

## 3. The 77 %, recounted

PDBbind complexes with a PDBbind pChEMBL value and at least one ChEMBL
pChEMBL value of the same endpoint at `identical`:

| | Complexes | Share |
| --- | --- | --- |
| Total | 3,805 | |
| Same pChEMBL (the report's method) | 2,964 | 77.9 % |
| **Same nM value (exact)** | **3,070** | **80.7 %** |
| Within reported precision | 3,225 | 84.8 % |
| Exact, from the same paper | 2,243 | 59 % (73 % of the exact matches) |

141 complexes agree only on the nM value (ChEMBL's rounding), and 35 only on
pChEMBL (the same number at other precision, 6.24 against 6.3 nM). 827 exact
matches come from another ChEMBL document than PDBbind's paper. The number
was published again, or ChEMBL curated it from a paper it doesn't link to the
DOI or PubMed ID of the PDB entry.

## 4. Question 1: where the values differ

### 4.1 The 735 complexes without an exact match

| Why they differ | Complexes |
| --- | --- |
| PDBbind's paper is not in ChEMBL (values from other papers) | 527 |
| No DOI or PubMed ID for the reference entry | 9 |
| Paper in ChEMBL, but no activity of it for this molecule links to the complex | 42 |
| Same paper, same number recorded differently | 39 |
| Same paper, **different number** | 116 |
| Same paper, only other endpoints | 2 |

- **Different papers (536).** This is inter-study variation, not curation.
  Of the 527 whose paper isn't in ChEMBL, 110 are within reported precision
  anyway, 168 within 0.3 log units, 135 within 0.3–1, 97 differ more, and 17
  by a factor of 1000.
- **Paper in ChEMBL, no linked activity (42).** ChEMBL has activities of the
  same molecule from that paper for 18. In 7, PDBbind's number is in the
  paper on a target that doesn't link to the structure, and in 17 it is on
  another compound.

### 4.2 Same paper, all complexes

Counting every complex with linked `identical` ChEMBL activities from its own
paper that disagree, also outside the 3,805 (other endpoints, censored
values), gives 281 complexes:

| Category | Complexes | What it is |
| --- | --- | --- |
| **Different number** | **138** | |
| … one ChEMBL value, a different one | 79 | |
| … several ChEMBL values, none PDBbind's | 28 | the paper reports several conditions or assays |
| … off by 1000× | 22 | unit error on one side |
| … different number and qualifier | 9 | e.g. PDBbind `IC50=7.6uM`, ChEMBL `IC50>50 uM` |
| **Same number, recorded differently** | **100** | |
| … other endpoint label | 44 | e.g. PDBbind Ki, ChEMBL Kd |
| … other precision | 37 | |
| … other qualifier | 16 | `~400 nM` against `=400 nM` |
| … ChEMBL without pChEMBL | 3 | ChEMBL flags "Outside typical range" |
| **Only other endpoints, other numbers** | **43** | |

Of the 138 different numbers:

- 53 differ by 0.3–1 log units, 38 by more (not 1000×), 25 by less than 0.3,
  and 22 by a factor of 1000.
- In 72, PDBbind's number appears elsewhere in the same paper in ChEMBL: for
  another compound, on another (unlinked) target, or as another endpoint. One
  of the two sources assigned the number to the wrong row, or it is a
  coincidence.
- Only 12 of the ChEMBL activities have assay confidence < 8, and 13 a target
  below 95 % identity. Mostly these are clean ChEMBL records.

**Examples** (PDBbind | ChEMBL):

| Complex | PDBbind | ChEMBL (same paper) | Comment |
| --- | --- | --- | --- |
| 4R4T, 4R4O | Kd = 0.55 µM, 1.5 µM | 0.55 nM, 1.5 nM | PDBbind's note says "0.55 ± 0.1 µM"; ChEMBL unit error |
| 3HA6 | IC50 = 2.1 µM | 2.1 nM | 1000× |
| 3FL9 | IC50 = 77.2 mM | 77 µM | probably PDBbind's unit |
| 4ZLZ | IC50 = 100 nM | 100 µM | ChEMBL's assay is cellular (Raji cells) |
| 1KWR | IC50 = 0.25 µM (p 6.60) | "Log IC50 = 6.61" | ChEMBL standardized it to 4·10¹⁵ nM |
| 3M67 | Kd = 0.18 µM (ITC) | 20 nM, 1800 nM | the paper has ITC and thermal shift; PDBbind's note lists both |
| 4NIE | IC50 = 20 nM | IC50 > 25 µM, **EC50** = 20 nM | PDBbind labels the EC50 as IC50 |
| 2C4W | Ki = 20 µM | Kd = 20 µM | same number, other endpoint |
| 2YJX, 2YK9 | IC50 = 7.6, 8.1 µM | IC50 > 50 µM | ChEMBL's assay is cellular (SKBR3) |

**Answer.** Most disagreement (536 of 735) is between papers. Where both use
the same paper, they differ in 138 complexes: about 2 % of the 6,018
complexes whose paper is in ChEMBL. Neither source is consistently right:
there are unit errors on both sides, and different assays picked from the
same paper. Which one is right needs the paper (the CSV gives both values,
the assay description, and the other values of the paper).

## 5. Question 2: agreement with a weak ChEMBL link

**Selection.** A ChEMBL activity *agrees* when it has PDBbind's endpoint,
both values are `=`, and they match within reported precision. A link is
*strong* when the molecule is `identical`, merged identity ≥ 95 %, no
binding-site mutation, the whole site is compared, and all sequences of the
ChEMBL target are matched. Listed are the complexes with at least one agreeing
ChEMBL activity but **no strong agreeing link**. Two kinds of agreeing
activities count:

- **linked** ChEMBL activities, from any paper;
- **unlinked** ones from PDBbind's own paper, whose molecule links to the
  complex's ligand at any level, or with Morgan Tanimoto ≥ 0.6 when it doesn't
  link. Unlinked molecules below that are mostly sibling compounds of the
  series that happen to share the value.

**Result: 4,030 complexes** (9,549 agreeing activities). For 2,853 of them,
the best agreeing activity comes from PDBbind's paper, which makes it very
likely the same measurement.

Best agreeing ChEMBL activity per complex:

| ChEMBL link | Same paper | Other paper |
| --- | --- | --- |
| **Linked, weak molecule, target fine** | | |
| set_subset | 1,391 | 537 |
| scaffold | 261 | 236 |
| stereo_different | 52 | 43 |
| parent | 22 | 19 |
| **Linked, weak target** | | |
| identical | 303 | 153 |
| set_subset | 237 | 94 |
| scaffold / stereo_different / parent | 32 | 95 |
| **Not linked to the complex** (own paper only) | | |
| molecule linked, target not linked | 359 | |
| molecule not linked (Tanimoto ≥ 0.6) | 196 | |
| **Total** | **2,853** | **1,177** |

The status report's high-quality definition (§3.6) accepts `parent` and
`set_subset`, and doesn't ask for complete target matches. By its structural
criteria (level ≤ 3, identity ≥ 95 %, no mutation, whole site), **1,836
complexes (1,288 from the same paper)** have no agreeing link that passes.
Those are the cases that matter for that definition. The CSV marks each row
(`passes_hq_structure`).

### 5.1 Molecule

- **set_subset (1,628 same paper, with or without weak target).** In 1,525
  of the 1,755 same-paper `set_subset` cases (linked or not),
  `subset_direction` is `structure_in_activity`. The CCD component has
  defined stereo, and ChEMBL's molecule has undefined stereo or is a
  racemate. The same paper with the same number supports what the
  high-quality definition already assumes: in practice these are the same
  compound.
- **scaffold (289 same paper).** For 137, the agreeing ChEMBL compound is the
  only molecule in the paper with that number, and 111 of those have
  Tanimoto ≥ 0.7. These are probably the same compound drawn differently in
  the CCD and in ChEMBL (incomplete or covalently modified ligands,
  different tautomer, charge, or ring form), and worth a look as
  molecule-linking cases.
- **molecule not linked (196 same paper, Tanimoto ≥ 0.6).** For 92, it is the
  only molecule in the paper with that number. Same question as for
  scaffold.

### 5.2 Sequence

- **Identical molecule, weak target (303 same paper).** Reasons, more than one
  per case possible:

  | Reason | Complexes |
  | --- | --- |
  | identity 90–95 % | 131 |
  | ChEMBL complex or family target only partly matched | 110 |
  | binding-site mutation | 59 |
  | binding site not completely compared | 30 |

  The structure was crystallized from a mutant or a construct, while the
  activity was measured on the wild type (or the reverse). The value says
  that the difference doesn't matter here, but our quality flags can't know.
- **Target not linked at all (359 same paper, molecule linked; 171 of them
  `identical`).** The best stored BLAST hit between the two targets:

  | Best hit | Complexes |
  | --- | --- |
  | none ≥ 70 % identity and ≥ 50 % coverage | 182 |
  | 70–90 % identity | 159 |
  | ≥ 90 % identity, coverage < 70 % | 18 |

  Examples:
  - **1M2Q** (casein kinase 2): the crystal is maize CK2α, and ChEMBL's
    assay says "maize casein kinase 2", but ChEMBL's target is human CK2α
    (78 % identity). The data are maize on maize; ChEMBL's target assignment
    makes them look like an ortholog.
  - **3VQU**: ChEMBL's assay is "Mps1-mediated p38 MAPK phosphorylation",
    but its target is *Small ribosomal subunit protein eS27* (RPS27, whose
    gene alias is *MPS-1*). The structure's chain links to TTK (Mps1) at
    100 %. This is a ChEMBL target-assignment error.
  - **4OLH**: the assay measures the glucokinase–GKRP interaction, and
    ChEMBL assigns it to glucokinase; the crystal is GKRP (it links to GKRP
    at 100 %). The ligand binds the partner protein.
  - **6DVL** (HDAC6): a zebrafish crystal against a human assay, a genuine
    ortholog gap (no hit ≥ 70 %).
  - **3DPK** (CSF1R): 83 % identity over 99 % coverage, so no link; the
    construct differs from UniProt's sequence.

### 5.3 Per defect: other molecule, site mutation, identity < 95 %

Only linked ChEMBL activities (entry links on the complex's ligand copies)
that agree with PDBbind's value, counted per PDBbind complex
(`weak_link_counts.py` → `weak_link_counts.json`). *Every* means that every
agreeing link of the complex has the defect, so there is no clean
alternative. *Any* means that at least one has it. Identity is never below 90 %
here, because entry links need ≥ 90 %. Pairs below that don't link (§5.2).

| Defect | Same paper: every | Same paper: any | All papers: every | All papers: any |
| --- | --- | --- | --- | --- |
| Complexes with an agreeing link | 4,398 | | 6,378 | |
| Molecule not `identical` | **2,053** (47 %) | 2,443 | 3,019 | 3,770 |
| Binding-site mutation | **120** (2.7 %) | 130 | 218 | 290 |
| Identity 90–95 % | **284** (6.5 %) | 292 | 411 | 488 |

The best molecule level among the agreeing links, for the same paper:

| Best level | Complexes |
| --- | --- |
| identical | 2,345 |
| set_subset | 1,649 |
| scaffold | 313 |
| stereo_different | 60 |
| parent | 31 |

On "any", `scaffold` reaches 1,005 complexes. Most of these also have an
`identical` link, and the scaffold match is a sibling compound with the same
number (exact values only: 509).

The defects overlap. On each complex's cleanest agreeing link from the same
paper:

| Defects of the cleanest link | Complexes |
| --- | --- |
| none | 2,161 |
| molecule only | 1,867 |
| identity < 95 % only | 125 |
| molecule + identity < 95 % | 125 |
| site mutation only | 52 |
| molecule + site mutation | 34 |
| all three | 27 |
| site mutation + identity < 95 % | 7 |

With exact values only (no precision tolerance), the same-paper counts are
nearly the same: 1,997 / 113 / 270 complexes.

### 5.4 Whose error? ChEMBL, PDBbind, PDB, or nobody

For the "every" complexes of §5.3 (2,237 complexes with at least one
defect), each defect of the cleanest same-paper agreeing link is attributed
from evidence in the data (`attribution.py` → `attribution.csv`,
`attribution.json`). Nobody read the papers, so these are evidence-based
attributions, not verified verdicts. The evidence:

- **Molecule:**
  - stereo on both sides (RDKit, CXSMILES stereo groups);
  - InChIKey connectivity, substructure relation, and MCS of the largest
    fragments;
  - the copy's covalent flag and PDBbind's note flags;
  - whether the paper's ChEMBL records contain the crystal compound itself.
- **Mutation:** the mutation named in ChEMBL's assay description, ChEMBL
  variant targets, PDBbind's `[Different protein in assay` flag, and viral
  organisms.
- **Identity:** taxonomy of the crystal chain, of ChEMBL's target, and of
  ChEMBL's assay.

Both sources took the same number from the same paper, so none of these is a
transcription error. What differs is *which molecule or protein* the number is
attached to. ChEMBL describes what was measured. PDBbind attaches the
measurement to a crystal complex, which can contain a different form.

| Attribution | Molecule (2,053) | Site mutation (120) | Identity 90–95 % (284) |
| --- | --- | --- | --- |
| **ChEMBL curation** | 0 | 2 | 1 |
| **PDBbind assignment, flagged by PDBbind** | 1 | 17 | 25 |
| **PDBbind assignment, unflagged** | 17 | 61 | 40 |
| **PDBbind, probably a racemate measured** | 293 | | |
| PDB/CCD side | 91 | | |
| Our pipeline | 88 | | |
| No error (representation) | 1,268 | 32 | 196 |
| Probably coincidence | 56 | | |
| Undetermined (needs the paper) | 239 | 8 | 22 |

**Molecule.**

- **No error, 1,268.**
  - 1,168 `set_subset`: ChEMBL drew the full stereo, but with the chiral flag
    off, which D11 reads as racemic or relative. ChEMBL doesn't use the flag
    that way. Where ChEMBL 37 curates `molecule_dictionary.chirality`, single
    stereoisomers have the flag off 1,611 times and on 1,386 times; racemates
    have it off only 64 times. Sitagliptin, a single enantiomer, is `&1`. So
    these are the same compound, and the difference comes from the D11
    reading. D11 is Accepted, and whether to change it is the owner's decision.
  - 69 covalent: the CCD is the bound form.
  - 31 `parent`: salt or charge form.
- **Probably a racemate measured, 293.** ChEMBL drew no stereo, as it does for
  racemates or unspecified compounds; the crystal shows one enantiomer.
  PDBbind gives the mixture's value to the enantiomer complex, without a flag.
- **Our pipeline, 88 scaffold links.** Same InChI connectivity, but linked
  only as scaffold. 86 are CCD ligands with an explicit, stereo-bearing
  hydrogen on an amidine or guanidine imine. Their `smiles_without_stereo`
  keeps `[H]N=C(N)…`, so the `set_subset` / `stereo_different` comparison
  fails (case 13 in `cases.md`). Over all links, 367 scaffold links connect
  molecules with the same connectivity (297 CCD molecules), and 919 CCD
  molecules have such an imine hydrogen.
- **PDB/CCD side, 91.**
  - 67: the CCD has less stereo than ChEMBL's compound.
  - 24: the CCD is a substructure of ChEMBL's compound (incompletely modelled
    ligand).
- **PDBbind, 18.** In 17, ChEMBL has the crystal compound itself from the
  same paper with another value, and PDBbind's value belongs to a sibling
  compound. One more is flagged by PDBbind (`[Different ligand in assay`).
- **ChEMBL, 0 provable.**
- **Probably coincidence, 56.** Another compound of the series with the same
  value.
- **Undetermined, 239.**
  - 82: ChEMBL has partly drawn stereo.
  - 38: `set_subset` without a direction.
  - **119 real structure conflicts**, where one side is wrong (ChEMBL's
    drawing, or the PDB model and PDBbind's assignment):
    - 59 `stereo_different` (other configuration, e.g. 1N95);
    - 32 one-atom or one-group differences (4GH6: CCD methyl, ChEMBL
      chlorine);
    - 23 where ChEMBL's compound is part of the CCD;
    - 5 others.

**Site mutation.**

- **PDBbind, 78 (65 %).**
  - 52: the assay is on the wild type, and the crystal is an engineered
    mutant (CDK5 D144N, dCK C→S, MMP-12 K241A).
  - 9: ChEMBL's variant is the measured mutant, and the crystal is wild type
    there.
  - 17 of the 78 are flagged by PDBbind (`[Different protein in assay`, e.g.
    HIV protease I84V, 6OXQ).
- **No error, 32.** Viral strain or genotype polymorphisms (HIV RT K103R,
  HCV isolates).
- **ChEMBL, 2.** The assay names the crystal's mutation, but the target is
  wild type.
- **Undetermined, 8.**

**Identity 90–95 %.**

- **No error, 196.** 124 same-species constructs, isoforms, or engineered
  sequences, and 72 viral strains.
- **PDBbind, 65 (23 %).** Measured on one species, crystal from another:
  mostly human assays on rat or mouse crystals. 25 of these are flagged by
  PDBbind.
- **ChEMBL, 1.** The assay names a mutant that ChEMBL didn't record as a
  variant.
- **Undetermined, 22.** ChEMBL doesn't record the assay organism.

**So, within these three groups**, ChEMBL curation errors are rare (3
complexes). Where a curator's choice explains the difference, it is PDBbind
attaching a value measured on another form to the crystal: 18 + 293 +
78 + 65. PDBbind flags only some of them (43). Most of the molecule cases are
not errors at all (D11's chiral-flag reading, covalent forms, salts), or are
our own linking bug. ChEMBL's errors show up elsewhere: as targets that
don't link at all (3VQU, 1M2Q, §5.2), and as the different values of §4.2.

**Answer.** Yes, and often. The largest group is `set_subset`. The value
agreement confirms that it is really the same compound, which supports
treating it as high quality, as the status report already does. The rest
are cases our link-quality flags call poor, although the measurement is
demonstrably the same:

- probable same compounds that link only by scaffold, or not at all;
- mutants and constructs;
- targets that ChEMBL assigned to an ortholog, to the binding partner, or by
  mistake.

ChEMBL's target errors can't be fixed by linking. The rest are candidates
for review cases.

## 6. Consequences

1. **Deduplicating PDBbind against ChEMBL is possible.** Match on paper
   (reference entry's DOI or PubMed ID), molecule, endpoint, and value. 2,243
   complexes have exactly the same measurement from the same paper. The
   integration report's §4.3 and §6 ("Duplicates") should refer to this.
2. **Compare values on `standard_value`, not on `pchembl_value`.** ChEMBL's
   pChEMBL rounding makes equality tests miss 2.7 % of identical numbers.
3. **PDBbind as a check of ChEMBL, and the reverse.** The 138 same-paper
   differences, the 22 unit errors among them, and the target-assignment
   cases (3VQU, 1M2Q, 4OLH) are curation findings, not linking findings. They
   are worth keeping as a list, and possibly reporting to ChEMBL.
4. **Review cases for molecule linking:** same-paper scaffold matches with
   Tanimoto ≥ 0.7 that are the only molecule with that number (111), and
   unlinked look-alikes (92).
5. Nothing here changes an accepted decision. Whether same-paper value
   agreement should override a weak link (e.g. to mark a link as confirmed)
   would be a new decision for `decisions.md`.

## 7. Files

All in `data/builds/pdbbind_chembl_agreement_2026-12-07/`:

- `analysis.py`: the whole analysis. Run it from the repo root with
  `uv run python data/builds/pdbbind_chembl_agreement_2026-12-07/analysis.py`
  (about 1 min). Its working tables `public.pc_*` are dropped at the end.
- `summary.json`: all numbers in this report up to §5.2.
- `weak_link_counts.py` → `weak_link_counts.json` (§5.3).
- `attribution.py` → `attribution.json` and **`attribution.csv`** (§5.4):
  2,237 rows, one per complex, with the cleanest same-paper agreeing link,
  the attribution and evidence per defect, and the stereo, organism, assay,
  and structure data behind it.
- **`values_disagree.csv`** (question 1): 859 rows, one per PDBbind complex
  that is among the 3,805 without an exact match, or whose own paper has
  disagreeing ChEMBL values. Main columns:
  - `category`; `in_77pct_comparison`; `agrees_with_other_chembl_value`
    (an exact match from another paper exists);
  - PDBbind's affinity, note, and reference, the paper's DOI, PubMed ID, and
    ChEMBL document;
  - the closest same-paper ChEMBL value (`doc_closest_*`: activity, published
    value, Δlog, assay and description, confidence, target, identity);
  - `doc_values`: all linked same-paper values of the molecule;
  - `pb_value_in_paper_as_other_endpoint`, `…_for_other_molecule`,
    `…_for_unlinked_target`: where PDBbind's number appears in the paper;
  - the closest ChEMBL value from any paper (`closest_*`).

  Sorted by category, same-paper categories first.
- **`values_agree_weak_link.csv`** (question 2): 9,549 rows, every agreeing
  ChEMBL activity of the 4,030 complexes. Main columns:
  - `rank_in_complex` (1 = strongest link);
  - the values, `same_doc`, and `entry_linked`;
  - `weak_reasons` (e.g. `ligand set_subset; identity 93.9`) and
    `passes_hq_structure`;
  - molecule link level, `subset_direction`, `tanimoto`, InChIKeys and
    SMILES on both sides, and `n_paper_molecules_with_value` (more than 1
    means a coincidence is possible);
  - target name and organism, identity, coverage, compared pairs, site
    counts, and mutations;
  - for unlinked targets, `best_hit_identity` and `best_hit_coverage`;
  - assay, confidence, and description.

  Filter `rank_in_complex = 1` for one row per complex.
