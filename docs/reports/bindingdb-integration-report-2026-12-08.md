# BindingDB integration report, 2026-12-08

What adding BindingDB release 202612 as a third activity source (decision D18)
does to the linked dataset. The data are the same as in the PDBbind report
([`pdbbind-integration-report-2026-12-03.md`](pdbbind-integration-report-2026-12-03.md)):
PDB release 2026-11-26, ChEMBL 37, PDBbind v2020.R1, and the same structure
build. Only the activity side was rebuilt, now with BindingDB, and all link
steps were run again. The numbers are from the second full run of the day,
which reads BindingDB's stereo as absolute (§6). The first run had read
ChemAxon's `|r|` flag as relative stereo. "Before" means the links from ChEMBL and PDBbind in this
run. They are identical to those of 2026-12-03: 2,794,696 ChEMBL links, 186,181
of them high quality, on 15,746 PDB entries. Adding a source changes no other
source's links, because best links are ranked per activity source.

Data: `data/bindingdb/202612/BindingDB_All_202612_tsv.zip`, checked against
BindingDB's MD5 checksum. The scripts and raw output are in
`data/builds/bindingdb_integration_2026-12-08/` (not in git; see §8).

## 1. Summary

- **BindingDB adds activities and some structures.** After leaving out
  BindingDB's 1,658,234 rows imported from ChEMBL, it brings 1,590,196
  activities: 789,910 molecules on 5,729 targets. 94,535 of them link to a
  structure, and 9,948 of them have a high-quality link. The structure gain is
  small compared with PDBbind's +36 %:

  | Subset | PDB entries before | after | gain |
  | --- | --- | --- | --- |
  | All links | 43,733 | 45,142 | +1,409 (+3.2 %) |
  | Specific levels (1–4) | 34,763 | 36,031 | +1,268 (+3.6 %) |
  | High quality (§3.6 of the status report) | 28,393 | 29,595 | +1,202 (+4.2 %) |

  For 2,486 ligand copies, BindingDB is the only source with a best link. For
  2,960 copies, it is the only source with a best link at the `identical`
  level.
- **The pipeline reproduces BindingDB's complexes.** 3,252 of 3,353 BindingDB
  complexes (97 %) link to their own PDB entry, 3,146 of them as `identical`.
  Almost all of the 101 misses are targets below D3's thresholds, which are
  stricter than BindingDB's 85 % identity (§4).
- **More than half of BindingDB's patent data is already in ChEMBL.** ChEMBL
  imports BindingDB's patent curation (ChEMBL source 37, `BINDINGDB`). 875,240
  BindingDB activities (55 %) are the same measurement as a ChEMBL activity:
  same patent, same InChIKey, same type, same value. They are behind 50,077 of the
  94,535 linked BindingDB activities, but alone they add only 4 PDB entries.
  **Owner to decide** whether to leave them out (§5.2).
- **Same paper, two curations.** 1,276 of the 2,708 articles BindingDB curated
  itself (47 %) are also in ChEMBL. Both copies are kept, as decided (§5.1).
- **Stereo is read as absolute, as planned, and ChemAxon's `|r|` flag is
  ignored.** 34 % of BindingDB's stereo SMILES carry `|r|` ("all
  stereocentres relative"). But where the ligand's name has a CIP label, the
  drawing agrees with it for 98.3 % of `|r|` monomers, as often as for the
  others (98.5 %). Reading `|r|` as relative, as the first run did, made
  enantiomers indistinguishable, for example the (R)/(S) pair in 1ZS0/1ZVX
  (case 15). With the absolute reading, `|r|` molecules give 536 `identical`
  links instead of none (§6).

## 2. What was loaded and built

`load bindingdb` read 3,247,008 lines into `bindingdb_staging`, ChEMBL's rows
included. The build left out the 1,658,234 ChEMBL rows and kept 1,588,774
lines, which give 1,590,196 activities: a line can hold several measurements.

| Curation source | Activities | Reactant sets |
| --- | --- | --- |
| US Patent | 1,351,596 | 1,349,546 |
| PubChem | 102,523 | 102,523 |
| Curated from the literature by BindingDB | 95,301 | 91,491 |
| PDSP Ki | 27,538 | 27,538 |
| WIPO | 9,318 | 9,313 |
| D3R | 3,001 | 2,985 |
| CSAR | 818 | 818 |
| Taylor Research Group, UCSD | 101 | 101 |

By endpoint, the activities are:

- IC50: 1,209,773, of which 913,467 have `=`;
- Ki: 211,360;
- EC50: 127,125;
- Kd: 41,223;
- kinetics: 715 (`koff` and `kon`).

296,306 of the IC50 values are censored (`<` or `>`).

Skipped lines (`data/builds/activity/bindingdb_skipped.csv`):

- 2,135 have no measurement;
- 1,881 have a SMILES that doesn't standardize;
- 240 have no linkable part (D12);
- 131 have an invalid chain sequence;
- 72 have no SMILES.

539 monomers have more than one SMILES; the most frequent one is used.

The first full run took 2 h 51 min:

- `build activity`: 113 min;
- `link molecules`: 7 min;
- `link sequences`: 28 min, a new search with 44 chunks. It compared 86,436
  structure sequences with 23,115 activity sequences;
- `link targets`: 18 s. 21,548 of 27,846 activity targets are linked;
- `link entries`: 23 min.

The second run, with absolute stereo, took 2 h 27 min. `link sequences
--reload-only` reused the hits (2 min), because the sequences hadn't
changed.

## 3. Gains

### 3.1 Links

| Source | Entry links | Linked activities | High-quality links | High-quality activities |
| --- | --- | --- | --- | --- |
| ChEMBL | 2,794,696 | 428,844 | 186,181 | 53,562 |
| PDBbind | 136,790 | 16,247 | 52,114 | 15,956 |
| BindingDB | 511,231 | 94,535 | 29,869 | 9,948 |

BindingDB's links by molecule level (best links are counted per source):

| Level | Links | Best links | Ligand copies |
| --- | --- | --- | --- |
| identical | 38,730 | 25,593 | 11,133 |
| parent | 593 | 6 | 110 |
| set_subset | 7,654 | 3,662 | 2,719 |
| stereo_different | 4,026 | 684 | 1,870 |
| scaffold | 460,228 | 96,247 | 16,309 |

High quality uses the definition of the status report. BindingDB, like
PDBbind, has no assay confidence and no validity comment, so only the
structural criteria and a pChEMBL value apply to it. BindingDB's high-quality
links cover:

- 6,066 PDB entries;
- 3,988 CCD ligands;
- 1,337 targets;
- 9,948 activities: 6,166 IC50, 2,544 Ki, 810 Kd and 428 EC50.

The high-quality core of all three sources has 268,164 links: 29,595 PDB
entries, 18,574 CCD ligands, and 79,466 activities.

### 3.2 Which sources give a best link

| Sources with a best link | Ligand copies | PDB entries |
| --- | --- | --- |
| ChEMBL | 35,365 | 12,984 |
| PDBbind | 25,797 | 10,882 |
| ChEMBL + PDBbind | 16,150 | 9,102 |
| BindingDB + ChEMBL + PDBbind | 9,168 | 5,499 |
| BindingDB + ChEMBL | 8,906 | 4,621 |
| **BindingDB** | **2,486** | **1,409** |
| BindingDB + PDBbind | 1,157 | 645 |

BindingDB has a best link for 21,717 ligand copies. 89 % of them already had
one from ChEMBL or PDBbind.

The copies where BindingDB is the only source, by curation source (a PDB entry
can count under several sources):

| Curation source | Copies only via BindingDB | New PDB entries | Copies with a BindingDB best link |
| --- | --- | --- | --- |
| Literature (BindingDB) | 1,494 | 827 | 10,896 |
| US Patent | 742 | 443 | 10,110 |
| D3R | 124 | 81 | 344 |
| PubChem | 113 | 46 | 703 |
| WIPO | 26 | 18 | 187 |
| CSAR | 14 | 14 | 67 |
| PDSP Ki | 9 | 8 | 1,134 |

The literature curation and the D3R/CSAR benchmark sets add the most
structures per activity. The patents bring most of the activities, but they
mostly link to structures that ChEMBL already covers (§5.2).

### 3.3 Binding-site quality of BindingDB's best links

| Level | Best links | With a binding-site mutation | Identity < 95 % |
| --- | --- | --- | --- |
| identical | 25,593 | 2,092 (8.2 %) | 1,445 |
| set_subset | 3,662 | 299 | 234 |
| stereo_different | 684 | 75 | 44 |
| scaffold | 96,247 | 5,256 | 5,345 |

BindingDB gives one sequence per chain, as it was measured, which is often a
construct or a mutant. Linking uses that sequence as given: a named mutation
that is in the sequence shows up as a binding-site mutation if the PDB chain
doesn't carry it. About 600 of the 850 (name, sequence) pairs whose target
name lists a mutation carry all of those mutations in the sequence (D18).

### 3.4 Why most BindingDB activities have no structure

Only 94,535 of the 1,590,196 BindingDB activities (5.9 %) link to a
structure. For ChEMBL the share is 4.0 %. The reason is the chemistry: very
few measured compounds were ever crystallized
(`data/builds/bindingdb_integration_2026-12-08/unlinked.sql`).

| Activity | Activities | Molecules | of which patents | literature |
| --- | --- | --- | --- | --- |
| Molecule not in the PDB, not even its scaffold; target linked | 1,235,877 (77.7 %) | 646,306 | 1,108,730 | 51,861 |
| Neither molecule nor target linked | 135,627 (8.5 %) | 89,972 | 99,784 | 4,625 |
| Target not linked, molecule linked | 21,473 (1.4 %) | 12,147 | 9,075 | 3,427 |
| Both linked, never together in one entry with contact | 102,684 (6.5 %) | 48,265 | 60,757 | 19,076 |
| **Linked, scaffold level only** | 80,320 (5.1 %) | 48,686 | 67,215 | 10,062 |
| **Linked at a specific level (1–4)** | 14,215 (0.9 %) | 5,547 | 6,035 | 6,250 |

- Only 8,043 of the 789,910 BindingDB molecules (1.0 %) are in the PDB at a
  specific level, that is, the same compound, its parent, or a stereoisomer.
  94,451 (12 %) share at least a scaffold with a PDB ligand.
- 85 % of the activities come from patents: new compounds from medicinal
  chemistry series, of which typically one or two examples get a crystal
  structure.
- BindingDB says the same itself. Only 19,457 of the kept reactant sets list
  any PDB entry with their ligand, and 3,353 a complex with their target
  (§4).
- "Both linked, never together" means the molecule is in the PDB only with
  other proteins, or the protein only with other ligands, or the ligand
  doesn't touch the linked chain.

## 4. Validation (D9)

BindingDB's column `PDB ID(s) for Ligand-Target Complex` lists the PDB entries
that contain the *ligand*, whatever the protein (`docs/cases.md` case 14). A
BindingDB complex is therefore taken as an entry that is in that column *and*
in a chain's `PDB ID(s) of Target Chain <n>`.

- 19,457 kept reactant sets list ligand entries. 3,353 of them have a complex
  under that definition, and all 3,353 complexes are on the structure side.
- **3,252 (97.0 %) link to their complex.** 3,146 (93.8 %) link as
  `identical`, and 2,964 (88.4 %) have a best link to it.
- The 101 that don't link:
  - **76: the target doesn't link.** 65 of them align below D3's thresholds:
    orthologs or engineered receptors at 86–89.9 % identity (iNOS, AKR1B1,
    5-HT5A, α1A adrenergic receptor), or fusion constructs and fragments that
    cover 52–56 % of the shorter sequence (NMDA receptor, A2a). 11 have no
    alignment with any chain of the entry, for example D2 receptor in 6VMS,
    and SF3B3 in 7B91, where the ligand binds another subunit. BindingDB
    allows 85 % identity, D3 requires 90 % identity and 70 % coverage, so
    these misses are by design.
  - **13: the molecule doesn't link** to the entry's ligand.
  - **12: both link, but no entry link.** This happens when the ligand copy
    doesn't touch a linked chain. These cases were not examined further.

Validated with the sample before: 363 of 382 (95 %).

## 5. Overlap with ChEMBL

### 5.1 Same article, two curations (kept, as decided)

| BindingDB documents | With DOI or PubMed ID | Also in ChEMBL (DOI or PubMed ID) | BindingDB activities from them |
| --- | --- | --- | --- |
| 13,528 | 3,430 | 1,310 | 57,678 |

Almost all of the overlap comes from the literature curation: 1,276 of 2,708
documents (47 %). The rest are 24 PDSP Ki documents and 10 patents with a DOI.
Both curations of a paper are kept and are told apart by `source`, as decided
for D18. Their values can be compared the same way as PDBbind's against
ChEMBL's
([`pdbbind-chembl-value-agreement-2026-12-07.md`](pdbbind-chembl-value-agreement-2026-12-07.md)).

### 5.2 Patents ChEMBL imported from BindingDB (owner to decide)

Matching documents by patent number, not only by DOI or PubMed ID, shows a
second kind of overlap. ChEMBL 37 has 6,094 patent documents from its source
37, `BINDINGDB` (BindingDB Patent Bioactivity Data). That is BindingDB's own
patent curation, imported into ChEMBL. BindingDB doesn't mark these rows as
`Curation/DataSource = ChEMBL`, because the flow went the other way, so the
D18 rule keeps them.

- 5,986 of BindingDB's 9,057 patents are also in ChEMBL source 37. They hold
  931,561 BindingDB activities.
- **875,240 BindingDB activities (55 % of all BindingDB activities) are the
  same measurement as a ChEMBL activity:** same patent number, same InChIKey,
  same `standard_type`, relation and value. 913,202 match on patent and
  molecule alone.
- 50,077 of the 94,535 linked BindingDB activities (53 %) are such duplicates.
- **They add almost no structures.** Only 14 ligand copies and 4 PDB entries
  have a best link from these duplicates alone. Elsewhere ChEMBL already links
  the same copy with the same value.

This is a different case from §5.1. It is not two curations of one paper but
one curation stored twice, so it counts every such value twice and makes
BindingDB's link counts look larger than they are. Options:

1. **Leave out the BindingDB rows whose patent is in ChEMBL's source 37**, by
   analogy with leaving out BindingDB's ChEMBL rows (D18). The 3,071 patents
   that ChEMBL 37 doesn't have yet would stay. This option is the simplest and
   leaves ChEMBL's links unchanged.
2. Leave out only the rows with the same measurement (875,240). This is more
   precise, but needs a match by molecule and value inside the build.
3. Keep both, as now, and mark the duplicates
   (`measurement_duplicates`, open in `docs/data-model.md`).

My recommendation is option 1. It removes about half of BindingDB's links but
almost none of its gain. The decision belongs to the owner.

## 6. Stereo: ChemAxon's `|r|` flag is ignored

BindingDB writes ChemAxon CXSMILES. The flag `|r|` means "all stereocentres
relative", and 216,992 of the 637,366 non-ChEMBL lines with stereocentres
carry it. RDKit ignores it. The plan of 2026-12-07 read all BindingDB stereo
as absolute. The first full run deviated from the plan: it read `|r|` like
ChEMBL's chiral flag 0 (`&1`, D11). The checks below show that the flag
carries no information in BindingDB, so the second run follows the plan
(D18).

**The drawing matches the name.** The test uses monomers with one
stereocentre whose name carries exactly one R/S label
(`cip_names.py`, RDKit's CIP labeler on the drawn SMILES). The drawn
configuration agrees with the name:

- for 13,963 of 14,201 `|r|` monomers (98.3 %);
- for 25,272 of 25,664 monomers without the flag (98.5 %).

Only 1 % of the `|r|` monomers with stereo say "rel" or "rac" in their name,
the same share as the others. 32 % give an absolute CIP label, also the same
share.

**The relative reading merged enantiomers.** In 1ZS0 and 1ZVX (`docs/cases.md`
case 15), BindingDB has the (R) and (S) enantiomers (Ki 0.6 and 700 nM) as
two `|r|` monomers. Read as relative, both linked to both structures as tied
best links. Read as absolute, each structure links `identical` to its own
enantiomer, in agreement with PDBbind.

**Molecule links of BindingDB molecules** (scaffold links left out), first
run (relative) and second run (absolute):

| BindingDB's flag | Run | identical | parent | set_subset | stereo_different |
| --- | --- | --- | --- | --- | --- |
| `|r|` | relative | 0 | 0 | 883 | 202 |
| `|r|` | absolute | 536 | 2 | 158 | 421 |
| absolute | absolute | 1,645 | 21 | 377 | 859 |
| no stereocentres | absolute | 3,531 | 23 | 1,042 | 45 |

In the first run, the groups were taken from our CXSMILES (`&1`). In the
second, they come from BindingDB's original SMILES, so the `|r|` rows differ
slightly in size.

Once the configuration counts, some of the former `set_subset` links become
`stereo_different`. In those, the PDB entry holds the other enantiomer or
another diastereomer of the compound, as 1ZS0 does for monomer 12072. The
first run's estimate (`stereo.py`, `stereo_linker_first_run.json`) split the
1,085 `|r|` links as follows:

- 520 have the same stereocentres and the same configuration as the PDB
  ligand;
- 331 have the same centres and the other configuration;
- 214 define another set of centres;
- 20 differ in more than stereo.

A note on our stored CXSMILES: RDKit canonicalizes `&1` groups and can write
the other representative of a group, such as D- instead of L-methotrexate.
For a relative group that is correct. But a drawn configuration must be
taken from the InChI or from the source SMILES, never from a stored `&1`
CXSMILES.

**Side effect, as expected when the chiral-flag question was postponed**
(then `todo.md` §1, since fixed by D19): the same compound can be `identical` via BindingDB (absolute)
but `set_subset` via ChEMBL (flag 0). The enantiomer pair of case 15 is
merged on the ChEMBL side.

## 7. Licence

BindingDB's own curation is CC BY 4.0. Its ChEMBL imports are CC BY-SA 3.0
and are left out here. Rows from PubChem, PDSP Ki and CSAR carry no explicit
licence statement: check before publishing exports that contain them. Unlike
PDBbind, nothing forbids redistribution.

## 8. How the numbers were made

- `data/builds/bindingdb_integration_2026-12-08/full_run.sh` and
  `full_run.log`: the first full run (2026-12-08 07:31–10:23, `|r|` relative)
  with `build activity`, `link molecules`, `link sequences` (new search),
  `link targets`, `link entries`. `full_run_absolute.sh` and `.log`: the
  second run (10:38–13:04, absolute, `link sequences --reload-only`). The
  sample run is in `sample_run.*`.
- `analyses.sh` → `analyses_linker.log`: all analyses below on the second
  run. The first run's JSON files are kept as `*_first_run.json`.
- `data/builds/bindingdb_integration_2026-12-08/report.py` →
  `summary_linker.json`: activities by source, curation and endpoint; links by
  level; copies and PDB entries by source; validation; same paper; stereo
  levels; binding-site quality.
- `gains.py` → `gains_linker.json`: PDB entries before/after, high-quality core.
- `stereo.py` → `stereo_linker_first_run.json`: on the first run, what the
  absolute reading would change for `|r|` molecules.
- `cip_names.py` → `cip_names_linker.json`: the drawn configuration against
  the CIP label of the name.
- `misses.sql`: the 101 complexes that don't link, by reason.
- `unlinked.sql`: why BindingDB activities have no entry link (§3.4).
- `patent_overlap.sql`: BindingDB patents in ChEMBL source 37, duplicated
  measurements, and the gains that rest only on them.
- `report.py` and `gains.py` also ran on the 1/10 sample (`linker_sample`,
  files `*_linker_sample.json`) before the full run.
