# Design decisions and open questions

Each decision states the rule that is in force now. Amendments are folded in, and earlier
rules that were replaced are noted under *History*. The numbers of the runs that introduced or
changed a rule are in [`reports/runs.md`](reports/runs.md).

Status values:

- **Accepted**: decided by the project owner. Don't change these without the owner.
- **Proposed**: a default, used until someone decides otherwise.
- **Open**: must be decided before the dependent work starts.

The questions Q1–Q9 of the first review round were answered and folded into the decisions
(question number in brackets). Q10 (`review` codes), Q11 (experimental methods) and Q12
(ChEMBL's import of BindingDB's patents) were decided on 2026-12-15 and folded into D5, D1 and
D18. No question is open.

| | Decision | Status |
|---|---|---|
| D1 | Entries | Accepted |
| D2 | Molecule link types | Accepted |
| D3 | Target links | Accepted |
| D4 | Entry links and the best link | Accepted |
| D5 | Unwanted ligands | Accepted |
| D6a | Database layout | Accepted |
| D6 | Persistence | Accepted |
| D7 | RDKit PostgreSQL cartridge | Proposed, not used |
| D8 | Refresh strategy | Accepted |
| D9 | Validation | Proposed |
| D10 | Core tables per side | Accepted |
| D11 | Molecule representations | Accepted |
| D12 | Counter-ions and unwanted ligands in parts | Accepted |
| D13 | Representations for molecule linking | Accepted |
| D14 | Sample for fast iteration | Accepted |
| D15 | How the BLAST comparison is run | Accepted |
| D16 | Variant targets | Accepted |
| D17 | PDBbind as an activity source | Accepted |
| D18 | BindingDB as an activity source | Accepted in part |
| D19 | Molecule registration | Accepted |
| D20 | Stable public IDs | Accepted |
| D21 | UniProt accessions per public target | Accepted |
| D22 | File exports | Accepted |
| D23 | Every PDB entry with a protein chain | Accepted |
| D24 | The public explorer for many visitors | Accepted |

## Decisions

### D1. Entries: Accepted

- An **activity entry** is a molecule + a measurement + a target.
- A **structure entry** is a molecule + a target + a structure identifier (PDB ID).
- A target is one or more protein sequences.

Details:

- **Activity entries [Q8]:** every activity that could be linked is kept, whatever its
  endpoint, assay type or confidence; filtering happens later. "Could be linked" means its
  compound has a structure that can be registered **and** its target has at least one protein
  sequence. Activities without a molecule, or on targets without a protein sequence (cell
  lines, organisms, …), are not stored. Everything needed about the activity, its assay and its
  document is copied into `linker` (`activity_entry_details`, `activity_assays`,
  `activity_documents`).
- **Structure targets [Q3]:** the target of a PDB entry is **all its protein chains**. PDB
  entries whose protein chains have the same set of sequences share one target. Every PDB entry
  with a protein chain has its target, also one without a usable ligand (D23).
- **Closeness without coordinates:** coordinate files are not downloaded. Closeness comes from
  RCSB's precomputed neighbours (`rcsb_target_neighbors`, polymer residues within about 5 Å of
  the ligand). Per (ligand instance, chain) the minimum distance and the number of neighbouring
  residues are stored (`pdb_staging.ligand_chain_contacts`); per residue
  `ligand_neighbor_residues`. Cutoffs up to 5 Å can be applied in queries; larger ones would
  need coordinates.
- **One entry per ligand molecule** *(Proposed)*: a PDB entry has one structure entry per
  distinct registered ligand molecule; its copies are listed as ligand instances
  (`structure_ligand_instances`). Entry links are made per copy (D4).
- **Experimental methods** (owner, 2026-12-15): structures from all methods (X-ray, cryo-EM,
  NMR, …) are ingested, with method and resolution recorded for filtering. ActivityFinder uses
  X-ray only; a user who wants that filters on the method.

### D2. Molecule link types: Accepted

Levels 1–5 are equalities of representations the builds precompute (D11, D13, D19), level 6 a
fingerprint similarity, between a structure molecule and an activity molecule
(`derived.molecule_links`, types in `derived.molecule_link_types`):

| Level | Type | Rule |
| ---: | --- | --- |
| 1 | `identical` | The whole molecules (salts and isotopes as recorded) have the same registration hash (D19). |
| 2 | `processed_identical` | A pair of linkable parts (mixtures split, isotopes removed, neutralized; D11, D12) has the same registration hash. |
| 3 | `stereo_subset` | Linkable parts with the same stereo-free SMILES, where the enumerated stereoisomers of one are a subset of the other's. Both directions count; `subset_direction` says which (`structure_in_activity`, `activity_in_structure`, `equal`). |
| 4 | `stereo_different` | Linkable parts with the same stereo-free SMILES and any other stereo relation (enantiomers, diastereomers, E/Z isomers, partly overlapping sets). `tautomeric_stereo_only` marks pairs whose stereo differs only at tautomeric atoms and bonds, e.g. (R)/(S)-bupropion (`docs/cases.md` case 17). |
| 5 | `scaffold` | Linkable parts with the same Bemis–Murcko scaffold, if it has at least 7 heavy atoms or is allow-listed [Q7]. |
| 6 | `similar` | Linkable parts whose Morgan fingerprints have a Tanimoto coefficient of at least 0.5 (owner, 2026-12-15). |

- **Most specific type [Q5]:** each molecule pair has one row with its most specific type.
- **Parts:** apart from `identical`, linkable parts are compared; a molecule pair is linked if
  any of their part pairs is. `is_mixture` on the molecule allows filtering.
- **Tautomers and charges [Q6]:** parts are neutralized, and all representations come from
  RDKit's canonical tautomer (D13), so drawings as different tautomers compare equal, also
  where standard InChI keeps them apart (case 16). The InChI takes part in no rule; `same_inchi`
  on each link records whether the compared structures share it.
- **Scaffolds [Q7]:** RDKit `MurckoScaffold` (ring systems with linkers, atom types and bond
  orders kept, no stereo); acyclic parts have none. The cutoff (owner, 2026-12-03) is **at
  least 7 heavy atoms**, or the allow-list `resources/scaffold_allow_list.toml`: `C1CCOCC1`
  (pyranoses) and `C1CCOC1` (furanoses), because Bemis–Murcko reduces every monosaccharide to a
  bare ring. `C1=COCCC1` (DANA, zanamivir) was deliberately left off. The cutoff removes single
  small rings (benzene, pyridine, …), which made up most of the 93 million scaffold links
  without it. Non-sugar molecules with a bare tetrahydropyran or tetrahydrofuran are linked too.
  `link molecules --min-scaffold-atoms N` changes the cutoff at link time (`molecules/scaffolds.py`,
  recorded in `derived.run_info`); no rebuild needed.
- **Similarity** (owner, 2026-12-15): Morgan fingerprints, radius 2, 2048 bits, of each linkable
  part's stereo-free canonical tautomer (`smiles_without_stereo`), so levels 1–4 always have
  Tanimoto 1. Below `scaffold`: similar molecules with the same scaffold stay at level 5. The
  stored floor is **0.5** (chosen by Claude when the feature was built; the owner asked for a
  slider from about 0.5 to 0.9); `link molecules --min-tanimoto` changes it at link time, no
  rebuild needed. A molecule pair keeps its most similar part pair.
- **Tanimoto on every link:** `molecule_links.tanimoto` (and `entry_link_details.tanimoto`) is 1
  at levels 1–4, the compared parts' coefficient at level 5 (any value; NULL where RDKit cannot
  fingerprint a part), at least the floor at level 6. Users filter on it: the explorer's slider
  in steps of 0.1, any value in SQL and the exports.
- **Implementation:** `link molecules` (`linking/molecule_links.py`) runs one SQL statement per
  type, most specific first, with `ON CONFLICT DO NOTHING`. Level 6 is a search in Python
  (`molecules/similarity.py`): fingerprints packed into 32 64-bit words, popcount Tanimoto with
  numpy, the activity side sorted by bit count so that only parts with
  `t·|a| ≤ |b| ≤ |a|/t` bits are compared, in threads.

*History:* until 2026-12-09 `processed_identical` was called `parent` and `stereo_subset`
`set_subset` (renamed by the owner, migration 0016, same IDs and ranks; older documents use the
old names). Before D19, levels 1 and 2 compared canonical CXSMILES and standard InChI. Level 6
and the `tanimoto` column came on 2026-12-15 (migration 0023).

### D3. Target links: Accepted

- Every structure sequence is compared with every activity sequence using BLAST (D15).
- Two targets are linked if at least one sequence pair between them passes the identity rule.
- **Identity rule [Q2]**, over the pair's chained HSPs (below):
  - identity ≥ 90 %;
  - the alignment covers ≥ 70 % of the shorter sequence;
  - E-value ≤ 1e-10;
  - sequences shorter than 30 residues are not compared.
- **Keep everything [Q1]:** every target link that passes is kept, with the number of linked
  sequences on both sides. Choosing among candidates happens per ligand copy (D4).
- **Orthologs and mutants [Q9]** linking through the 90 % rule is intended. Organism and variant
  are recorded on targets, mismatch counts on alignments.
- Structure sequences are the PDB entity sequences (SEQRES); for ChEMBL activities on variants
  the variant sequence is used (D16). Identical sequences are stored once.
- **Chained HSPs** (owner, 2026-12-11; `sequences/hsp_chain.py`). BLAST reports an interrupted
  construct as several HSPs: a GPCR with a fusion partner in a loop, an S1S2 glutamate-receptor
  domain joined by a linker, a kinase without its insert domain. The chain starts with the best
  HSP (bit score) and adds the others, best first, if each has ≥ 70 % identity and is collinear
  with every chained HSP: same order on both sequences, overlapping by at most 50 residues on
  either (BLAST extends an HSP into the inserted partner by up to ~31 residues), not contained
  in one. Merged values: identity = identical / aligned columns, a column counted once where
  HSPs overlap; coverage = the union of the spans; bit score = Σ; E-value = the best HSP's.
  They are stored in `sequence_matches` and used by every later step; `n_chained_hsps`,
  `best_hsp_identity` and `best_hsp_shorter_coverage` keep the best HSP's own values, and
  `sequence_alignments.is_chained` marks the chain. Examples: `docs/cases.md` cases 22–25.

*History:* until 2026-12-11 only the best HSP counted, so such constructs failed the coverage
(9RX1 against the 6H7O β1-adrenergic construct: 64.5 %).

### D4. Entry links and the best link: Accepted

A structure entry and an activity entry are linked only if their molecules are linked **and**
their targets are linked. Implemented in `link entries` (`linking/entry_links.py`); the rules
below were decided by the owner on 2026-12-03 unless noted.

- **Per ligand copy:** every copy (`core.structure_ligand_instances`) gets its own links, because
  the residues around two copies can differ.
- **The ligand must touch a matched chain:** a link needs a linked sequence pair
  (`sequence_matches.is_linked`) between a protein chain the copy touches (RCSB's ~5 Å
  neighbours) and a sequence of the activity's target. Target links only through other chains
  (a nanobody, a fusion partner) are discarded.
- **Binding-site mutations:** the copy's neighbour residues on each touched chain with a linked
  sequence are looked up in the alignment (`btop`, through all chained HSPs; the best HSP decides
  where two overlap) with that chain's best linked activity sequence. A residue is `identical`,
  `substituted` (an `X` on either side counts), `gap` or `unaligned`. Substitutions and gaps are
  mutations, listed as `chain:<structure residue><PDB number><activity residue>` (`-` for a gap).
- **Site outside the match** (owner, 2026-12-11: flag, don't exclude):
  `site_outside_match` is true when none of the copy's protein site residues could be compared
  (`site_coverage` 0), e.g. a ligand of a fusion partner linked through the receptor's sequence
  (case 22). NULL for a copy without protein site residues.
- **Two tables:** `derived.entry_links` (structure entry, ligand copy, activity entry) and the 1:1
  `derived.entry_link_details` with everything about the link, so queries need no joins.
- **All molecule link types**, including `scaffold` with the cutoff of D2 and `similar`.
- **Several sequences only where they belong together:** for PROTEIN COMPLEX, PROTEIN COMPLEX
  GROUP, PROTEIN-PROTEIN INTERACTION, CHIMERIC PROTEIN and PROTEIN NUCLEIC-ACID COMPLEX, each
  touched chain is compared with its best sequence of the target, and the distinct pairs are
  merged as if they were one sequence (`sequences/merge.py`: identity = Σ identical / Σ length,
  bit score = Σ, E-value the weakest; homodimer chains with the same pair count once;
  `compared_pairs` lists them, `best_pair_identity` keeps the strongest). For every other type
  the sequences are alternatives: only the one that fits the binding site best is used
  (`sequences/target_match.py`).
- **Completeness:** `n_matched_structure_sequences` of `n_structure_sequences`,
  `n_matched_activity_sequences` of `n_activity_sequences`, and `site_coverage` (the share of the
  site's protein residues that were compared). Merged identity alone would rank a complex below
  one of its subunits (1O5M, case 2); coverage tells them apart.
- **Best link per ligand copy** (`linking/selection.py`). All links are kept; the best is marked:
  1. **Molecule:** only links at the copy's most specific molecule link type take part.
  2. **Within that level** (ranking "B", owner, 2026-12-15): first the Tanimoto band (the
     coefficient in steps of 0.1, higher first); then the target: higher `site_coverage`; no
     binding-site mutation; more matched activity sequences; higher merged bit score; higher
     merged identity; the more specific target type (SINGLE PROTEIN, PROTEIN COMPLEX, CHIMERIC
     PROTEIN, PROTEIN-PROTEIN INTERACTION, PROTEIN NUCLEIC-ACID COMPLEX, PROTEIN COMPLEX GROUP,
     PROTEIN FAMILY, SELECTIVITY GROUP, others); then the exact coefficient. At levels 1–4
     every coefficient is 1, so there only the target counts. Bands rather than the exact value,
     because a few hundredths say little about a binding mode while the target match does; a
     clearly more similar molecule still wins.
  3. Links still equal share rank 1 (`n_best_targets` counts the targets of rank 1).
     `is_best_link` marks the links of rank 1 at the best molecule level; `target_rank` holds
     the rank there.
  4. **Every level is ranked:** `level_rank` holds the rank of step 2 within each link's own
     level, for every link. A filter on the link type or on the coefficient therefore finds the
     best remaining link again: the most specific remaining level, and in it rank 1. A filter
     at a band edge removes whole bands from the end of the order, so rank 1 survives whenever
     any link of its level does (the explorer's "best links only" does this).
  5. **Per activity source:** steps 1–4 run separately for ChEMBL, BindingDB and PDBbind.
     Ranked together, PDBbind won by construction (its molecule is the CCD component, its target
     the entry's own construct), so it took the best link from copies with a perfect ChEMBL
     match. Leaving a source out therefore changes no other source's best links.

  `link entries --selection-only` re-ranks existing links after a change of these rules. RCSB's
  "ligand of interest" flag and covalent binding are copied for filtering but take no part in
  the ranking: the flag is incomplete, and a cofactor can be the subject of a study.

*History:* until 2026-12-15 step 2 ranked the targets only, `target_rank` was a target's rank
and links at other levels had no rank (`level_rank` came with migration 0023).

### D5. Unwanted ligands: Accepted [Q4]

Ligand codes on the unwanted list don't create structure entries. The list is
[`src/linktothevast/resources/unwanted_ligands.csv`](../src/linktothevast/resources/unwanted_ligands.csv),
started from the ActivityFinder supporting information; its
[README](../src/linktothevast/resources/README.md) explains the status values. Only `exclude`
codes are excluded. The 34 `review` codes stay linkable (owner, 2026-12-15): the component behind
each of them can be a genuine ligand, often not what its category says (`STI` is imatinib,
listed as a purification tag; `BEN` benzamidine and `TOL` tolrestat as solvents; `GSH` and `PYR`
are genuine substrates). D12 applies the list to parts on both sides.

*Proposed:* ligand chemistry comes from the Chemical Component Dictionary (CCD); covalently bound
ligands are included and flagged.

### D6a. Database layout: Accepted

PostgreSQL 18 in Docker (`compose.yaml`).

- **`linker` database:** everything that is joined in SQL, in schemas: the staging schemas
  (`pdb_staging`, `pdbbind_staging`, `bindingdb_staging`, `uniprot_staging`; built by the
  `load` commands), `core` and `derived` (Alembic, `migrations/`), and `ids` (D20, Alembic,
  never truncated by builds).
- **`chembl_<version>` databases:** one per ChEMBL release, restored from EBI's PostgreSQL dump
  by `load chembl`, with the tables moved into topic schemas (`molecule`, `target`, `assay`,
  `activity`, `drug`, `document`, `meta`) and a database `search_path` covering them, so
  unqualified ChEMBL SQL works. B-tree indexes too large for PostgreSQL 12+ are rebuilt as hash
  indexes. ChEMBL is only read by `build activity`, which streams the rows into `linker` with
  `COPY`, so it may live on another server (`CHEMBL_DATABASE_URL`).

Why: PostgreSQL cannot join across databases, and entry linking joins molecule links, target
links and entries. Separate databases are only used for sources read once.

Loads are atomic: into `<schema>_loading` or `chembl_<v>_loading`, renamed after verification.
SQLite remains available offline (`load pdb --sqlite`, `download chembl --format sqlite`).

### D6. Persistence: Accepted (2026-12-15)

Molecule linking and target linking run independently; entry linking joins their results. The
derived tables are rebuilt completely per run. (The scaffold cutoff of D2 keeps the entry links
small enough to store, so no on-demand view is needed.)

### D7. RDKit PostgreSQL cartridge: Proposed, not used

Molecule linking compares precomputed keys and doesn't need the cartridge. Add it only if
substructure or similarity search inside the database becomes a requirement; it needs a custom
PostgreSQL image.

### D8. Refresh strategy: Accepted (2026-12-15)

Rebuild `core` and `derived` for a new set of source releases. `core.build_info` and
`derived.run_info` record what produced the current rows (there is no run history). Public IDs
(D20) carry over between rebuilds. Revisit incremental updates if a full rebuild becomes too
slow (it takes about 5 hours).

### D9. Validation: Proposed

PDBbind and BindingDB pair their activities with PDB complexes themselves. Use those pairs as
ground truth: how many of them the linker recovers from other sources, by molecule link type
and target identity. Since PDBbind and BindingDB are activity sources themselves (D17, D18), a
recovery counts only links to another source's activities (`entry_link_details.activity_source`);
a source's link to its own complex checks the pipeline. Results in
[`reports/pdbbind-integration-report-2026-12-03.md`](reports/pdbbind-integration-report-2026-12-03.md)
and [`reports/bindingdb-integration-report-2026-12-08.md`](reports/bindingdb-integration-report-2026-12-08.md).

### D10. Core tables per side: Accepted

The `core` schema has separate tables for the two sides instead of one shared registry:
`structure_molecules` / `activity_molecules`, `structure_targets` / `activity_targets`,
`structure_sequences` / `activity_sequences`, `structure_entries` / `activity_entries`, with n:m
tables between targets and sequences ([`data-model.md`](data-model.md)). `activity_entries`
holds only the entry; everything else about the activity is in the 1:1 table
`activity_entry_details`.

- **One molecule per registration hash** (D19) per side, and per source on the activity side
  (D17). Source molecules with the same hash are merged; every build reports which
  (`DATA_DIR/builds/<side>/molecule_duplicates.csv`) and which could not be registered.
- **Activity targets:** one per ChEMBL target, plus one per variant sequence (D16), plus
  PDBbind's and BindingDB's (D17, D18).
- **Activity measurements:** all measurement, curation, assay and document fields are copied,
  so filters don't need the ChEMBL database.
- Generated keys (`structure_molecule_id`, …) are stable only within a build; stable IDs are
  D20's.

*Technical:* InChI is computed from the registered structure; metal coordination written as
dative bonds is removed only when the InChI library rejects the molecule
(`molecules/inchi.py`).

*History:* until 2026-12-09 molecules were standardized with `chembl_structure_pipeline` and
deduplicated by standard InChIKey.

### D11. Molecule representations: Accepted

Every molecule gets these representations during `build structure|activity`
([`molecules/representations.py`](../src/linktothevast/molecules/representations.py),
[`molecules/registration.py`](../src/linktothevast/molecules/registration.py)):

- **Mixture annotation:** the molecule is split into disconnected fragments; `is_mixture`,
  `n_fragments`, `n_parts`, `n_organic_parts`. Metals bonded to their ligand (heme, cisplatin)
  stay one fragment.
- **Parts** (`*_molecule_parts`): one row per distinct fragment, with `n_copies`. Organic parts
  are handled separately; inorganic ones (counter-ions, water, metals) are kept and flagged.
  Each part has its isotope labels removed, is neutralized (RDKit `Uncharger`) and gets its own
  registration hash and InChI. The molecule keeps the hash of the whole, unmodified molecule.
- **Canonical CXSMILES with enhanced stereo** for the molecule and each part. Drawn stereo is
  absolute on every side; only ChEMBL's curated `chirality = 0` (racemate) puts the drawn
  centres into an AND group (D19).
- **Bemis–Murcko scaffold** of each part, without stereo; NULL for acyclic parts.

Merged molecules take their representations from one source molecule (the first by source
ID). Representation failures don't drop a molecule; they are reported in
`DATA_DIR/builds/<side>/representation_failures.csv`.

*History:* until D19, ChEMBL's molfile chiral flag decided absolute (`a`) or AND (`&1`) stereo,
and parts were neutralized by `chembl_structure_pipeline`.

### D12. Counter-ions and unwanted ligands in parts: Accepted

Parts that are not the molecule of interest are flagged and excluded from linking
([`molecules/counterions.py`](../src/linktothevast/molecules/counterions.py), flags set during
the build):

- **`is_counterion`:** the part is on `chembl_structure_pipeline`'s salt or solvent list (168
  structures, matched on the InChIKey's connectivity block) **and** the molecule has another
  organic part that is neither listed nor unwanted. A molecule never loses all its parts: TFA in
  a TFA salt is a counter-ion, TFA alone is not.
- **`is_unwanted`:** the part has the structure of a CCD code with status `exclude` (D5), on both
  sides; this also catches codes not on the list that are the same compound (`FLC` = `CIT`).
- **`is_linkable`:** organic (or the molecule has no organic part), has an InChI, and is neither
  of the above. `excluded_as` names the match.
- A molecule without a linkable part is not stored, so it gives no entries; each build lists
  those in `DATA_DIR/builds/<side>/excluded_molecules.csv`.

### D13. Representations for molecule linking: Accepted

So that every link type of D2 is a string comparison in the database:

- **Canonical tautomer:** all SMILES (molecule, parts, stereo-free, stereoisomers, scaffold)
  are written from RDKit's canonical tautomer (`TautomerEnumerator.Canonicalize`), with stereo
  kept through the enumeration (`tautomerRemoveSp3Stereo` and `tautomerRemoveBondStereo` off).
  If the canonical skeleton occurs in several stereo forms, the one closest to the drawing is
  taken (D19). The enumeration is limited to 100 tautomers and 100 transformations
  (`--max-tautomers`, recorded in `build_info`; `link molecules` only links sides built with the
  same limit). A few large molecules then reach a different canonical tautomer than with
  RDKit's default of 1,000. Storing all tautomers was considered and not done.
- **Stereo-free SMILES** per part.
- **Stereoisomers** per part (`*_molecule_part_stereoisomers`): every isomer the stereo
  description allows. Undefined centres and double bonds take both configurations, an AND/OR
  group both relative forms as a unit, absolute centres stay fixed. Parts with more than 1,024
  isomers are not enumerated (`stereo_capped`): they can be `stereo_different` but not
  `stereo_subset`.
- All compared columns have hash indexes.

### D14. Sample for fast iteration: Accepted

`build structure|activity --sample N` builds 1/N of the molecules into `linker_sample`. A
molecule is in the sample if the connectivity block of its *parent* InChIKey falls into bucket 0
of N (MD5, `ingestion/entries.py::sample_condition`): ChEMBL's parent from `molecule_hierarchy`,
the CCD's InChIKey for PDB ligands. A molecule, its salts, stereoisomers and tautomers are in or
out together, so every link up to `stereo_different` survives; scaffold links shrink to about
1/N². The structure side also keeps every PDB entry whose PDB ID falls into the bucket (D23).

**Extras:** every sample build adds the cases in `resources/sample_extras.toml`: whole PDB
entries (structure side), ChEMBL targets with all their activities (activity side), and InChIKey
connectivity blocks added to the bucket on both sides. `build_info` records the sample and the
extras; the link commands refuse sides built with different ones.

### D15. How the BLAST comparison is run: Accepted (2026-12-15)

Implementation of D3 (`sequences/`, `link sequences`, `link targets`; checks and risks in
[`src/linktothevast/sequences/README.md`](../src/linktothevast/sequences/README.md)):

- **Cross-side only:** every structure sequence against every activity sequence; nothing within
  a side.
- **Direction:** the activity sequences (the smaller set) are the BLAST database, the structure
  sequences the queries, in chunks of 2,000.
- **Two levels of thresholds** (`sequences/rules.py`): the search keeps everything down to
  E ≤ 1e-5; a pair is *stored* when its chained alignment reaches 70 % identity over 50 % of the
  shorter sequence; a pair *links* under D3's rule, applied by `link targets`
  (`sequence_matches.is_linked`). So the rule can be relaxed without a new search.
- **Coverage** is the alignment's span on a sequence over that sequence's length, not the
  alignment length. Chaining (D3) runs in Python per chunk on pairs with several HSPs.
- **Fixed `-dbsize`** (1e9 letters), so an E-value means the same in a sample and a full run.
- **Alignments keep BLAST's `btop`**, which reproduces them residue by residue
  (`sequences/btop.py`) for the binding-site comparison.
- **Hit files are cached by content:** FASTA files name each sequence by its MD5, and the run
  directory `DATA_DIR/blast/<fingerprint>/` is named after the BLAST+ version, the parameters and
  both sequence sets. After a rebuild of `core`, `link sequences --reload-only` maps the hits
  onto the new keys.
- **`derived.run_info`** records what produced the derived rows.
- **`core.structure_chains`**: every polymer chain with its sequence, the join from a ligand
  contact (label chain ID) to a `structure_sequences` row.

### D16. Variant targets: Accepted

ChEMBL records assays on mutated proteins with a `variant_id` (`variant_sequences`). On the
activity side:

- **One variant target per variant sequence:** for every ChEMBL target and every distinct
  variant sequence used by one of its assays there is a variant target. Its sequences are the
  original target's with the variant sequence in place of the mutated component (same UniProt
  accession, else the only component; added to a complex if neither applies).
- **Name:** `<pref_name>_variant<n>`, `n` counting 1, 2, … per ChEMBL target in `variant_id`
  order over all assays, so a sample gets the same numbers as the full build. `pref_name` itself
  stays ChEMBL's.
- **Assays move to the variant target.** The original target exists only if some assay without
  a variant uses it.
- **Same sequence, several ChEMBL variants** share one variant target (`chembl_variant_id` the
  smallest, `mutation` lists their names).
- **Variants without a sequence are ignored:** ChEMBL's `UNDEFINED MUTATION` (`variant_id` -1)
  stays on the original target; `activity_assays.chembl_variant_id = -1` identifies its assays.

### D17. PDBbind as an activity source: Accepted

PDBbind's binding data are activity entries next to ChEMBL's, in the same `core.activity_*`
tables. Its structures are the PDB's, already on the structure side.

- **Release:** v2020.R1 (2025; the 19,037 v2020 complexes still in v2024, with updated data),
  the last free release. It needs a registered login, so the owner puts the index package into
  `data/pdbbind/2020/`; `download pdbbind --from PATH` registers it and `load pdbbind` parses it
  into `pdbbind_staging`.
- **Ligand:** the CCD component PDBbind names, registered from the CCD's SMILES as on the
  structure side. Names that are not exactly one CCD code (peptides, `(ABC&DEF)`, `(FMN ox)` with
  a redox state, …) and codes not in the CCD are skipped and reported. An obsolete code is
  replaced by its `replaced_by` code, else skipped.
- **Target:** all distinct protein SEQRES sequences of the PDB entry (D1); `SINGLE PROTEIN` for
  one sequence, `PROTEIN COMPLEX` for several, so D4's rules apply unchanged. Entries with the
  same sequence set share a target, named after the most frequent PDBbind protein name where one
  is given.
- **Activity:** in ChEMBL's fields (`standard_*` in nM, `pchembl_value` only for `=`, ChEMBL's
  unit and endpoint IDs); PDBbind's note is the `activity_comment`.
- **Molecules are not merged across sources:** unique per (`source`, registration hash), so the
  CCD's stereo is never replaced by a ChEMBL record's. `activity_entries.pdbbind_pdb_id`
  identifies a PDBbind entry.
- *Technical (Proposed):* staged and filled inside `build activity` (`--no-pdbbind` leaves it
  out), numbered after ChEMBL's rows. The build records `pdbbind_release` and the PDB release its
  rows came from; linking refuses a structure side from another PDB release. In a sample a
  PDBbind row is kept if its ligand is in the bucket or its PDB entry is an extra.
- **Values on other complexes** (owner, 2026-12-10): a PDBbind value links to other PDB
  entries when molecule and target match, like any activity, and counts as part of
  LinktotheVast (case 21). Only "PDBbind's own" sets (e.g. in the paper's Venn diagram) are
  restricted to PDBbind's curated complexes.
- **Licence:** PDBbind may not be redistributed. Exports, dumps and public explorer views with
  PDBbind rows stay private (D22, D24).

Adding or removing a source changes the activity sequence set, so `link sequences` must search
again (not `--reload-only`). Values PDBbind and ChEMBL took from the same paper appear twice
(`reports/pdbbind-chembl-value-agreement-2026-12-07.md`).

### D18. BindingDB as an activity source: Accepted in part

Decided by the owner (2026-12-07):

- BindingDB's measurements are activity entries next to ChEMBL's and PDBbind's, **without
  BindingDB's rows imported from ChEMBL** (`Curation/DataSource = ChEMBL`, about half the file).
- A paper curated by both keeps both, told apart by `source`.
- **ChEMBL's import of BindingDB's patents is left out of the ChEMBL side** (owner,
  2026-12-15, was Q12): ChEMBL source 37 (`BINDINGDB`, "BindingDB Patent Bioactivity Data") is
  BindingDB's own patent curation. ChEMBL marks every activity, assay and document of it with
  `src_id = 37`, so `build activity` skips those assays
  (`chembl_entries.EXCLUDED_SOURCES`, `build_info.chembl_excluded_sources`). Each measurement
  then appears once, from the group that curated it, the mirror image of the rule above. On the
  2026-12-14 build this removes 2,422,024 ChEMBL activities (1,479,134 of them empty `kon` and
  `k_off` rows; 887,384 are the same measurement in BindingDB) and 616,908 ChEMBL entry links,
  but leaves only 3 ligand copies (3 PDB entries) without a ChEMBL or BindingDB link at levels
  1–4. Lost: the 114 source-37 patents BindingDB 202612 no longer has (89,557 rows), and
  ChEMBL's target curation of the rest (BindingDB's targets are a name plus sequences).

*Proposed (technical):*

- **Download:** the monthly release `BindingDB_All_<YYYYMM>_tsv.zip` (no login), checked against
  BindingDB's `.md5`; `--from PATH` registers an archived file. `load bindingdb` loads the whole
  file, ChEMBL's rows included; the build leaves them out.
- **Licence:** BindingDB's own data CC BY 4.0, its ChEMBL imports CC BY-SA 3.0. Rows from
  PubChem, PDSP Ki and CSAR carry no explicit licence statement.
- **Ligand:** the monomer's SMILES (ChemAxon CXSMILES), stereo read as **absolute**. BindingDB's
  `|r|` flag is ignored, as RDKit does: the drawn configuration agrees with the name's CIP label
  as often with `|r|` as without, and BindingDB names enantiomer pairs written with `|r|` as (R)
  and (S) (case 15, report §6). A monomer with several SMILES takes its most frequent one.
- **Target:** one per (target name, set of distinct chain sequences); `SINGLE PROTEIN` or
  `PROTEIN COMPLEX` as for PDBbind. `mutation` records mutations the name lists; linking uses
  the sequence as given. Sequences with anything but letters are skipped.
- **Activity:** one entry per (reactant set, filled measurement column: `Ki`, `IC50`, `Kd`,
  `EC50` in nM, `koff`, `kon`) in ChEMBL's fields; `bindingdb_reactant_set_id` identifies it.
- **Documents:** BindingDB's curation sets (`BindingDB Entry DOI`) become `activity_documents`
  with DOI, PubMed ID, patent number, authors and year.
- **One build:** inside `build activity` (`--no-bindingdb`), numbered after ChEMBL's and
  PDBbind's rows. In a sample a row is kept if its ligand is in the bucket or its PDB entries
  include an extra.
- **Validation (D9):** BindingDB's `PDB ID(s) for Ligand-Target Complex` lists entries with the
  *ligand*, whatever the protein (case 14); a complex is an entry in that column *and* in a
  chain's `PDB ID(s) of Target Chain`. 97 % of them link (`reports/runs.md`).

Details in
[`reports/bindingdb-integration-report-2026-12-08.md`](reports/bindingdb-integration-report-2026-12-08.md)
(§5.2: the patent overlap; written while ChEMBL's source 37 was still kept).

### D19. Molecule registration: Accepted (2026-12-15, proposed 2026-12-09)

Decided by the owner (2026-12-09): register molecules with RDKit's registration hash (lwreg's
scheme) instead of `chembl_structure_pipeline`; register the whole molecule and each part
without splitting mixtures; keep the canonical tautomer (D13); read ChEMBL stereo as absolute.
The `core` builds use it on the sample and the full data since 2026-12-09/10.

- **Inputs are SMILES on every side:** CCD stereo SMILES (also for PDBbind), BindingDB's
  CXSMILES, and ChEMBL's `compound_structures.canonical_smiles`.
- **Standardization** (`molecules/registration.py`): `RemoveHs` (also hydrogens that define
  C=N stereo, the imine H of case 13), `Normalize`, the charge-balancing `Uncharger`; no fragment
  step, no metal disconnection. InChIs are computed on the drawn form, so ChEMBL's
  `standard_inchi_key` still matches and D12's lists apply.
- **The registered form** is the canonical tautomer, with two refinements:
  - *closest stereo form* (owner, 2026-12-10): a tautomer set can hold the canonical skeleton in
    several stereo forms, because a C=O or C=C that moves across a centre keeps the centre's tag
    while its meaning flips (case 19). Among them, the form with the fewest bond-order, then
    H-count differences from the drawing is taken; remaining ties go to RDKit's canonical
    tautomer, then the alphabetically first SMILES. `Canonicalize` must stay the source of the
    canonical tautomer (`test_tie_break_keeps_rdkit_canonical_tautomer`).
  - *drawn form if the tautomer loses stereo* (owner: keep stereoisomers apart): if the canonical
    tautomer has fewer defined stereo elements than the drawing, the drawn form is hashed
    (`registered_drawn_form`); the skeleton, stereoisomers and scaffold stay the tautomer's
    (case 18).

  `build_info.standardization` names the chain; `link molecules` refuses builds with different
  chains.
- **ChEMBL stereo:** drawn stereo is absolute, like the CCD's and BindingDB's and like ChEMBL's
  own InChIKey. Only the curated `molecule_dictionary.chirality = 0` (racemate) puts the drawn
  centres into an AND group. The molfile chiral flag is stored but not used: ChEMBL documents no
  meaning for it, it follows the depositor, and curated single stereoisomers carry flag 0 more
  often than flag 1. Not addressed: compounds drawn with stereo but meant as racemates without
  `chirality = 0`, and curated single stereoisomers with undrawn centres.
- **Deduplication** by registration hash (migration 0017: `registration_hash` on molecules and
  parts, `tautomer_hash` on parts; the InChIKey is no longer unique).
- **Registry cross-check** (`registry build|compare`, schema `registry`, sample only): lwreg's
  tables plus our source molecules, mixture parts, stereoisomers and scaffolds, compared with
  `derived.molecule_links` (case 17). It agrees on every pair.

Known edge case: BindingDB 704137/704138, an (R)/(S) cyclohexene whose ring double bond the
tautomer rules move, keeps defined stereo but swaps R and S. Run numbers in
[`reports/runs.md`](reports/runs.md).

### D20. Stable public IDs: Accepted (2026-12-15, proposed 2026-12-10)

Decided by the owner: `VASTMOL<n>` (molecules), `VASTTAR<n>` (targets), `VASTACT<n>`
(activities); upper case, no zero-padding, one counter per prefix.

- **Schema `ids`** (migration 0018), never truncated by the builds:
  - `public_molecules`: one row per registration hash, for whole molecules and parts, shared by
    both sides and all sources (an `identical` link joins two rows with the same `VASTMOL`);
  - `public_targets`: one row per set of distinct protein sequences (MD5 of the sorted sequence
    MD5s), shared by structure and activity targets of every source;
  - `public_activities`: one row per source measurement (ChEMBL activity ID, PDBbind complex,
    BindingDB `<reactant_set_id>:<type>`).
- **`core` points to them** (`public_molecule_id`, `public_target_id`, `public_activity_id`); the
  foreign keys point from `core` into `ids`, so `TRUNCATE … CASCADE` never reaches `ids`.
- **Allocation** (`ingestion/public_ids.py`) inside each build: new identities in a fixed order
  with `ON CONFLICT DO NOTHING`; a build that leaves a row without an ID fails.
- **IDs are never deleted or reused.** `ids.public_molecule_sources` keeps each source
  molecule's current `VASTMOL`; a change goes into `ids.public_molecule_changes`, and an unused
  ID gets `replaced_by` when all its source molecules moved to one new ID.
- **Data release label:** `--data-release` (default `YYYY.MM`) in `build_info.data_release` and
  `derived.run_info`. Entry links get no ID (owner): they are cited as PDB ID + ligand copy +
  `VASTACT` + data release.
- **Only the full `linker`'s numbers are public**; `linker_sample` allocates its own.

### D21. UniProt accessions per public target: Accepted (2026-12-15, proposed 2026-12-10)

Asked by the owner: keep every UniProt accession annotated to a target's sequences with its
`VASTTAR`, the PDB side through SIFTS.

- **`ids.public_target_accessions`** (migration 0019): one row per (`VASTTAR`, sequence MD5,
  accession, side, source), with `is_variant`. Each build replaces its side's rows.
- **Activity side:** ChEMBL's component accession and BindingDB's target chain accession
  (SwissProt, else TrEMBL). PDBbind has none; its targets share the structure target's
  `VASTTAR`.
- **Structure side: SIFTS** (`pdb_chain_uniprot.tsv.gz`, the fourth part of a PDB download,
  `download pdb --part sifts`), loaded whole into `pdb_staging.sifts_chain_uniprot`. A sequence
  gets the accessions of every chain with it; a chimera keeps all (2RH1 A: P07550 and T4
  lysozyme P00720). SIFTS is updated weekly without an archive, so it is newer than the PDB
  release.
- **UniProt sequences** (owner: download from UniProt): `download uniprot` reads the accessions
  from the database (so it runs after the builds) and fetches them from UniProt's REST API;
  secondary accessions take the merged entry's sequence, deleted ones their last UniParc
  sequence. `load uniprot` loads them into `uniprot_staging.sequences`. The explorer aligns
  chains with them and lists differences in UniProt numbering; no link rule uses them.

### D22. File exports: Accepted (2026-12-15, proposed 2026-12-11)

Decided by the owner: a ligand-focused and a target-focused export, with and without PDBbind;
the PDBbind variant internal only.

- **Tables** (`export/tables.py`): `ligand_activities` (one row per entry link, scaffold links
  included and filterable by `molecule_link_level`), `pdb_chain_targets` (one row per PDB protein
  chain, ChEMBL or BindingDB target and matched sequence, for every PDB entry with a protein
  chain, `entry_has_ligand`), and lookups `molecules`, `molecule_sources`, `target_sequences`,
  `documents`. Rows refer to each other by public IDs (D20).
- **Format:** Parquet (zstd, column descriptions as metadata) and gzipped TSV per table, a
  `README.md` with the data dictionary generated from the column definitions, and a
  `manifest.json` with row counts and SHA-256. Written to
  `DATA_DIR/exports/linktothevast_<release>_public` or `…_internal-with-pdbbind` as
  `<name>.partial`, renamed when complete.
- **The PDBbind rule** is applied once, to the entry links; the lookups hold only what the
  exported rows reference. The writer checks every row of the public variant and aborts on a
  PDBbind value. Best links are ranked per source (D4), so leaving PDBbind out changes no other
  row.
- **One snapshot** (REPEATABLE READ); builds and links with different data releases are refused.
- **Licence:** the public variant is CC BY-SA 3.0 (ChEMBL's share-alike), with attribution to
  PDB, ChEMBL, BindingDB, SIFTS and UniProt.

A shareable PDBbind-free SQL dump is made by `explorer/deploy/export_shareable.sh`.

### D23. Every PDB entry with a protein chain: Accepted (2026-12-15, proposed 2026-12-12)

Asked by the owner: add all PDB entries, also those without a ligand, so they can be linked to
activity targets.

- **Kept:** every PDB entry with a protein chain that has a SEQRES sequence, with all its chains,
  sequences and its target. `core.structure_pdb_entries` (migration 0022) lists them, with
  `structure_target_id` and `n_structure_entries` (0 for none).
- **Without a usable ligand** means apo structures, entries whose ligands are all unwanted, and
  entries whose ligands can't be registered or have no linkable part. They get target links but
  no structure entries and so no entry links.
- **Sample:** also the entries whose lower-case PDB ID hashes into the bucket
  (`entries.entry_sample_condition`).
- **Not changed:** entries without a protein chain still have no target; sequences under 30
  residues are still not searched.
- `build_info.pdb_entries = all_with_protein` marks builds made with this rule.

### D24. The public explorer for many visitors: Accepted (2026-12-15)

The public explorer was one Streamlit process on a small server. To serve about 1000 visitors
at once, keep Streamlit and scale out on one larger server instead of rewriting it as an API
with a static frontend:

- **Several explorer processes** (`EXPLORER_REPLICAS`) behind Caddy, sticky by cookie, because a
  Streamlit session lives in one process.
- **A PDBbind-free copy for anonymous visitors** (`linker_public`, restored from
  `export_shareable.sh`, opened by `sql/public_db_access.sql`, chosen by
  `EXPLORER_PUBLIC_DATABASES`), so anonymous queries read plain tables. Logged-in users keep
  `linker`. The Tables & SQL page is for logged-in users only.
- **Bounded resources:** caches with `max_entries`; a 30 s statement timeout for anonymous
  visitors on the copy (120 s on the filtering views), except for the cached dashboard
  statistics; a bounded Matomo queue; connection pools sized per replica (no PgBouncer: in
  transaction mode it refuses the per-connection settings the explorer sends).
- **A browser load test** (`explorer/deploy/loadtest/loadtest.py`, Playwright) to size the
  server.

Open: a load test on a staging server, and a per-IP request limit (`caddy-ratelimit`). Details in
`explorer/README.md`, "Many visitors".
