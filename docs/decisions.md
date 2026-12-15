# Design decisions and open questions

Status values:

- **Accepted**: decided by the project owner.
- **Proposed**: a default, used until someone decides otherwise.
- **Open**: must be decided before the dependent work starts.

Questions Q1–Q9 from the first review round have been answered and are folded
into the decisions below, with the question number in brackets.

## Decisions

### D1. Entries: Accepted

- An **activity entry** is a molecule + a measurement + a target.
- A **structure entry** is a molecule + a target + a structure identifier (PDB ID).
- A target is one or more protein sequences.

Details:

- **Activity entries [Q8, revised 2026-12-01]:** every activity that could
  possibly be linked is kept, whatever its endpoint, assay type, or
  confidence, and filtering happens later. "Could be linked" means its
  compound has a structure that can be standardized **and** its target has at
  least one protein sequence. Activities without a molecule, or on targets
  without a protein sequence (cell lines, organisms, …), are not stored (the
  first answer to Q8 kept them too). Everything needed about the activity,
  its assay (description, classification, confidence, …), and its document
  is copied (see `activity_entry_details` in [`data-model.md`](data-model.md)).
- **Structure entry targets [Q3]:** the target is **all protein chains** of the PDB entry.
  For each ligand instance, the chains close to it are recorded separately.
  PDB entries whose protein chains have the same set of sequences share one
  target (2026-12-01). Since D23 (2026-12-12) every PDB entry with a protein chain has its
  target in `core`, also without a usable ligand (`structure_pdb_entries`).
  *Implemented:* coordinate files are not downloaded. Instead, closeness comes
  from RCSB's precomputed neighbours (`rcsb_target_neighbors`): one row per
  polymer residue within about 5 Å of the ligand, with the closest atom pair.
  For each (ligand instance, chain) the minimum distance and the number of
  neighbouring residues are stored (`ligand_chain_contacts`). Cutoffs up to
  5 Å can be applied in queries. Larger cutoffs would need coordinates.
- **One entry per ligand molecule** *(Proposed):* each structure has one structure entry per distinct registered ligand
  molecule. Several copies of the same ligand in one PDB entry belong to a single
  structure entry, which keeps the list of ligand instances.
- **Experimental methods** *(Proposed)*: structures from all methods are ingested, with method and
  resolution recorded for filtering (see Q11).

### D2. Molecule link types: Accepted (revised 2026-12-01, scaffold cutoff 2026-12-03, renamed 2026-12-09)

The link types are `identical`, `processed_identical`, `stereo_subset`,
`stereo_different`, and `scaffold` (table `derived.molecule_link_types`).
Until 2026-12-09 `processed_identical` was called `parent` and
`stereo_subset` was called `set_subset` (renamed by the project owner;
migration 0016, same IDs and ranks; documents written before keep the old
names). Every rule is an equality of representations the builds precompute
(D11, D13, D19), between a structure molecule and an activity molecule. Since
2026-12-09 (D19, sample only so far) the first two types compare RDKit
registration hashes instead of CXSMILES and InChI:

| Type | Rule |
| --- | --- |
| `identical` | The whole molecules (salts and isotopes as recorded) have the same registration hash (D19: canonical-tautomer CXSMILES with stereo groups, plus layers derived from it). Before D19: the same canonical CXSMILES and standard InChI. |
| `processed_identical` | A pair of linkable parts (mixtures split, isotopes removed, neutralized; D11, D12) has the same registration hash. Before D19: the same CXSMILES and InChI. |
| `stereo_subset` | Linkable parts with the same stereo-free SMILES, where the enumerated stereoisomers of one are a subset of the other's. Both directions count; `subset_direction` says which (`structure_in_activity`: the structure's isomers are among the activity's, `activity_in_structure`, or `equal`). |
| `stereo_different` | Linkable parts with the same stereo-free SMILES and any other stereo relation (enantiomers, diastereomers, E/Z isomers, partly overlapping stereo sets). `tautomeric_stereo_only` (2026-12-09) records whether the parts' stereo differs only at tautomeric atoms and bonds (the same tautomer hash v2 layer of the registration, D19), e.g. (R)/(S)-bupropion, whose centre racemizes through the enol; the type stays `stereo_different` (`docs/cases.md` case 17, option 1). |
| `scaffold` | Linkable parts with the same Bemis–Murcko scaffold SMILES, if the scaffold has at least 7 heavy atoms or is allow-listed (sugar rings) [Q7]. |

How the types combine and are computed:

- **Most specific type [Q5]:** each molecule pair has one row, with its most
  specific type in the order `identical` > `processed_identical` >
  `stereo_subset` > `stereo_different` > `scaffold`.
- **Parts:** apart from `identical`, linkable parts are compared; a molecule
  pair is linked if any of their part pairs is, and the matching parts are
  stored. Whether a molecule is a mixture is on the molecule
  (`is_mixture`), for later filtering.
- **Tautomers and charges [Q6, revised]:** parts are neutralized (D11). All
  SMILES are written from RDKit's canonical tautomer (D13), so structures
  drawn as different tautomers compare equal. Standard InChI merges mobile-H
  tautomers by itself; `same_inchi` on each link records whether the compared
  structures share their InChI. Since D19 the InChI is no longer part of any
  rule: tautomers the canonical tautomer merges but InChI keeps apart (case 16)
  are `identical`.
- **Scaffolds [Q7]:** the Bemis–Murcko scaffold (RDKit `MurckoScaffold`, atom
  types and bond orders kept, no stereo) is the full ring system with linkers.
  Parts without rings have no scaffold and get no scaffold links.
- **Scaffold cutoff (decided by the owner, 2026-12-03):** a scaffold gets
  scaffold links only if it has **at least 7 heavy atoms**, or is on the
  allow-list `resources/scaffold_allow_list.toml`: `C1CCOCC1` (pyranoses) and
  `C1CCOC1` (furanoses), because Bemis–Murcko reduces every monosaccharide to
  a bare ring below the cutoff. `C1=COCCC1` (dihydropyran: DANA, zanamivir)
  was considered and deliberately left off. Until then all scaffold links were
  stored: 93.3 million on the full data, 84.5 million through benzene. The
  cutoff removes single small rings (benzene, pyridine, cyclohexane, ...) and
  leaves about 6.6 million scaffold links (7 %), while keeping all but 125 of
  the ~14,200 scaffolds that occur on both sides. The scaffold cannot tell a
  sugar from any other ring of the same atoms, so non-sugar molecules with a
  bare tetrahydropyran or tetrahydrofuran scaffold are linked too.
  `link molecules --min-scaffold-atoms N` changes the cutoff (0 links all);
  `derived.run_info` records the cutoff and the allow-list. The rule is
  applied at link time to the scaffolds on both sides
  (`molecules/scaffolds.py`), so changing it needs no rebuild.
- **Implementation:** `linktothevast link molecules`
  (`linking/molecule_links.py`) runs one SQL statement per type, most
  specific first, into `derived.molecule_links` with `ON CONFLICT DO NOTHING`.

### D3. Target links: Accepted

- Every single sequence is compared with every other sequence using BLAST.
- Two targets are linked if at least one sequence pair between them passes
  the identity rule below.
- **Identity rule [Q2]:**
  - identity ≥ 90 % over the chained HSPs (best HSP only until 2026-12-11; amendment
    below);
  - the alignment covers ≥ 70 % of the shorter sequence;
  - E-value ≤ 1e-10;
  - sequences shorter than 30 residues are not BLASTed.
- **Keep everything [Q1]:** all target links that pass the rule are kept, and
  each records the number of linked sequences on both sides. Finding the
  best-matching target among several candidates is deferred to a later step;
  nothing is filtered or ranked for now.
- **Orthologs and mutants [Q9]:** orthologs and mutants linking through the
  90 % rule is intended. Organism and variant information are recorded on
  targets, and BLAST mismatch counts on alignments.
- **Implementation:**
  - identical sequences are stored once;
  - `blastp` runs all-against-all over the unique sequences, with the BLAST+
    version and parameters recorded per run;
  - structure sequences are the PDB entity sequences (SEQRES);
  - for ChEMBL activities on variants, the variant sequence is used.
- **Amendment: chained HSPs** (decided by the owner on 2026-12-11, `sequences/hsp_chain.py`).
  BLAST reports an interrupted construct as several HSPs. Examples:
  - a GPCR with a fusion partner inserted into a loop aligns before and after the
    insertion;
  - an S1S2 glutamate-receptor domain (two pieces joined by a Gly-Thr linker) aligns to
    both pieces;
  - a kinase without its insert domain aligns on either side of the deletion.

  With the best HSP alone such pairs failed the 70 % coverage (9RX1 against the 6H7O
  β1-adrenergic construct: 64.5 %, `docs/cases.md` case 22). Now:
  - **The chain** starts with the best HSP (bit score) and adds the others, best first,
    if each has ≥ 70 % identity (the storage threshold) and is collinear with every
    chained HSP: in the same order on both sequences, overlapping by at most 50 residues
    on either, and not contained in one. A repeat that aligns twice to the same stretch
    is not chained. The overlap is needed because BLAST extends an HSP into the
    inserted partner while the score holds: 31 residues for the A2a-BRIL fusions (4EIY)
    and for 6OHR (PLD1 with a deleted loop) against rat PLD1. On the full data a limit of 10 linked 4
    more pairs than the best HSP alone would, 30 linked 406, 50 linked 843 and 75 linked
    852.
  - **Merged values:**
    - identity = identical / aligned columns, where a column whose structure or activity
      position a better HSP already aligned is not counted again (from the `btop`), so
      an overlap counts once;
    - coverage = the union of the spans;
    - bit score = Σ;
    - E-value = the best HSP's.

    They are stored in `sequence_matches`, so the storage thresholds (D15), this rule,
    the entry links and the exports all use them. `n_chained_hsps`,
    `best_hsp_identity` and `best_hsp_shorter_coverage` keep the best HSP's own values.
    `sequence_alignments.is_chained` marks the chained HSPs.
  - **Binding-site comparison** (D4) runs through all chained HSPs: a site split by the
    insertion is compared on both sides of it.

  **On the 1/10 sample:**
  - 630 sequence pairs now link that did not before: GluA/kainate S1S2 (best HSP about
    55 % coverage, chained 99 %), Kit without its kinase insert, DDB1ΔBPB, BACE1 isoforms,
    A2a-BRIL, PDBbind constructs;
  - 4 pairs no longer link: the best HSP had 90–92 % identity over 72–83 % coverage,
    the chain 88–90 % over 98–100 %;
  - linked pairs went from 28,179 to 28,805, entry links from 71,281 to 77,082.

  **On the full data** (`linker`, 2026-12-11, `link sequences --reload-only`, `link
  targets`, `link entries`):

  | | before | chained |
  | --- | ---: | ---: |
  | linked sequence pairs | 284,532 | 288,535 (4,049 new, 46 lost) |
  | target links | 552,436 | 559,554 |
  | entry links | 3,447,165 | 3,502,330 |
  | entry links, levels 1–4, without PDBbind | 665,162 | 693,057 |
  | entry links, levels 1–4, all sources | 734,016 | 763,202 |
  | best links | 914,471 | 930,810 |

  Examples (cases 22–25): 9RX1 to the 6H7O β1 construct, 1FTJ to GluA2 (99.2 % over
  98.9 %), 4EIY to A2a (92.7 % over 76.5 %), 1T46 to Kit (98.1 % over 100 %). The 46 lost pairs are borderline: their
  best HSP passed narrowly, and the chain as a whole is just under 90 %.
  `site_outside_match` marks 1,531 links (572 ChEMBL, 11 BindingDB, 948 PDBbind).

### D4. Entry links: Accepted (implemented 2026-12-03)

A structure entry and an activity entry are linked only if their molecules
are linked **and** their targets are linked. Each entry link records:

- the molecule link type;
- the target link (best identity, number of linked sequences);
- whether the matching structure chains are close to the ligand (D1).

**Implementation, decided by the owner on 2026-12-03** (`link entries`,
`linking/entry_links.py`):

- **Per ligand copy:** every copy of the ligand in the PDB entry
  (`core.structure_ligand_instances`) gets its own links, because the
  residues around two copies, and so the binding-site mutations, can differ.
- **The ligand must touch a matched chain:** a link needs a sequence pair
  that passes the identity rule (`sequence_matches.is_linked`) between a
  protein chain the copy touches (`pdb_staging.ligand_chain_contacts`, RCSB's
  ~5 Å neighbours) and a sequence of the activity's target. Target links only
  through other chains (a nanobody, a fusion partner) are discarded; on the
  1/10 sample that removes 44 % of the (copy, activity target) pairs.
- **Binding-site mutations:** the copy's neighbour residues
  (`ligand_neighbor_residues`) on each touched chain with a linked sequence
  are looked up in the best alignment (`btop`) with that chain's best linked
  activity sequence of the target. A residue is `identical`, `substituted`
  (another residue; an `X` on either side counts as a substitution), `gap`
  (no residue in the activity sequence), or `unaligned` (outside the
  alignment or without a position). Substitutions and gaps are binding-site
  mutations, listed as `chain:<structure residue><PDB number><activity
  residue>` (`-` for a gap). Unaligned residues are counted separately.
  Residues on touched chains without a linked sequence are not compared, only
  counted. Since 2026-12-11 the alignment is the pair's chained HSPs (D3 amendment); the
  best HSP decides where two overlap.
- **Site outside the match** (owner decision 2026-12-11: flag, do not exclude):
  `entry_link_details.site_outside_match` is true when none of the copy's protein site
  residues could be compared (`site_coverage` 0), e.g. a ligand of the fusion partner
  linked through the receptor's sequence (9RX1's AmpC ligands, case 22). It is NULL for a
  copy without protein site residues. Such links stay in the data and in the exports
  (`ligand_activities.site_outside_match`); `site_coverage` already ranks them last among
  a copy's targets.
- **Two tables:** `derived.entry_links` holds only the links (structure
  entry, ligand copy, activity entry); `derived.entry_link_details` is a 1:1
  lookup table with everything about a link (identifiers, molecule link,
  identity of the compared sequence pair, binding-site counts and mutations),
  so queries need no joins.
- **Molecule link types:** all types, including `scaffold` (with the cutoff
  of D2).
- **Several sequence pairs, merged** (2026-12-03): when the copy touches
  several chains with linked sequences (a ligand between the subunits of a
  complex target), the distinct pairs are merged as if the matched sequences
  were one (`sequences/merge.py`): `identity` = Σ identical residues /
  Σ alignment length, `bit_score` = Σ bit scores, `shorter_coverage` merged
  likewise, `evalue` the weakest; homodimer chains with the same pair count
  once. The strongest single pair stays visible (`best_pair_identity`,
  `structure_sequence_id`, `activity_sequence_id`), and `compared_pairs` lists
  every chain's pair (`A:P49354 93.1 B:P49356 96.6`).
- **Completeness:** of the query (`n_matched_structure_sequences` of the
  PDB entry's `n_structure_sequences`) and of the target
  (`n_matched_activity_sequences` of its `n_activity_sequences`), plus
  `site_coverage`: the share of the binding site's protein residues that were
  compared (identical, substituted, or gap). Merged identity alone would rank
  a complex below a single subunit (1O5M: 95.0 % merged for farnesyltransferase
  vs 99.7 % for geranylgeranyltransferase I, which shares only the α subunit
  and accounts for 3 of 15 binding-site residues), so coverage is what tells
  them apart (`docs/cases.md`, case 2).
- **Best link per ligand copy** (decided and implemented 2026-12-03,
  `linking/selection.py`). All links are kept; the best is annotated:
  1. **Molecule:** only the links with the copy's most specific molecule link
     type (`identical` > `processed_identical` > `stereo_subset` > `stereo_different` >
     `scaffold`) take part.
  2. **Target:** their activity targets are ranked by higher `site_coverage`;
     no binding-site mutation; more matched activity sequences; higher
     merged `bit_score`; higher merged `identity`; and finally the more
     specific target type: SINGLE PROTEIN, PROTEIN COMPLEX, CHIMERIC
     PROTEIN, PROTEIN-PROTEIN INTERACTION, PROTEIN NUCLEIC-ACID COMPLEX,
     PROTEIN COMPLEX GROUP, PROTEIN FAMILY, SELECTIVITY GROUP, then all
     others. `target_rank` holds the rank (NULL below the best molecule
     level).
  3. Targets that are still equal share rank 1 and are all best
     (`n_best_targets` > 1); in the sample these are the same protein under
     two ChEMBL targets with identical sequences. `is_best_link` marks every
     link (activity entry) of a best target at the best molecule level.
  4. **Per activity source** (decided 2026-12-03, with D17): steps 1–3 run
     separately for ChEMBL and for PDBbind, so a copy can have a best ChEMBL
     link and a best PDBbind link. Ranked together, PDBbind won by
     construction (its molecule is the CCD component, its target the entry's
     own construct with the highest bit score) and took the best link from
     16,641 copies, 7,289 of them with a perfect ChEMBL match. Per source,
     ChEMBL's best links are exactly those without PDBbind.
     `link entries --selection-only` re-ranks existing links after a change
     of these rules.

  The ligand copy's RCSB "ligand of interest" flag and covalent binding are
  copied into `entry_link_details` for filtering, but deliberately do not
  take part in the selection (2026-12-03): the flag is incomplete, and a
  cofactor can be the subject of a study.
- **Several sequences only where they belong together:** for PROTEIN
  COMPLEX, PROTEIN COMPLEX GROUP, PROTEIN-PROTEIN INTERACTION, CHIMERIC
  PROTEIN, and PROTEIN NUCLEIC-ACID COMPLEX, each touched chain is compared
  with its best sequence of the target, so matching several subunits counts.
  For every other type (SINGLE PROTEIN, PROTEIN FAMILY, SELECTIVITY GROUP,
  ...) the sequences are alternatives, not present together: the comparison
  uses the one activity sequence that fits the binding site best
  (`sequences/target_match.py`), so these targets never profit from several
  sequences.

### D5. Unwanted ligands: Accepted [Q4]

Ligand codes on the unwanted list don't create structure entries. The list is
[`src/linktothevast/resources/unwanted_ligands.csv`](../src/linktothevast/resources/unwanted_ligands.csv),
started from the ActivityFinder supporting information. Its
[README](../src/linktothevast/resources/README.md) gives the source and
explains the status values. Codes with status `review` are **not** excluded
until they have been decided (Q10).

*Proposed, from the earlier default:*

- ligand chemistry comes from the Chemical Component Dictionary (CCD);
- covalently bound ligands are included and flagged;
- peptide and oligosaccharide ligands are excluded at first.

### D6a. Database layout: Accepted

PostgreSQL 18 runs locally in Docker (`compose.yaml`). Data is split as follows:

- **`linker` database**: everything that is joined in SQL, in schemas:
  - `pdb_staging`: built by `linktothevast load pdb`;
  - `core` and `derived`: managed by Alembic (`migrations/`);
  - later staging schemas (e.g. `bindingdb_staging`) follow the same pattern.
- **`chembl_<version>` databases**: one per ChEMBL release, restored with
  unchanged data from EBI's PostgreSQL dump by `linktothevast load chembl`, except that
  B-tree indexes too large for PostgreSQL 12+ (ChEMBL 37: `idx_assays_desc`)
  are rebuilt as hash indexes, and that the tables are moved from `public`
  into topic schemas (`molecule`, `target`, `assay`, `activity`, `drug`,
  `document`, `meta`, like the areas of the official ChEMBL schema diagram)
  with a database `search_path` covering all of them, so unqualified ChEMBL
  SQL still works (see `ingestion/README.md`; decided 2026-12-01, to make the
  schema readable in schema browsers). ChEMBL is only read while loading
  `core`, so it may move to another server (`CHEMBL_DATABASE_URL`).

Why: PostgreSQL cannot join across databases without extensions, and entry
linking joins molecule links, target links, and entries. Separate databases
are therefore only used for sources that are read once. Schemas give the same
separation inside `linker` (permissions, `pg_dump -n <schema>`).

Loads are atomic: `load pdb` builds `pdb_staging_loading` and renames it;
`load chembl` restores into `chembl_<version>_loading` and renames it after
verification. SQLite remains available for offline work (`load pdb --sqlite`,
`download chembl --format sqlite`).

Moving ChEMBL rows into `core` will stream them across databases from Python
(`COPY ... TO STDOUT` → `COPY ... FROM STDIN`), or use `postgres_fdw` if that
proves faster.

### D6. Persistence: Proposed

- Molecule linking and target linking run independently. Entry linking joins
  their results.
- Entry links are stored as a table rebuilt per run.
- If scaffold-level links make the table too large, store only the stricter
  types and compute scaffold-level entry links on demand in a view.

### D7. RDKit PostgreSQL cartridge: Proposed, not initially

Key-based molecule linking (D2) runs in Python and doesn't need the cartridge.
Add it later only if ad hoc substructure or similarity search inside the
database becomes a requirement. It needs a custom PostgreSQL image.

### D8. Refresh strategy: Proposed

Rebuild derived tables per source release set, with one `pipeline_run` per
rebuild. Revisit incremental updates once a full rebuild is too slow.

### D9. Validation: Proposed

PDBbind supplies both activity and structure entries and pairs them itself.
Use those pairs as ground truth: report how many PDBbind pairs the linker
recovers from PDB + ChEMBL + BindingDB, broken down by molecule link type and
target identity. Since D17 PDBbind's activities are on the activity side
themselves, so that count must use only links to ChEMBL (and later BindingDB)
activities (`entry_link_details.activity_source`); a PDBbind activity's link
to its own complex is a check of the pipeline, not a recovery.

### D10. Core tables per side: Accepted (2026-12-01)

The `core` schema has separate tables for the structure side and the activity
side instead of one shared registry: `structure_molecules` /
`activity_molecules`, `structure_targets` / `activity_targets`,
`structure_sequences` / `activity_sequences`, `structure_entries` /
`activity_entries`, with n:m tables between targets and sequences (see
[`data-model.md`](data-model.md)). `activity_entries` holds only the entry
(ID, ChEMBL activity ID, molecule, target); all other activity data is in the
1:1 table `activity_entry_details`.

- **Molecules** are, for now, their standard InChI: ChEMBL molfiles and CCD
  stereo SMILES are standardized with `chembl_structure_pipeline`
  (`standardize_molblock`), **without** removing salts or splitting mixtures,
  and the InChI is generated from the standardized molfile. On ChEMBL this
  reproduces ChEMBL's own `standard_inchi_key`.
- **One molecule per InChIKey** per side (per source on the activity side
  since D17), with a new generated key
  (`structure_molecule_id` / `activity_molecule_id`). Source
  molecules sharing an InChIKey are merged; every build reports how many and
  which (`DATA_DIR/builds/<side>/molecule_duplicates.csv`), and which source
  molecules could not be standardized.
- **Activity targets:** one per ChEMBL target, plus one per variant sequence
  (D3, D16).
- **Activity measurements:** the ChEMBL activity ID, with all measurement,
  curation, assay, and document fields copied (ChEMBL is in another database,
  so later filters need them in `linker`).

*Proposed (technical):* the standardizer writes metal coordination (porphyrins,
chlorophylls, cobalamin, ammine complexes) as dative bonds, which the InChI
library's molfile reader rejects. For those molecules the dative bonds are
removed before generating the InChI (standard InChI disconnects metals
anyway). On the CCD this gives every component an InChI; about two thirds of
the affected 388 match the CCD's own InChIKey and the rest differ in E/Z or
H-count details next to the metal.

### D11. Molecule representations: Accepted (2026-12-01)

Every molecule (both sides) gets further representations, computed during
`build structure|activity` from the same standardized molfile its InChI comes
from ([`molecules/representations.py`](../src/linktothevast/molecules/representations.py)):

- **Mixture annotation:** the molecule is split into its disconnected
  fragments; `is_mixture`, `n_fragments`, `n_parts`, and `n_organic_parts` are
  stored on the molecule. Metals bonded to their ligand (heme, cisplatin) stay
  one fragment, although standard InChI writes them as separate components.
- **Parts** (`*_molecule_parts`): one row per distinct fragment, with
  `n_copies`. Every organic part (one containing carbon) is handled
  separately; inorganic parts (counter-ions, water, metals) are kept and
  flagged `is_organic = false`. Each part has all isotope labels removed and
  is neutralized (`chembl_structure_pipeline` `uncharge_mol`), and gets its own
  standard InChI and InChIKey. The molecule row keeps the InChI of the whole,
  unmodified molecule.
- **Canonical CXSMILES with enhanced stereo** for the molecule and each part.
  Standard InChI only expresses absolute stereo, so the stereo groups come from
  the molfile: ChEMBL chiral flag 0 (racemic or relative; 588,510 ChEMBL 37
  compounds with stereocentres) becomes an AND group (`&1`), chiral flag 1 the
  absolute group (`a`). CCD stereo is absolute, so CCD molecules are written
  like chiral flag 1 and the same enantiomer has the same CXSMILES on both
  sides.
- **Bemis–Murcko scaffold** of each part: RDKit `MurckoScaffold`, canonical
  SMILES **without** stereo, NULL for acyclic parts (D2).

*D19 (Proposed, 2026-12-09; the core builds use it since then, run on the
sample only) replaces this: RDKit's registration instead of
`chembl_structure_pipeline` (parts neutralized by RDKit's `Uncharger`),
ChEMBL stereo read as absolute instead of from the chiral flag, and molecules
deduplicated by registration hash instead of InChIKey. Mixture annotation,
parts, CXSMILES and scaffolds stay as described here.*

Molecules merged by InChIKey (by registration hash since D19) take their
representations from one source molecule (the first by source ID). Representation failures do not drop a
molecule; they are reported in `DATA_DIR/builds/<side>/representation_failures.csv`.

### D12. Counter-ions and unwanted ligands in parts: Accepted (2026-12-01)

Parts that are not the molecule of interest are flagged and excluded from all
further processing ([`molecules/counterions.py`](../src/linktothevast/molecules/counterions.py),
flags set during the build):

- **`is_counterion`:** the part is on `chembl_structure_pipeline`'s salt or
  solvent list (`salts.smi`, `solvents.smi`; 168 structures), matched on the
  InChIKey's connectivity block, **and** the molecule has another organic part
  that is neither listed nor unwanted. Like ChEMBL's `get_parent`, a molecule
  never loses all its parts to the list: TFA in a TFA salt is a counter-ion,
  TFA or L-arginine on their own are not.
- **`is_unwanted`:** the part has the structure (full InChIKey, after the same
  isotope removal and neutralization) of a CCD code with status `exclude` on
  the unwanted-ligand list (D5); `review` codes are not used (Q10). This
  applies on both sides and also catches CCD codes that are not on the list
  but are the same compound (`FLC` = `CIT`, `PI` = `PO4`).
- **`is_linkable`:** organic (or the molecule has no organic part at all),
  has an InChI, and is neither of the above. `excluded_as` names the matched
  counter-ion or CCD code.
- A molecule without any linkable part is not stored, so it gives no
  structure or activity entries. Each build lists those source molecules in
  `DATA_DIR/builds/<side>/excluded_molecules.csv`.

### D13. Representations for molecule linking: Accepted (2026-12-01)

So that every link type of D2 is a string comparison in the database, the
builds add ([`molecules/representations.py`](../src/linktothevast/molecules/representations.py)):

- **Canonical tautomer:** all SMILES (molecule, parts, stereo-free, stereoisomers,
  scaffold) are written from RDKit's canonical tautomer, not the tautomer as
  drawn. RDKit's defaults would remove the stereo of every centre a tautomer
  could touch (the alpha carbon of each amino acid, even ibuprofen's centre),
  so `tautomerRemoveSp3Stereo` and `tautomerRemoveBondStereo` are off and
  stereo groups are kept. Only the canonical tautomer is stored; RDKit finds
  it by enumerating tautomers and scoring them. The enumeration is limited to
  100 tautomers and 100 transformations (RDKit's default: 1,000 each), which
  makes it about 4x faster; 3 in 1,500 ChEMBL molecules, all large, then get
  another (still deterministic) canonical tautomer. For such molecules two
  drawings as different tautomers may not reach the same canonical tautomer.
  The limit is configurable per build (`--max-tautomers`, default 100, used
  for both RDKit limits) and recorded in `build_info`; `link molecules` only
  links sides built with the same limit. Storing all tautomers per part, like
  the stereoisomers, was considered and not done (2026-12-01).
- **Stereo-free SMILES** per part (`smiles_without_stereo`).
- **Stereoisomers** per part (`*_molecule_part_stereoisomers`): every isomer
  the stereo description allows, as canonical isomeric SMILES. Undefined
  centres and double bonds take both configurations, an AND/OR group both of
  its relative forms as a unit, absolute centres stay fixed. Parts with more
  than 1,024 possible isomers are not enumerated (`stereo_capped`); they can
  be `stereo_different` but not `stereo_subset`.
- All compared SMILES columns have hash indexes.

### D14. Sample for fast iteration: Accepted (2026-12-01)

`build structure|activity --sample N` builds only 1/N of the molecules, into
a separate database (`linker_sample`), for quick iterations; the full data is
for stress tests. A molecule is in the sample if the first block
(connectivity) of its *parent* InChIKey falls into bucket 0 of N (MD5 hash,
`ingestion/entries.py::sample_condition`): ChEMBL's parent from
`molecule_hierarchy`, the CCD's InChIKey for PDB ligands. So a molecule, its
salts, stereoisomers, and tautomers are in the sample or out of it together,
and every link up to `stereo_different` survives; scaffold links shrink to
about 1/N². `build_info` records the sample, and `link molecules` refuses
sides from different samples.

**Extras** (2026-12-03): on top of the bucket, every sample build includes the
cases listed in `resources/sample_extras.toml`: all ligands of its PDB entries
(structure side), and all activities on its ChEMBL targets, variant assays
included, with their molecules (activity side). It starts with 3QRJ and
CHEMBL1862, the T315I case from the BioChemGraph publication (see
`next-blast-matching.md` §4a). The extras are recorded in `build_info`
(`sample_extras`), and the link commands refuse sides built with different
extras, as with different samples.

### D15. How the BLAST comparison is run: Proposed (2026-12-02)

Implementation of D3 (`sequences/`, `linktothevast link sequences` and
`link targets`; the run book and the risks are in
[`next-blast-matching.md`](next-blast-matching.md)). Verified on the 1/10
sample and run on the full data on 2026-12-03.

- **Cross-side only:** every structure sequence is compared with every activity
  sequence. Comparisons within a side are not run; entry linking does not need
  them.
- **Direction:** the activity sequences (the smaller set) are the BLAST
  database, the structure sequences the queries, in chunks of 2,000.
- **Two levels of thresholds** (`sequences/rules.py`): the search keeps
  everything down to E ≤ 1e-5; a sequence pair is *stored* when its best
  alignment reaches 70 % identity over 50 % of the shorter sequence; a pair
  *links* under the rule of D3 (90 %, 70 %, 1e-10), applied by `link targets`,
  which also records the thresholds and sets `sequence_matches.is_linked`. So
  the rule can be relaxed without a new search.
- **Coverage** is the alignment's span on a sequence (`end - start + 1`) over
  that sequence's length, not the alignment length, which insertions can make
  longer than the sequence. Identity and coverage come from the pair's chained HSPs
  (D3 amendment, 2026-12-11; the best HSP alone before): collinear HSPs only, so two
  domains aligned to the same stretch are not summed. Chaining runs in Python per chunk
  (`search.chain_pairs`) on the pairs with several HSPs; single-HSP pairs stay in SQL.
- **Fixed `-dbsize`** (1e9 letters): an E-value depends on the size of the
  searched database, and without this the threshold of D3 would mean something
  different in a sample build (D14) than in a full one.
- **Alignments are stored with BLAST's `btop` trace-back** and the start
  positions, which reproduce the alignment residue by residue
  (`sequences/btop.py`). Without it, the binding-site comparison would have to
  run BLAST again.
- **Hit files are cached by content, not by build:** FASTA files name each
  sequence by its MD5, and the run directory
  (`DATA_DIR/blast/<fingerprint>/`) is named after a digest of the BLAST+
  version, the parameters, and both sequence sets. A rebuild of `core`
  renumbers the sequences and empties the derived tables, but
  `link sequences --reload-only` maps the existing hits onto the new keys.
- **`derived.run_info`** (`component`, `key`, `value`), like `core.build_info`,
  records what produced the current rows, instead of the `pipeline_runs` table
  of `data-model.md` and a run key on every row: the derived tables are rebuilt
  completely, so there is no history to keep.
- **`core.structure_chains`** (new): every polymer chain of a kept PDB entry
  with the sequence it carries. It is the join from a ligand contact
  (`pdb_staging.ligand_chain_contacts`, by label chain ID) to a
  `structure_sequences` row, which both the "close to the ligand" part of D4
  and the binding-site comparison need.

### D16. Variant targets: Accepted (2026-12-03)

Decided by the project owner. ChEMBL records assays on mutated proteins with a
`variant_id` (`variant_sequences`: mutation, accession, full variant
sequence). On the activity side:

- **One variant target per variant sequence:** for every ChEMBL target and
  every distinct variant sequence used by one of its assays, `activity_targets`
  has a variant target. Its sequences are the original target's with the
  variant sequence in place of the mutated component (same UniProt accession,
  else the only component; added to a complex if neither applies), so the
  variant sequence is in `activity_sequences` and is compared by BLAST.
- **Name:** `<pref_name of the original target>_variant<n>` in
  `activity_targets.name`, with `n` = `variant_number` counting 1, 2, ... per
  ChEMBL target in `variant_id` order. Original targets have ChEMBL's
  `pref_name` as `name`; `pref_name` itself stays ChEMBL's for every target.
  The numbers depend on the ChEMBL release (they are counted over all assays,
  so a sample build gets the same numbers as a full one).
- **Assays move to the variant target:** every assay whose variant has that
  sequence is linked to the variant target only, never to the original target.
  The original target exists only if some assay without a variant uses it.
- **Same sequence, several ChEMBL variants:** they share one variant target
  (`chembl_variant_id` is the smallest of them, `mutation` lists their names).
  In ChEMBL 37 this happens three times: S94A under two accessions for one
  enoyl-ACP reductase, and M75L/M95L and M75A/M95A for ClpP1P2.

- **Variants without a sequence are ignored** (decided 2026-12-03): ChEMBL 37
  has one, `UNDEFINED MUTATION` (`variant_id` -1, 2,499 assays; the protein
  was mutated, but ChEMBL does not say how). Its assays are treated as if they
  had no variant and stay linked to the original target;
  `activity_assays.chembl_variant_id = -1` still identifies them for filtering.

ChEMBL 37: 2,965 (target, variant) pairs with a sequence, about 20,000 assays.

### D17. PDBbind as a second activity source: Accepted (2026-12-03)

Decided by the project owner. PDBbind's binding data become activity entries
next to ChEMBL's, in the same `core.activity_*` tables, so every link step
treats them alike. Its structures are not loaded: they are the PDB's, already
on the structure side.

- **Release:** v2020, the last free release (2021 and later are sold as
  PDBbind+), in its revised form **v2020.R1** (2025, free for registered
  PDBbind+ users: the 19,037 v2020 complexes still in v2024, with updated
  binding data). Downloading needs a registered login, so the owner puts the
  index package into `data/pdbbind/2020/`; `download pdbbind --from PATH`
  copies and hashes its index files and `load pdbbind` parses them into
  `pdbbind_staging`. R1 has one file, `INDEX_general_PL.2020R1.lst` (no -logK
  column, no protein names or UniProt IDs, no refined-set list); v2020's
  `INDEX_general_PL_data` / `_name` / `INDEX_refined_data` are read too.
- **Ligand:** the CCD component PDBbind names, standardized from the CCD's
  SMILES exactly as on the structure side (R1's padded `_Y3`, `__U` are the
  codes `Y3`, `U`). Names that are not exactly one CCD code (`(5-mer)`
  peptides, `(ABC&DEF)`, `(SIA-GAL)`, `(GLA/GLB)`, `(FMN ox)` with a redox
  state, anything else) are **skipped and reported**, as are codes not in the
  CCD. The 14 `FMN ox/sq/hq` lines of R1 stay skipped (decided 2026-12-03):
  the CCD has one FMN for all redox states, so their measurements would look
  like ones on the same molecule.
- **Target:** all distinct protein SEQRES sequences of the PDB entry, the
  structure side's rule (D1). R1 gives no protein names, so its targets have
  no `name`. `target_type` is `SINGLE PROTEIN` for one
  sequence and `PROTEIN COMPLEX` for several (all chains are present
  together), so the target-type rules of D4 apply unchanged.
- **Activity:** PDBbind's measurement in ChEMBL's fields: `type` (Kd, Ki,
  IC50), `relation`, `value`, `units` as published; `standard_*` in nM,
  `pchembl_value` (-log10 molar, two decimals, only for `=`), and ChEMBL's
  `uo_units`, `qudt_units`, `bao_endpoint`. PDBbind's note ("incomplete ligand
  structure", ...) is the `activity_comment`. Fields PDBbind has no value for
  stay NULL (assay, document, ChEMBL IDs, organism, accession).
- **Molecules are not merged across sources** (amends D10): a PDBbind ligand
  and a ChEMBL compound with the same InChIKey are two `activity_molecules`
  rows (unique per `source`, `inchikey`). The CCD's absolute stereo would
  otherwise be replaced by the ChEMBL record's (or the other way round),
  changing link types. Every activity-side row has a `source` (`chembl`,
  `pdbbind`); `activity_entries.pdbbind_pdb_id` identifies a PDBbind entry.
  Sequences are shared between the sources.

*Proposed (technical, 2026-12-03):*

- One build: PDBbind is staged and filled inside `build activity` (it
  truncates all activity tables and its keys are per build); `--no-pdbbind`
  leaves it out. PDBbind's entries and targets are numbered after ChEMBL's, so
  ChEMBL's keys don't change.
- PDBbind entries with the same sequence set share one target, named after
  their most frequent PDBbind protein name. PDBbind's UniProt ID stays in
  `pdbbind_staging`: without a per-chain UniProt mapping it can't select
  chains.
- An obsolete CCD code is replaced by its `replaced_by` code once; without one
  it is skipped (`obsolete_code`). A ligand that is not among the PDB entry's
  ligand instances (remediated codes) is kept and listed in
  `pdbbind_ligand_not_in_entry.csv`. A repeated PDB code keeps its first line.
- The activity build records `pdbbind_release` and the `pdb_release` its
  PDBbind rows were built from; linking refuses a structure side from another
  PDB release.
- In a sample (D14) a PDBbind row is kept if its CCD component's InChIKey is
  in the bucket (the structure side's condition) or its PDB entry is a sample
  extra, so it stays together with its own complex.

v2020.R1 against PDB 2026-11-26 (`load pdbbind`, 2026-12-03): 19,037 lines,
every measurement parsed (16,231 with `=`, 239 with `<`, `<=`, `~`); not
usable: 2,455 peptides, 98 several codes, 14 qualified codes, 131 obsolete
codes without a replacement (mostly the carbohydrate remediation, e.g. `ACR`
in 1AGM), 11 codes not in the CCD, 1 entry no longer in the PDB. About 16,300
remain before standardization; 38 of them name a code that is no longer in
the entry (e.g. 1TYR `REA`, now `9CR`).

Full run on 2026-12-03: 16,263 PDBbind activity entries; results, validation,
and an open side effect on the best-link selection in
[`pdbbind-integration-report-2026-12-03.md`](pdbbind-integration-report-2026-12-03.md).

Consequences: the activity sequence set changes, so `link sequences` must run
a new search (not `--reload-only`); PDBbind's licence does not allow
redistribution, so exports containing PDBbind rows must not be published; many
PDBbind values come from papers ChEMBL also curated, and without document data
they are not deduplicated.

### D18. BindingDB as a third activity source: Accepted in part (2026-12-07)

Decided by the project owner (2026-12-07):

- BindingDB's measurements become activity entries next to ChEMBL's and
  PDBbind's, in the same `core.activity_*` tables, **without BindingDB's
  rows imported from ChEMBL** (`Curation/DataSource = ChEMBL`, 51 % of the
  file): they are ChEMBL's own activities, already in the build.
- A paper curated by both ChEMBL and BindingDB **keeps both** for now; the
  rows are told apart by `source`.
- The chiral-flag question (`todo.md` §1) is **not** fixed with this. BindingDB
  stereo is read as absolute (see below), while ChEMBL's flag-0 compounds stay
  `&1`: the same compound can be `identical` via BindingDB but `set_subset`
  via ChEMBL.

*Proposed (technical, 2026-12-08):*

- **Release and download:** the monthly release `YYYYMM` as
  `BindingDB_All_<YYYYMM>_tsv.zip` from `www.bindingdb.org/rwd/bind/downloads/`
  (no login), checked against BindingDB's published `.md5` next to it besides
  our SHA-256; the newest release is read from the download page.
  `download bindingdb --from PATH` registers an archived release by hand.
  `load bindingdb` parses the whole file into `bindingdb_staging`, ChEMBL's
  rows included ("keep everything"); the build leaves them out.
- **Licence:** data curated by BindingDB are CC BY 4.0, its ChEMBL imports CC
  BY-SA 3.0 (ChEMBL's). Rows from PubChem, PDSP Ki, and CSAR carry no explicit
  licence statement: check before publishing exports that contain them.
  Unlike PDBbind, nothing forbids redistribution.
- **Ligand:** the monomer's `Ligand SMILES`, standardized like every other
  input. Stereo is read as **absolute** (as the plan of 2026-12-07
  expected), like the CCD's. BindingDB writes ChemAxon CXSMILES, and 216,992
  of the 637,366 non-ChEMBL lines with stereocentres in 202612 carry ChemAxon's
  `|r|` flag ("all stereocentres relative"), which RDKit ignores. It is
  ignored here too: where the ligand's name gives a CIP label, the drawn
  configuration agrees with it for 98.3 % of `|r|` monomers and 98.5 % of the
  others (single-centre monomers), and BindingDB names enantiomer pairs
  written with `|r|` as (R) and (S) (`docs/cases.md` case 15). Reading `|r|`
  as relative (the first full run, 2026-12-08) made such pairs
  indistinguishable (report §6). The SMILES is stored as given, flag
  included. A
  monomer written with several SMILES takes its most frequent one. Molecules
  are their own (source `bindingdb`, unique per `source`, `inchikey`, D17).
- **Target:** one per (target name, set of distinct chain sequences), the
  chains as BindingDB gives them (upper-cased). `target_type` is `SINGLE
  PROTEIN` for one distinct sequence and `PROTEIN COMPLEX` for several (all
  chains are present together), so D4's target-type rules apply unchanged.
  `mutation` records the point mutations the target name lists, but linking
  uses the sequence as given: in 202612 about 600 of the 850 non-ChEMBL
  (name, sequence) pairs that name a mutation carry all of them in the
  sequence (in full-length or fragment numbering); the others are wild type,
  numbered differently, or the mutation is on another chain. Sequences with anything but letters (131 lines) are skipped.
- **Activity:** one entry per (reactant set, filled measurement column) —
  `Ki`, `IC50`, `Kd`, `EC50` in nM, `koff` (s-1), `kon` (M-1.s-1) — in
  ChEMBL's fields with ChEMBL 37's identifiers; `pchembl_value` for `=` on
  the four nM types. `activity_entries.bindingdb_reactant_set_id` identifies
  it (not unique: one row per measurement type).
- **Documents:** BindingDB's curation sets (`BindingDB Entry DOI`, about one
  per article or patent) become `activity_documents` rows (`source`
  `bindingdb`) with the article DOI, PubMed ID, patent number, authors, and
  year, so same-paper comparisons with ChEMBL's documents are possible.
- **One build:** staged and filled inside `build activity`, numbered after
  ChEMBL's and PDBbind's rows; `--no-bindingdb` leaves it out. The build
  records `bindingdb_release`. BindingDB doesn't read `pdb_staging`, so
  linking needs no release check for it.
- **Sample (D14):** a row is in the sample if BindingDB's InChIKey of the
  ligand is in the bucket, or the PDB entries BindingDB lists for the complex
  include a sample extra.
- **Validation (D9):** BindingDB's `PDB ID(s) for Ligand-Target Complex` lists
  PDB entries with the *ligand*, whatever the protein (`docs/cases.md` case
  14). A BindingDB complex is an entry in that column *and* in a chain's `PDB
  ID(s) of Target Chain <n>`. On the full data, 3,252 of 3,353 reactant sets
  with one (97 %) link to it, 3,146 as `identical`. Most misses are targets
  below D3's thresholds (BindingDB allows 85 % identity). On the 1/10 sample
  it was 363 of 382 (95 %).

Release 202612 (`load bindingdb`, 2026-12-08): 3,247,008 lines, 1,658,234 of
them from ChEMBL; the others are 1,351,383 US patents, 102,553 PubChem,
93,088 curated from the literature, 27,715 PDSP Ki, 9,953 WIPO, 2,990 D3R, 818
CSAR, 274 from the Taylor group. 11,392 distinct sequences; not usable: 131
invalid sequences, 2,136 lines without a measurement, 75 without SMILES; 6
values not parsed.

Full run 2026-12-08 (`docs/bindingdb-integration-report-2026-12-08.md`):
1,590,196 BindingDB activities, 94,535 of them linked. +1,409 PDB entries with
a link (+3.2 %), +1,202 at high quality (+4.2 %). ChEMBL's and PDBbind's links
are unchanged.

Consequences: the activity sequence set changes, so `link sequences` must run
a new search (not `--reload-only`). Values BindingDB and ChEMBL both took from
one paper appear twice (once per source), as with PDBbind. So do BindingDB's
patent measurements that ChEMBL imported from BindingDB (Q12).

### D19. Molecule registry and ChEMBL stereo without the chiral flag: Proposed (2026-12-09; core builds switched on the sample)

An experiment on the 1/10 sample only (`linker_sample`, branch `lwreg`); the
full `linker` database is unchanged (Alembic 0015, old pipeline's build). Since
the second step (below) the code builds `core` with the registration. Decided by the
project owner (2026-12-09): register molecules with RDKit's registration hash
in lwreg's table layout instead of `chembl_structure_pipeline`; don't split
mixtures, but register the whole molecule and each part; keep the canonical
tautomer (D13); give each entry a scaffold made of its parts' scaffolds; read
ChEMBL stereo as absolute.

*Proposed (technical):*

- **Registry** (`registry build`, schema `registry`, created by our code, not
  Alembic): lwreg 0.2.0's tables (`registration_metadata`, `hashes`,
  `orig_data`, `molblocks`; `hashes.fullhash` unique, `molregno` our key) hold
  whole molecules, parts and scaffolds alike. Our own tables relate them:
  `source_molecules` (each source ID → registered molecule, with InChI and
  ChEMBL's `chirality` and chiral flag), `mixture_parts` (with D12's flags),
  `part_stereoisomers`, `scaffolds` (`part` and `entry`), and
  `structure_properties` (canonical-tautomer CXSMILES, heavy atoms, organic).
  Hashing and standardization run in our worker pool
  ([`molecules/registration.py`](../src/linktothevast/molecules/registration.py));
  lwreg's own `register()` would split mixtures (its `fragment`, `charge` and
  `super` options keep the largest fragment) and is much slower. A registry
  with another standardization, RDKit version, tautomer-hash version or
  tautomer limit is refused unless `--replace`. `molregno`s are stable when
  the command runs again.
- **Standardization:** RDKit `RemoveHs`, also of hydrogens that define
  double-bond stereo (the imine `[H]/N=` of `docs/cases.md` case 13 loses its
  H and its C=N stereo; C=C stereo is kept), `Normalize`, the charge-balancing
  `Uncharger`; no fragment step, no metal disconnection. Parts: isotopes
  removed and neutralized (RDKit's `Uncharger`). The registered form is the
  canonical tautomer (D13 settings), so its `canonical_smiles` layer is the
  canonical-tautomer CXSMILES; the tautomer hash (v2) is a further layer.
  InChIs stay computed on the drawn form, so ChEMBL's `standard_inchi_key`
  still matches and D12's lists (keyed by InChIKey) apply unchanged.
- **Inputs are SMILES on every side:** CCD stereo SMILES (also for PDBbind),
  BindingDB's CXSMILES (explicit stereo groups kept, `|r|` ignored as in
  D18), and ChEMBL's `compound_structures.canonical_smiles` instead of the
  molfile (the same RDKit structure for 5,783 of 5,783 compounds checked).
- **ChEMBL stereo** (revises D11's reading of the chiral flag): drawn stereo is
  **absolute**, like the CCD's and BindingDB's and like ChEMBL's own standard
  InChIKey. Only ChEMBL's curated `molecule_dictionary.chirality = 0` (dosed as
  a racemate) puts the drawn centres into an AND group. The molfile flag is
  read in SQL from the counts line and stored as a column, not used:
  - ChEMBL's molfiles are V2000 without enhanced stereo, and ChEMBL documents
    no meaning for the flag; its pipeline passes the flag through unchanged.
  - Curated single stereoisomers with drawn stereo have flag 0 2,979 times and
    flag 1 2,339 times (morphine, tacrolimus, amphotericin B and ergotamine:
    flag 0). Curated racemates have flag 1 165 times, flag 0 151 times.
  - The flag follows the depositor: the share of flag 1 among compounds with
    drawn stereo is 25 % (literature), 24 % (BindingDB), 6 % (patents),
    77 % (MMV), 92 % (PubChem).
  - `chirality` is curated for about 14,500 compounds only (−1 for 2,883,273
    of 2,897,819), so it is a refinement, not a replacement.
  - Centres without drawn stereo stay undefined and enumerate both
    configurations, as before. ChEMBL compounds drawn with stereo but meant
    as racemates without `chirality = 0` are read as one enantiomer, and
    curated single stereoisomers with undefined drawn centres still enumerate
    them (549 of 5,339 curated single stereoisomers); neither is addressed.
- **Entry scaffold:** the sorted, distinct Bemis–Murcko scaffolds of the
  molecule's parts joined with `.`, registered like any structure.
- **Links compared** (`registry compare`, temp tables only): `identical` =
  same registered molecule, `processed_identical` = a shared linkable part, `tautomer` =
  same tautomer hash but different stereo-free canonical-tautomer SMILES (the
  hash drops the stereo of every atom and bond in a tautomeric system, so it
  must not decide between `stereo_subset` and `stereo_different`), then
  `stereo_subset`, `stereo_different` and `scaffold` as D2.

**Sample run (2026-12-09).** 284,474 source molecules (ChEMBL 198,937,
BindingDB 79,647, PDB 4,634, PDBbind 1,256) give 228,923 distinct molecules,
227,552 parts and 132,384 scaffolds (360,144 structures), no errors, in 14
minutes with 10 workers (13 of them registering). 7,644 source molecules are
mixtures. Results against the current links (`docs/cases.md` case 17):

- The registry finds every current link.
- ChEMBL `set_subset` (1,285): 636 move up (550 `identical`, 86 `parent`),
  all with flag 0; 160 move down to `stereo_different` (ChEMBL drew the
  other enantiomer).
- The imine-H fix turns 38 ChEMBL `scaffold` links into `identical` (22),
  `parent` (6), `set_subset` (4) or `stereo_different` (6). 13 pairs had no
  link at all (ChEMBL 10, BindingDB 3); the 6 that become `identical` are
  imine-H cases (`ALG`, `LVO`, `4HX`, `ZRG`; acyclic `ALG` has no scaffold).
- The `tautomer` level adds nothing on the sample: the canonical tautomer
  already merges every tautomer pair the hash finds.
- PDBbind is unchanged. BindingDB, after a fresh sample activity build
  (2026-12-09, `|r|` read as absolute as in D18; the first comparison ran on
  an older build): 4 of 133 `stereo_subset` links become `identical` (the
  tautomer group of case 16, e.g. `8E1`, `HYM`), 5 `scaffold` links move up
  and 3 pairs without a link appear (imine H); everything else stays.
- `stereo_different` pairs whose stereo differs only at tautomeric atoms
  (option 1 of case 17): 9 in the registry, 7 in `derived.molecule_links`
  (the registry also removes the imine H).

**Second step (2026-12-09, owner: "option B"): the `core` builds register.**
Instead of only comparing, the builds and `link molecules` now use the registration:

- `build structure|activity` register every source molecule
  (`registration.build_record` in the worker pool; a molecule without an InChI
  counts as not registered); `chembl_structure_pipeline` is used only for its
  salt and solvent lists (D12), whose keys are also computed by the registration.
  `molecules/standardize.py` and the molfile path of `representations.py` are gone.
- ChEMBL is read from `canonical_smiles` with `chirality` (kind
  `chembl_racemic_smiles` for `chirality = 0`); the molfile is no longer copied.
- Molecules are **deduplicated by registration hash** (per source on the activity
  side), not InChIKey. Migration 0017 adds `registration_hash` to
  `*_molecules` (unique per side or source) and `registration_hash` (indexed) and
  `tautomer_hash` to `*_molecule_parts`; the InChIKey is no longer unique (a
  racemate and one enantiomer share it). `build_info.standardization` records the
  chain; `link molecules` refuses builds without it or with different ones
  (`MUST_MATCH`).
- `link molecules`: `identical` = same molecule hash, `processed_identical` = same
  part hash (D2); InChI only fills `same_inchi`. `tautomeric_stereo_only` compares
  the parts' tautomer layers in SQL (it ignores stereo groups only where the
  centre is tautomeric).
- Part stereo-free SMILES are the registration's no-stereo layer; CXSMILES,
  stereoisomers and scaffolds come from the same canonical tautomer as before.

Sample rebuild (structure 19 s, activity 16 min with 10 workers, link molecules
3 s; links compared by source IDs with the previous build):

| | before | after |
| --- | ---: | ---: |
| `identical` | 3,026 | 3,603 |
| `processed_identical` | 125 | 209 |
| `stereo_subset` | 1,420 | 652 |
| `stereo_different` | 722 | 872 |
| `scaffold` | 78,286 | 78,393 |
| `tautomeric_stereo_only` | 7 | 11 |
| entry links | 71,242 | 71,281 |

- No pair loses its link. ChEMBL: 552 `stereo_subset` → `identical`, 84 →
  `processed_identical`, 167 → `stereo_different` (the stereo rule), 21
  `stereo_different` → `stereo_subset` (CCD ligands with an undefined centre and
  ChEMBL compounds drawn fully with flag 0: before an AND group partly outside the
  CCD's set, now one isomer inside it), 38 `scaffold` links move up (imine H),
  10 new pairs. BindingDB: 4 `stereo_subset` → `identical` (case 16), 5 `scaffold`
  up, 3 new. PDBbind: unchanged except `DOU` → `APC`, two CCD codes with one InChIKey
  that the old dedup merged (now `stereo_subset`; `APC` → `APC` stays `identical`).
- Deduplication: 932 activity hashes are shared by 1,970 source molecules (the old
  InChIKey dedup merged most of them too); 93 of these groups have different
  InChIKeys. 10 are tautomers that standard InChI keeps apart (case 16). **83 differ
  only in the InChIKey's stereo layer: the canonical tautomer moves a double bond
  and drops the stereo on it**, so E/Z isomers or enantiomers become one molecule:
  Z/E 5-benzylidene thiohydantoins (CHEMBL1956800, CHEMBL3623270), Z/E
  dehydroamino-acid amides (CHEMBL1419423, CHEMBL1560234), and deuterated (R)/(S)
  bupropion (CHEMBL5219205, CHEMBL5220856, where the deuterium is there to slow
  racemization). The old rule kept them apart through the InChI. Among links this
  shows in only 8 `identical` links with different InChIs, all tautomer cases like
  case 16 (`8E1`, `HYM`, `XIN`, `ENS`, `SNJ`, `A1CBY`, `5BM`). Resolved by the
  third step below.
- `registry compare` on the rebuilt sample agrees with `derived.molecule_links` on
  every pair but 2: `Y60` ((R)-bupropion) against the merged deuterated (R)/(S)
  bupropions (CHEMBL5219205/CHEMBL5220856 with CHEMBL5220410/CHEMBL5219762). Their
  whole molecules share a hash (stereo lost), but their parts (deuterium removed)
  keep it, and `core` stores only the representative's part, (S): `stereo_different`
  in `core`, `processed_identical` in the registry. The same cause as above
  (resolved by the third step).

**Third step (2026-12-09): the drawn form when the canonical tautomer loses
stereo.** The owner chose to keep stereoisomers apart. Each molecule and each part
is registered on its canonical tautomer unless that tautomer has fewer defined
stereo elements than the standardized drawn form (`Chem.FindPotentialStereo`,
counting `Specified` elements); then the drawn form is hashed
(`registered_drawn_form` on molecules and parts, `STANDARDIZATION` ends in
`|drawn_if_tautomer_loses_stereo`). The skeleton (`smiles_without_stereo`,
stereoisomers, scaffold) and `tautomer_hash` stay the canonical tautomer's, so the
stereo levels compare as before. Migration 0017 was amended (the sample got the
column by hand). Sample rebuild, compared with the second step:

| | second step | third step |
| --- | ---: | ---: |
| `identical` | 3,603 | 3,597 |
| `processed_identical` | 209 | 211 |
| `stereo_subset` | 652 | 667 |
| `stereo_different` | 872 | 874 |
| `scaffold` | 78,393 | 78,433 |
| `tautomeric_stereo_only` | 11 | 13 |
| entry links | 71,281 | 71,281 |

- Activity merges: 839 hashes shared by 1,781 source molecules; 5 with different
  InChIKeys (was 93): 4 tautomers as in case 16, and BindingDB 704137/704138, an
  (R)/(S) cyclohexene where the tautomer rules shift the ring double bond, so the
  centre keeps defined stereo but R becomes S. The count check can't see that;
  it is a known edge case. Structure side: 14 merged hashes, all with one
  InChIKey (CCD SMILES without stereo).
- Links by source pair: 13 `identical` and 1 `processed_identical` become
  `stereo_subset` (equal sets): `100`, `5BM` (3), `7YY` (3), `8E1` (2), `ENS`,
  `HYM`, `MQY`, `OLP`, `XIN`, ligands with stereo at a tautomeric bond that are now
  hashed as drawn on one or both sides (case 18). Bupropion: `Y60` ↔ deuterated (R) is
  `processed_identical`, deuterated (S) `stereo_different`. The other count changes
  come from the split molecules (more rows for the same source pairs).
- Entry links 71,281 (`identical` 41,229, `processed_identical` 1,339,
  `stereo_subset` 6,348, `stereo_different` 3,819, `scaffold` 18,546); best links
  37,228.
- `registry compare` agrees with `derived.molecule_links` on every pair
  (`tautomeric_stereo_only` 13 = 13). Registry: 229,091 molecules, 227,717 parts,
  132,387 scaffolds, no errors, registration 799 s.

**Full run (2026-12-09).** The full `linker` was migrated (0015 → 0017) and
rebuilt with the third step's registration: `build structure` 2 min 41 s,
`build activity` 2 h 54 min (registration of 2,734,237 activity source molecules
2 h 19 min with 10 workers; 113 min before D19), `link molecules` 9.5 min,
`link sequences` 28 min (a new BLAST search: the activity sequence set changed with
the kept activities, 86,435 × 23,115 sequences), `link targets` 16 s, `link entries`
26 min; 4 h 1 min in all. Target links are unchanged (552,436).

| | molecules before | after |
| --- | ---: | ---: |
| structure | 47,338 | 47,350 |
| ChEMBL | 1,921,215 | 1,920,741 |
| BindingDB | 789,910 | 790,069 |
| PDBbind | 12,520 | 12,522 |

Molecule links (ChEMBL / BindingDB / PDBbind; before with the old names):

| | before | after |
| --- | --- | --- |
| `identical` | 11,918 / 5,712 / 12,508 | 17,469 / 5,793 / 12,513 |
| `processed_identical` (`parent`) | 1,283 / 46 / 2 | 2,108 / 47 / 2 |
| `stereo_subset` (`set_subset`) | 12,723 / 1,577 / 43 | 5,416 / 1,545 / 39 |
| `stereo_different` | 5,134 / 1,325 / 1,052 | 6,523 / 1,332 / 1,058 |
| `scaffold` | 6,620,202 / 1,053,675 / 228,376 | 6,618,680 / 1,053,745 / 228,658 |

By (CCD code, source molecule) pair, 46,219 of the 54,293 non-scaffold pairs keep
their type (54,927 after). The stereo rule moves ChEMBL `stereo_subset` pairs to
`identical` (5,432), `processed_identical` (777) and `stereo_different` (1,549), as
the sample predicted at about ten times the scale; 208 `stereo_different` become
`stereo_subset`; 656 pairs are new (367 `identical`) and 22 drop to `scaffold` or no
link.

| entry links | all, before | after | best, before | after |
| --- | ---: | ---: | ---: | ---: |
| `identical` | 483,266 | 588,716 | 293,094 | 363,624 |
| `processed_identical` | 11,571 | 15,106 | 1,003 | 1,880 |
| `stereo_subset` | 198,670 | 89,013 | 112,574 | 27,639 |
| `stereo_different` | 35,485 | 41,181 | 7,165 | 6,215 |
| `scaffold` | 2,713,725 | 2,713,149 | 522,763 | 515,113 |

3,447,165 entry links; 914,471 best links for 99,184 ligand copies (ChEMBL 720,556,
BindingDB 126,059, PDBbind 67,856).

Merges by registration hash: on the structure side 168 hashes are shared by 344 CCD
codes, 22 with different InChIKeys; on the activity side 8,904 by 18,924 source
molecules, 455 with different InChIKeys. Most of the latter differ in the InChIKey's
first block: tautomers standard InChI keeps apart (keto/enol, CHEMBL1337 with
CHEMBL23996 and CHEMBL4567229; oxime/nitroso, CHEMBL1420 with CHEMBL4303284; `5XT`
with `7FY`, `A1BT4` with `YYI`), as intended (case 16). 15 groups (2 structure, 13
activity) differ only in the stereo layer; 14 of them are stereoisomers the canonical
tautomer merged (`docs/cases.md` case 19, fixed by the fourth step below).

**Fourth step (2026-12-10, owner: "fix it as proposed"; sample only): the stereo
form closest to the drawing.** With D13's settings (stereo kept through the
enumeration) a tautomer set can hold the canonical skeleton in more than one stereo
form: a C=O or C=C that moves across or around a centre keeps the centre's tag,
whose meaning flips (case 19). RDKit then breaks the tie alphabetically, so two
stereoisomers get one form. `representations.canonical_tautomer` now keeps
`TautomerEnumerator.Canonicalize`'s canonical tautomer and, only for molecules with
defined stereo, enumerates once more and collects the tautomers with the canonical
skeleton (same SMILES without stereo). If they come in more than one stereo form, it
takes the one closest to the standardized drawn form: fewest bonds whose order
differs, then fewest atoms whose H count differs (tautomers keep the input's atom
numbering); remaining ties go to RDKit's canonical, then the alphabetically first
SMILES. `STANDARDIZATION` reads
`…|canonical_tautomer(closest_stereo_form)|drawn_if_tautomer_loses_stereo`, so
`link molecules` refuses a build from before. The third step's drawn-form fallback
stays.

`Canonicalize` must stay the source of the canonical tautomer:
`PickCanonical(Enumerate(m))` with the same enumerator picks a different tautomer for
a few molecules with bond stereo (4 of 3,079 sampled; hydralazine's hydrazone
CHEMBL1201214), which a first sample build with it showed as 45 unrelated hash
changes (`test_tie_break_keeps_rdkit_canonical_tautomer`).

The sample got the case-19 molecules through `sample_extras.toml`
(`inchikey_blocks`, D14: InChIKey connectivity blocks added to the bucket rule on
both sides) and was rebuilt twice, before and after this step (the same code
otherwise, D20 included):

| sample | before | after |
| --- | ---: | ---: |
| molecules: structure / ChEMBL / BindingDB / PDBbind | 4,624 / 198,930 / 78,735 / 1,256 | 4,626 / 198,932 / 78,745 / 1,256 |
| merges with different InChIKeys: structure / activity | 2 / 17 | 0 / 5 |
| of them only the stereo layer differs | 15 | 1 (BindingDB 3158/3159, not an enantiomer pair) |
| non-scaffold (CCD code, source molecule) pairs | 5,474 | 5,474, none changes type |
| entry links | 71,281 | 71,281 |
| activity registration (10 workers) | 14 min 0 s | 18 min 3 s |

All 14 case-19 groups split (`RB5`/`ROR`, `3BU`/`AOS`, the ten BindingDB cyclohexene
pairs and the two ChEMBL ones, which go with their BindingDB twins). 27 source
molecules got another `VASTMOL` (D20, `ids.public_molecule_changes`): the 14 split-off
ones; 5 open-chain aldoses (`GLO` with CHEMBL448805, `XLS` with CHEMBL1236821,
CHEMBL6067641), which the alphabetical tie-break registered in the form read from
the other chain end; the H-phosphinates `BR3` and `PM4`; and 6 cis-4,5-diaryl-2-
imidazolines (CHEMBL4571155, CHEMBL369558, …), whose (4R,5S) and (4S,5R) forms are
one compound through the amidine tautomerism and now depend on the drawing again, as
before D19 (none of them has its mirror drawing in the sample). The extra
enumeration costs about 30 % of the registration time (estimated 2 h 19 min → about
3 h on the full data). `registry build --replace` and `registry compare` agree with
`derived.molecule_links` on every pair (`tautomeric_stereo_only` 14 = 14; registry
229,124 molecules, 227,750 parts, no errors, registration 1,004 s against 799 s).

**Full run with the fourth step (2026-12-10).** The full `linker` was migrated
(0017 → 0019, D20, D21) and rebuilt: `load pdb` (same release, now with SIFTS) 4 min,
`build structure` 3 min 39 s, `build activity` 3 h 53 min (registration of 2,734,237
activity source molecules 2 h 55 min with 10 workers, against 2 h 19 min on
2026-12-09: +26 %, as the sample predicted), `link molecules` 14 min, `link sequences
--reload-only` 2 min (the activity sequence set is unchanged), `link targets` 22 s,
`link entries` 23.5 min, `download|load uniprot` 2 min; 4 h 43 min in all.

| full | 2026-12-09 (third step) | 2026-12-10 (fourth step) |
| --- | ---: | ---: |
| molecules: structure / ChEMBL / BindingDB / PDBbind | 47,350 / 1,920,741 / 790,069 / 12,522 | 47,352 / 1,920,744 / 790,080 / 12,522 |
| merges with different InChIKeys: structure / activity | 22 / 455 | 20 / 443 |
| of them only the stereo layer differs | 15 | 1 (BindingDB 3158/3159) |
| `stereo_subset` links, ChEMBL | 5,416 | 5,417 |
| `stereo_different` links, ChEMBL | 6,523 | 6,525 |
| other molecule links (every type and source) | | unchanged |
| entry links / best links | 3,447,165 / 914,471 | 3,447,165 / 914,471, every type unchanged |

Hash merges: structure 166 hashes for 340 CCD codes, activity 8,890 for 18,896 source
molecules. The 14 case-19 groups split as on the sample (16 more molecules: 2
structure, 3 ChEMBL, 11 BindingDB); none of them changes an entry link's type, so the
entry-link counts agree with the third step to the last digit. Target links are
unchanged (552,436; 21,548 of 27,846 activity targets linked).

### D20. Stable public IDs: Proposed (2026-12-10)

The keys of `core` are regenerated by every build, so they can't be cited, bookmarked
or compared between releases. Decided by the project owner (2026-12-09/10): stable
public IDs `VASTMOL<n>` (molecules), `VASTTAR<n>` (targets) and `VASTACT<n>`
(activities); upper case, no zero-padding; one counter per prefix.

*Proposed (technical):*

- **Schema `ids`** (Alembic, migration 0018), never truncated by the builds:
  - `public_molecules`: one row per registration hash (D19), for whole molecules and
    parts alike, shared by both sides and all sources: an `identical` link joins two
    rows with the same `VASTMOL`, a `processed_identical` link two parts with the same
    `VASTMOL`. `standardization` records the chain that allocated it.
  - `public_targets`: one row per set of distinct protein sequences (MD5 of the
    sorted, comma-joined sequence MD5s, the definition of
    `structure_targets.sequence_set_md5`), shared by structure targets and activity
    targets of every source (owner, 2026-12-10). Two ChEMBL targets with the same
    sequences (or a ChEMBL target and a PDB entry) share a `VASTTAR`; the source
    target IDs stay on the per-source rows.
  - `public_activities`: one row per source measurement, `(source, source_key)`:
    ChEMBL activity ID, PDBbind complex (PDB ID), BindingDB reactant set and
    measurement type (`<reactant_set_id>:<type>`).
- **`core` points to them** (`public_molecule_id` on `*_molecules` and
  `*_molecule_parts`, `public_target_id` on `*_targets`, `public_activity_id` on
  `activity_entries`). The foreign keys point from `core` into `ids`, so the builds'
  `TRUNCATE … CASCADE` never reaches `ids`.
- **Allocation** (`ingestion/public_ids.py`, inside each build's transaction): new
  identities are inserted in a fixed order (hash, MD5, source key) with
  `ON CONFLICT DO NOTHING`, then the `core` rows are updated by join. A build that
  leaves a row without an ID fails. Counts of new IDs go into `build_info`
  (`public_ids_*`).
- **Identity changes:** IDs are never deleted or reused.
  `ids.public_molecule_sources` keeps the current `VASTMOL` of each source molecule
  (CCD code, ChEMBL ID, BindingDB monomer ID); when a build gives a source molecule
  another `VASTMOL` (a new standardization changes its hash), the change goes into
  `ids.public_molecule_changes`. An ID that no row uses any more gets `replaced_by`
  when all its source molecules moved to the same new ID (a split, as of a merged
  enantiomer pair, leaves it empty); a later build that uses it again clears it. Target and activity IDs hang on sequences and
  source IDs, which our standardization doesn't change.
- **Data release label:** `build structure|activity --data-release` (default
  `YYYY.MM`, UTC) goes into `build_info.data_release`, and `link entries` records
  the builds' label in `derived.run_info`. Entry links get no ID (owner,
  2026-12-10): they are derived results that change with the link rules, cited as PDB
  ID + ligand copy + `VASTACT` + data release. Structure entries (PDB ID + CCD code),
  assays and documents (ChEMBL IDs, DOIs) and sequences (MD5) already have stable
  IDs.
- **Only the full `linker`'s numbers are public.** `linker_sample` allocates its
  own, so sample and full numbers differ.
- **Explorer:** shows the IDs and finds `VASTMOL…` (Molecules) and `VASTTAR…`
  (Targets); the public server reads PDBbind-free views in `pub_ids`.
- **Full run (2026-12-10, data release `2026.12`, the default label):** the first
  allocation in `linker`, so every ID is new and no source molecule changed its ID:
  2,286,145 `VASTMOL`s (47,411 from the structure build, 2,238,734 from the activity
  build; molecules and parts), 80,346 `VASTTAR`s (63,144 structure targets, one each;
  27,846 activity targets share 24,253, of which 7,051 with a structure target) and
  12,443,225 `VASTACT`s. Nothing is published yet; once it is, these numbers are fixed.

### D21. UniProt accessions per public target, PDB chains through SIFTS: Proposed (2026-12-10)

Asked by the owner (2026-12-10): keep every UniProt accession annotated to a
target's sequences with its `VASTTAR` for later use, including the PDB side through
SIFTS ("Activity sources + SIFTS for PDB").

- **Table `ids.public_target_accessions`** (migration 0019): one row per
  (`VASTTAR`, sequence MD5, accession, side, source), with `is_variant` (the sequence
  is a mutant of the accession's; NULL for SIFTS). Each build replaces its side's rows
  (`ingestion/public_ids.py`), as for `public_molecule_sources`. Because `VASTTAR` is
  shared, a ChEMBL target and the PDB entries with the same sequences see each other's
  accessions.
- **Activity side:** ChEMBL's target component accession and BindingDB's target chain
  accession, as `core.activity_target_sequences.accession` stores them (BindingDB:
  SwissProt, else TrEMBL; several IDs separated by spaces are split). BindingDB's
  TrEMBL IDs next to a SwissProt ID are not kept. PDBbind v2020.R1 has no UniProt
  IDs (no name file); its targets are PDB entries' sequences, so they share the
  structure target's `VASTTAR` and its SIFTS accessions.
- **Structure side: SIFTS** (EBI, `pdb_chain_uniprot.tsv.gz`, about 6 MB, one row per
  author chain, accession and segment, with SEQRES and UniProt ranges). A design change
  to the PDB download (the "no coordinates" rule is untouched): `sifts` is a fourth part
  of a PDB release (`download pdb --part sifts` adds it to an older release), `load pdb`
  loads it whole into `pdb_staging.sifts_chain_uniprot` (no keys: several segments and
  accessions per chain, entries newer than the release) and records the file's own
  release line in `load_info.sifts_release`. A sequence gets the accessions of every
  chain in `core.structure_chains` with that sequence; a chimera keeps all of them
  (2RH1 A: P07550 and T4 lysozyme P00720). SIFTS is updated weekly and has no archive,
  so it is newer than the PDB release it is stored with; chains it doesn't cover yet
  get no accession. Without the table, `build structure` warns and fills none.
- **Explorer:** the Targets page lists a target's accessions (tab *UniProt*) and finds
  targets by any of them; the public server reads `pub_ids.public_target_accessions`.
- **Sample (2026-12-10, run D):** SIFTS release of the download day, 1,052,437 rows in
  `pdb_staging.sifts_chain_uniprot`. `ids.public_target_accessions`:

  | side | source | rows | `VASTTAR`s | accessions |
  |---|---|---:|---:|---:|
  | structure | SIFTS | 44,322 | 8,358 | 10,529 |
  | activity | ChEMBL | 10,563 | 8,190 | 7,002 |
  | activity | BindingDB | 4,377 | 3,883 | 2,924 |

  17,971 `VASTTAR`s have at least one accession: 8,360 of the 8,604 structure targets'
  (97 %) and 13,353 of 13,369 activity targets. 235 `VASTTAR`s have accessions from both
  sides; for 13 of their sequences the two sides name different accessions, for the same
  protein filed under another UniProt entry: another strain (*M. tuberculosis* CDC1551
  P9WJ61 in SIFTS, H37Rv P9WJ60 in BindingDB) or another gene product (SARS-CoV-2 pp1ab
  P0DTD1 vs pp1a P0DTC1). Keeping both is the point of the table. 913 rows are variants. Rebuilding
  both sides with this change left the molecule and entry links of run C unchanged
  (identical snapshot), and no public ID moved.
- **UniProt sequences** (asked by the owner, 2026-12-10: "Download from UniProt", shown under
  the 3D viewer). Only 15 % of the SIFTS accessions had a sequence in the database (through an
  activity source), so the sequences come from UniProt itself. `download uniprot` reads the
  accessions of `ids.public_target_accessions` from the database it is pointed at (so it runs
  after the builds) and fetches those its release directory doesn't hold yet from UniProt's
  REST API into `DATA_DIR/uniprot/<UniProt release>/` (one TSV per batch of 500, manifest;
  a release change during a run stops it). `load uniprot` loads them into
  `uniprot_staging.sequences` (one row per accession as annotated). Accessions the batch
  endpoint leaves out are looked up one by one: a secondary accession stores the sequence of
  the entry it was merged into, a deleted entry its last sequence from UniParc, a demerged
  one no sequence. Isoforms (`P00519-2`) are their own sequence.
  The explorer aligns each compared chain and each of the target's sequences with the
  annotated entries (local alignment, BLOSUM62) and lists the differences in UniProt
  numbering (`K103N`, `K103del`, `K103_L104insGSG`), those in the binding site, and ChEMBL's
  own variant description; the binding-site table gets each residue's UniProt position.
  Display only: no link rule uses them.
- **UniProt sample (2026-12-10, UniProt 2026_04):** 16,600 accessions in about two minutes:
  16,404 current, 193 deleted (all with their UniParc sequence), 2 secondary, 1 demerged
  (P01562), none unknown. ChEMBL's non-variant sequences equal UniProt's in 9,645 of 9,650
  rows, BindingDB's in 3,256 of 4,377 (constructs and older sequence versions). 1FK9's chains
  are P04585 588–1130 (as SIFTS says) without a difference, while ChEMBL's target entry Q72547
  (another HIV-1 isolate) differs at R103K, R275K and R350K: the binding-site "substitution"
  at K103 is a strain difference. 1JKH shows Y768C in P04585 (RT Y181C), as ChEMBL's variant
  target says.
- **Full run (2026-12-10):** SIFTS release `2026/12/06` (1,052,437 rows).
  `ids.public_target_accessions`:

  | side | source | rows | `VASTTAR`s | accessions | variants |
  |---|---|---:|---:|---:|---:|
  | structure | SIFTS | 217,016 | 60,894 | 40,021 | |
  | activity | ChEMBL | 19,405 | 15,579 | 11,642 | 2,934 |
  | activity | BindingDB | 6,289 | 5,562 | 3,950 | 0 |

  78,100 `VASTTAR`s have at least one accession: 60,903 of the 63,144 structure targets'
  (96 %) and 24,111 of the 24,253 activity targets'; 951 have accessions from both sides.
  UniProt 2026_04: 47,454 accessions (30,854 fetched in about 2 minutes, the rest from the
  sample's run; one HTTP 429 waited out): 47,139 current, 308 deleted (UniParc sequence),
  5 secondary, 1 demerged (P01562), 1 not found (W5Q7Q6, which redirects to
  A0A6P3YPB4).

### D22. File exports for sharing: Proposed (2026-12-11)

Asked by the owner (2026-12-10): besides sharing the database, export a ligand-focused
version (all activities of all linkable protein–ligand complexes) and a target-focused
version (all links between PDB entries and ChEMBL targets); the ligand version with and
without PDBbind. The owner decided:

- **Ligand version: one row per ligand copy and activity**, i.e. per entry link
  (`derived.entry_link_details`). **Scaffold links in the same file**, filterable by
  `molecule_link_level`.
- **Target version: ChEMBL and BindingDB targets** (a source column). PDBbind's targets
  are the complexes' own sequences and are left out.
- **The PDBbind variant is internal only**, never published.

Implemented as `linktothevast export [--with-pdbbind]` (`export/tables.py`,
`export/write.py`):

- **Tables:** `ligand_activities` (77 columns: structure, activity value, assay,
  document, target, and the link with its binding-site comparison, best link and a
  high-quality flag, the manuscript's definition), `pdb_chain_targets` (one row per PDB
  protein chain, activity target and matched target sequence where
  `sequence_matches.is_linked`, with the entry links between the entry and the target),
  and lookups for what those reference: `molecules`, `molecule_sources` (VASTMOL → CCD
  codes, ChEMBL IDs, BindingDB monomers), `target_sequences` (VASTTAR → sequences with
  UniProt), `documents`. Rows refer to each other by the public IDs (D20), never by
  generated keys.
- **Format:** each table as Parquet (zstd, column descriptions as field metadata) and as
  gzipped TSV (strings quoted as in CSV, so tabs and quotes in assay descriptions are
  safe); `README.md` with contents, licence, source versions and the data dictionary
  generated from the column definitions; `manifest.json` with row counts and SHA-256.
  Directory `DATA_DIR/exports/linktothevast_<release>_public` or
  `…_internal-with-pdbbind` (`_sample` for D14), written as `<name>.partial` and renamed
  when complete.
- **The PDBbind rule** is applied once, to the entry links (`activity_source <>
  'pdbbind'`); the lookup tables then hold only what the exported rows reference and drop
  PDBbind's source rows. Best links are ranked per activity source (D4), so leaving out
  PDBbind changes no other row. The writer checks every row of the public variant and
  aborts on a `pdbbind` source value. The explorer's `pub_*` views are not used: they
  exist only where the explorer roles are set up.
- **One snapshot:** all tables are read in one REPEATABLE READ transaction; the export
  refuses builds and links with different data releases or samples.
- **Licence:** the public variant is CC BY-SA 3.0 (ChEMBL's share-alike licence), with
  attribution to PDB, ChEMBL, BindingDB, SIFTS and UniProt.
- **Scope of the target table:** first only PDB entries with a linkable ligand (136,228 of
  263,889), because only their chains went into the sequence search. Since D23
  (2026-12-12) every PDB entry with a protein chain (`entry_has_ligand` tells them apart).
- **Full run (2026-12-11, data release 2026.12):** about 4 minutes per variant,
  `data/exports/`. First made on the build at revision 0019 (its dump, since deleted,
  `data/backups/linker_2026.12_0019_2026-12-11.dump`); made again the same day after the
  D3 amendment (chained HSPs, `site_outside_match`, revision 0021), with the database dumped
  first (`data/backups/linker_2026.12_0021_2026-12-11/linker.dump`, 2.5 GB, private:
  contains PDBbind; the same file serves the explorer server). Numbers of the second run
  (first run in parentheses):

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

  The public variant is the internal one without its 138,469 PDBbind links (ChEMBL
  2,847,652, BindingDB 516,209); 353 MB (Parquet 128 MB, TSV.gz 242 MB), the internal one
  366 MB.

### D23. Every PDB entry with a protein chain on the structure side: Proposed (2026-12-12)

Asked by the owner (2026-12-12): add all PDB entries, also those without a ligand, so that
they can be linked to ChEMBL targets. Until now the structure build kept only the entries
with at least one usable ligand copy (136,228 of 263,889 on the 2026-11-26 release); the
others had no chains, sequences or target in `core`, so BLAST never saw their sequences.

- **Kept:** every PDB entry with a protein chain that has a SEQRES sequence, with all its
  chains (`structure_chains`), its distinct protein sequences and its target (the set of
  them, D1). New table `core.structure_pdb_entries` (migration 0022): one row per such
  entry, its `structure_target_id`, and `n_structure_entries`, the number of its usable
  ligand molecules (0 for none). Until now an entry was tied to its target only through its
  `structure_entries`, which an entry without a usable ligand does not have.
- **"Without a usable ligand"** covers apo structures, entries whose ligands are all on the
  unwanted list (`exclude`: buffer and crystallization components), and entries whose
  ligands cannot be registered or have no linkable part (D12). They get target links
  (`link targets`) but no structure entries and so no entry links; the best-link selection
  (D4) is unchanged.
- **Sample (D14):** a sample keeps the entries of its sampled ligands, as before, plus the
  entries whose lower-case PDB ID hashes into the sample bucket
  (`entries.entry_sample_condition`, the same MD5 rule as for InChIKeys) and the extra
  entries of `sample_extras.toml`. The activity side is not affected: the rule only adds
  structure-side entries without a sampled ligand. An entry chosen by its PDB ID whose
  ligands are outside the ligand bucket counts as one without a usable ligand in the sample.
- **Consequences:** about twice as many structure sequences for BLAST (`link sequences`
  searches again; a new fingerprint), more structure targets and VASTTAR IDs, more SIFTS
  accessions (D21). The export's `pdb_chain_targets` (D22) now lists every PDB protein
  chain that matches a ChEMBL or BindingDB target, with a column `entry_has_ligand`; the
  explorer counts all PDB entries of a structure target (`pdb_entries_sql`, with a
  fallback for builds before 0022). `build_info.pdb_entries = all_with_protein` marks
  builds made with this rule.
- **Not changed:** entries without a protein chain (nucleic acids only) still have no
  target; sequences under 30 residues are still not searched (D3).
- **Sample run (2026-12-12, `linker_sample`, 1/10):**

  | | before | after |
  |---|---:|---:|
  | PDB entries on the structure side | 14,204 | 38,818 (24,614 without a usable ligand) |
  | `structure_chains` | 98,353 | 204,524 |
  | `structure_sequences` | 16,563 | 44,978 (43,158 of ≥ 30 residues searched) |
  | `structure_targets` | 8,604 | 27,545 (10,593 linked) |
  | linked sequence pairs | 28,805 | 54,391 |
  | `target_links` | 45,794 | 93,108 |
  | structure entries, molecule links, entry links, best links | 15,080 / 83,794 / 77,082 / 40,358 | unchanged |

  16,913 PDB entries have a link to a ChEMBL target, 9,298 of them without a usable ligand;
  1,522 of the 5,085 linked ChEMBL targets are linked only through such entries. BLAST took
  5 min (22 chunks). The entry links are identical, as they must be: the new sequences do
  not change the hits of the old ones (`-dbsize` is fixed, D3).

- **Full run (2026-12-12, `linker`, PDB release 2026-11-26):**

  | | before | after |
  |---|---:|---:|
  | PDB entries on the structure side | 136,228 | 258,547 (122,319 without a usable ligand) |
  | `structure_chains` | 595,961 | 1,181,368 |
  | `structure_sequences` | 89,239 | 190,099 (178,835 of ≥ 30 residues searched) |
  | `structure_targets` | 63,144 | 147,617 (62,862 linked; 84,163 new VASTTAR) |
  | linked sequence pairs | 288,535 | 392,091 |
  | `target_links` | 559,554 | 827,886 |
  | structure entries, molecule links, entry links, best links | 200,048 / 7,954,931 / 3,502,330 / 930,810 | unchanged |

  114,763 PDB entries have a link to a ChEMBL target, 40,085 of them without a usable ligand;
  1,710 of the 12,610 linked ChEMBL targets are linked only through such entries. The whole run
  took 81 min, BLAST 43 min of it (90 chunks, `data/blast/0f55433a197c`). The entry links are
  identical to the build before.

- **Dumps and exports (2026-12-14)** of this build, in `data/backups/`: the server dump
  (`linker_2026.12_0022_2026-12-14/`, with PDBbind, private) and a shareable PDBbind-free plain
  SQL dump (`linker_public_2026.12_0022_2026-12-14/`, `explorer/deploy/export_shareable.sh`),
  each with its D22 file export. `pdb_chain_targets` now has 3,045,561 rows for 118,158 PDB
  entries, 41,200 of them without a ligand; `ligand_activities` is unchanged (3,363,861
  public, 3,502,330 internal).

### D24. The public explorer for many visitors: Proposed (2026-12-15)

**Question:** what does the public explorer need to serve about 1000 visitors at once? It runs
as one Streamlit process on a small server (4 vCPU, 8 GB), sized for a few users.

**Proposal:** keep Streamlit and scale out on one larger server instead of rewriting the
explorer as an API with a static frontend, which would cost months:
- **Several explorer processes** (`EXPLORER_REPLICAS`) behind Caddy, sticky by cookie,
  because a Streamlit session lives in one process.
- **A PDBbind-free copy for anonymous visitors** (`linker_public`, restored from
  `export_shareable.sh`, opened by `sql/public_db_access.sql`, chosen by
  `EXPLORER_PUBLIC_DATABASES`). Anonymous queries then read plain tables, without the
  filtering views of `linker_access.sql`. Logged-in users keep `linker`.
- **Bounded resources:**
  - per-process caches with `max_entries`;
  - a 30 s statement timeout for anonymous visitors on the public copy (120 s on the views), except for the cached dashboard
    statistics (`common.stats`);
  - a bounded Matomo queue;
  - connection pools sized per replica. There is no PgBouncer, since in transaction mode it
    refuses the per-connection settings the explorer sends.
- **A browser load test** (`explorer/deploy/loadtest/loadtest.py`, Playwright) to size the
  server before relying on it.

**First measurements** (workstation, one process, sample copy, `explorer/README.md`, "Many
visitors"): 20 very active visitors give a median of 1.5 s per step and a 95th percentile of
13 s. A session costs about 12 MB. The estimate for 1000 open sessions is 8–10 replicas on a
server with about 16 cores, 64 GB and 240 GB NVMe. Open: a load test on a staging server, and a
per-IP request limit (a Caddy build with `caddy-ratelimit`).

## Open questions

### Q10. Which of the 34 `review` codes should be excluded?

The ActivityFinder list was checked against the current CCD. For 34 codes, the
component behind the code is a molecule that can be a genuine ligand, often not
what the category describes. Examples:

- `STI` (imatinib) is listed as a purification tag.
- `BEN` (benzamidine) and `TOL` (tolrestat) are listed as organic solvents;
  benzene is `BNZ`.
- `CHC` (obeticholic acid), `BES` (bestatin), `ACO` (acetyl-CoA), `THP`
  (thymidine-3',5'-diphosphate), and `NMM` (N-methylarginine) also look like
  real ligands.
- `GSH` and `PYR` match their category but are genuine substrates.

The full list with notes is in the CSV.

*Default:* none of them are excluded until each one is decided.

### Q11. Should structures from all experimental methods be ingested?

ActivityFinder uses X-ray structures only.

*Default:* ingest all methods (X-ray, cryo-EM, NMR), with method and resolution
recorded for filtering, in line with "keep everything, filter later".

### Q12. Leave out BindingDB's patent rows that ChEMBL imported from BindingDB?

ChEMBL 37's source 37 (`BINDINGDB`, BindingDB Patent Bioactivity Data) is
BindingDB's own patent curation. BindingDB doesn't mark these rows as coming
from ChEMBL, so D18 keeps them.

- 5,986 of BindingDB's 9,057 patents are in ChEMBL source 37.
- 875,240 BindingDB activities (55 %) are the same measurement as a ChEMBL
  activity (patent, InChIKey, type, relation, value).
- 50,077 of the 94,535 linked BindingDB activities are such duplicates. Alone
  they give 4 PDB entries and 14 ligand copies a link
  (`docs/bindingdb-integration-report-2026-12-08.md` §5.2).

The options:

1. Leave out the BindingDB rows of patents in ChEMBL source 37, by analogy
   with the ChEMBL rows.
2. Leave out only the identical measurements.
3. Keep both and mark them (`measurement_duplicates`).

*Suggested:* option 1. *Default until decided:* keep both, as now.
