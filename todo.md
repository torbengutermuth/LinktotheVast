# To do

(`processed_identical` and `stereo_subset` were `parent` and `set_subset` until
2026-12-09; older sections use the old names.)

## Tautomer fix, public IDs and UniProt accessions: done on the full data (state 2026-12-10)

Done on 2026-12-10 on `linker_sample`, then on the full `linker` (0019, data release
`2026.12`, 4 h 43 min; numbers in D19 "Full run with the fourth step", D20, D21):

- Tautomer stereo tie-break (D19 fourth step, `docs/cases.md` case 19): the stereo
  form closest to the drawing; all 14 case-19 groups split on the sample, no link type
  changes otherwise. Registration about 30 % slower.
- Stable public IDs (D20, migration 0018, schema `ids`): `VASTMOL`/`VASTTAR`/`VASTACT`,
  `--data-release`, explorer columns and lookup, `pub_ids` views.
- Case-19 molecules in the sample (`sample_extras.toml`, `inchikey_blocks`).
- UniProt accessions per VASTTAR (D21, migration 0019, `ids.public_target_accessions`):
  ChEMBL and BindingDB from the activity side, SIFTS (new PDB part `sifts`,
  `pdb_staging.sifts_chain_uniprot`) for the structure side; explorer Targets page and
  `pub_ids.public_target_accessions`.
- Explorer: self-hosted 3D view (PDBe Mol*) on the PDB entry page with the residue
  comparison against a linked target, the sequence panel, and the differences from the
  annotated UniProt entries (`explorer/README.md`, "3D viewer").
- UniProt sequences of the annotated accessions (D21, `download|load uniprot`,
  `uniprot_staging`): 16,600 on the sample, 47,454 on the full data.

Open:

1. **Public explorer views:** run `explorer/deploy/sql/linker_access.sql` where the
   explorer roles exist (after `roles.sql`), now with `pub_ids`; the full rebuild's
   `load pdb` and `load uniprot` swapped their staging schemas.
2. **D19/D20/D21 status:** all Proposed; the owner decides whether to accept them
   now that the full run is done (D20: once the full numbers are published, the allocation rules
   can't easily change).
3. **Paper** (`paper/`): brought to D19/D20/D21 on 2026-12-10, with all numbers regenerated
   from the final build (`paper/analysis/`, `paper/make_numbers.py`) and the five-resource
   comparison (`docs/comparison-five-resources-2026-12-10.md`). Open there: the owner's
   decision on case 20 (39 same-InChIKey pairs not linked). **Done 2026-12-11:** HSPs within
   a sequence pair are chained for constructs (D3 amendment, `sequences/hsp_chain.py`), and
   links whose site lies outside the matched protein are flagged
   (`entry_link_details.site_outside_match`, D4), not excluded; 9RX1 (case 22) now links to
   the 6H7O β1 value at full site coverage. The paper's numbers were regenerated on the
   chained build on 2026-12-11 (`data/builds/paper_2026-12-11/`, methods and the
   BioChemGraph/ActivityFinder misses rewritten: BioChemGraph 92.6 % → 96.6 %). The D22 exports
   and the database dump were made again on the chained build the same day (numbers in
   D22); the five-resource report (2026-12-10) carries a note with the new numbers instead
   of a rewrite.
   The five-set Venn diagram (`paper/analysis/venn_five.py`) is Figure 2 of the manuscript.
4. **Later options:** scaffold IDs if users want to cite scaffold groups (D20 has
   none); a faster tie-break (only enumerate again when a stereo element lies on a
   tautomeric path) if the 30 % matter.
5. **PDBbind activities linked to other complexes** (added and done 2026-12-10; queries
   `pb_other_*` in `paper/analysis/validation.py`, paper section "PDBbind", `pbOther*`
   macros). Full build, 16,263 PDBbind activities, 16,251 linked at all:
   - 29,907 links to the own complex (several ligand copies). 7,520 activities also link to
     other PDB entries (106,901 links, 16,169 entries, any level).
   - At levels 1–4: 3,973 activities, 39,062 links (19,503 of them best links), 8,039 other
     PDB entries. By level: 37,679 `identical`, 38 `stereo_subset`, 1,345
     `stereo_different`; none `processed_identical`, because both sides register the same
     CCD definition. Plus 67,839 `scaffold` links.
   - Other entries per activity (levels 1–4): 0 for 12,290 activities, 1 for 1,920, 2–5 for
     1,357, 6–20 for 500, 21–100 for 179, 126 for 17. The 17 are PDBbind benzamidine (`BEN`)
     complexes with trypsin (2J9N, 3ATL, 1V2L, 1C5P, 1BTY, …). The entries they reach are
     mostly bovine trypsin (P00760), but also rat trypsin, thrombin and other serine
     proteases.
   - Quality of the 39,062 links: 23,303 (60 %) clean (level 1–3, ≥ 95 % identity, no site
     mutation, site coverage 1), 11,168 (29 %) with a binding-site mutation, 13,389 at 100 %
     identity.
   - The links reach 8,200 complexes (PDB entry, ligand):

     | own PDBbind value | also ChEMBL/BindingDB | complexes | PDB entries |
     | --- | --- | ---: | ---: |
     | no | no | 3,111 | 3,059 |
     | no | yes | 2,393 | 2,366 |
     | yes | no | 1,331 | 1,331 |
     | yes | yes | 1,365 | 1,365 |

   - 2,812 PDB entries are linked at levels 1–4 only through the PDBbind value of another
     complex: 27 % of the 10,439 entries that only PDBbind links at levels 1–4. The paper's
     PDBbind gain therefore mixes curated and transferred values.
   - Decided by the owner (2026-12-10): PDBbind values count on other complexes when they
     match well enough, like any activity. They are part of LinktotheVast, including its set
     in the five-set Venn diagram (paper Figure 2). Only the PDBbind set there is restricted to
     PDBbind's own curated complexes.
6. **BindingDB rows that ChEMBL imported** (added 2026-12-10, Q12): investigate again
   whether the BindingDB patent rows ChEMBL imported (875,240, 55 % of BindingDB's
   activities) can be removed easily, so that comparisons count each measurement once.
   See Q12 in `docs/decisions.md` and `docs/bindingdb-integration-report-2026-12-08.md`
   (`patent_overlap.sql`) for how they were matched.
7. **Use PDBbind's index notes** (added 2026-12-10, from `docs/cases.md` case 21). The
   bracketed notes of the PDBbind v2020 index are parsed and kept
   (`pdbbind_staging.affinities.note`, the activity's `activity_comment`), but linking ignores
   them.

   Counts over all 19,037 index lines:

   | note | lines | what it could change |
   | --- | ---: | --- |
   | Nonstandard assay | 545 | flag; maybe leave out of the high-quality subset |
   | Different protein in assay | 300 | the measured protein is not the crystallized one; flag, or take the target from the note instead of the entry's sequences |
   | Covalent complex | 197 | compare with the `is_covalent` flag of the structure side |
   | Incomplete ligand | 156 | flag (ligand not fully modelled in the crystal) |
   | Different ligand in assay | 134 | 54 of them say "racemic mixture": register the ligand as a racemate (AND group), so links become `stereo_subset` as for ChEMBL racemates; the others name another compound |
   | Uncommon element | 96 | probably nothing |
   | Multiple sites | 55 | flag |

   - A few notes are free text: crystal mutants such as E402Q, or a ligand that is a peptide
     or an adduct.
   - Example: 6H7O, racemic cyanopindolol, whose value reaches 2VT4 and five more β1-receptor
     entries as `identical` (case 21).
   - First step: classify the notes in `ingestion/sources/pdbbind/index.py` (pure, testable)
     into flags.
   - Then decide per flag between:
     - linking (racemate, different protein);
     - the high-quality subset;
     - an annotation only.
8. **Data exports for sharing** (planned 2026-12-10; **done 2026-12-11**, D22: `linktothevast
   export`, full run of both variants in `data/exports/`, numbers in D22; the database was
   dumped first to `data/backups/`). Two file exports next to the
   database, made by a new command `linktothevast export ligands|targets [--with-pdbbind]
   --out DIR`.

   Owner's decisions (2026-12-10):
   - **Ligand-focused export:** one row per ligand copy and activity (the grain of
     `derived.entry_link_details`). All molecule link types in the same file, scaffold
     included, filterable by a link-type column.
   - **Target-focused export:** links between PDB chains and activity targets, ChEMBL **and
     BindingDB** targets (source column). PDBbind's targets (the complexes' own sequences)
     are left out.
   - **Two variants of the ligand export:** without PDBbind (public) and with PDBbind
     (**internal only**, never published: PDBbind may not be redistributed).

   Plan:
   1. **Format and packaging.**
      - Parquet as the main format, plus TSV.gz.
      - Each release directory holds a README with a data dictionary, the data release label
        (`2026.12`), the source versions (PDB date, ChEMBL, BindingDB, SIFTS, UniProt),
        checksums, and the licence and attribution.
      - The public files are CC BY-SA 3.0 (ChEMBL's share-alike licence; BindingDB, PDB and
        UniProt fit inside it with attribution).
      - Write into a temporary directory with a manifest, then rename (the usual pattern).
   2. **Ligand export columns.**
      - Structure: PDB ID, ligand code, ligand copy (asym/auth chain, auth_seq_id),
        structure VASTMOL, method, resolution, release date.
      - Activity: VASTACT, source and its ID (ChEMBL activity ID, BindingDB reactant set,
        PDBbind code), activity VASTMOL and the source molecule IDs.
      - Value: type, relation, value, units, pChEMBL, assay ID and type, confidence score,
        document DOI/PMID, validity comments.
      - Target: VASTTAR, ChEMBL target ID or BindingDB name, type, organism, UniProt,
        variant.
      - Link: molecule link type, subset direction, identity, coverage, binding-site
        residues, site coverage, site mutations, best link, target rank, and a ready-made
        high-quality flag (the paper's definition).
      - Size at the full run: about 3.4 million rows with PDBbind, 3.3 million without
        (levels 1–4: 734k with PDBbind).
   3. **Variant without PDBbind.**
      - Read the `pub_*` views (`explorer/deploy/sql/linker_access.sql`), so "PDBbind-free" is
        defined in one place.
      - Best links are ranked per source, so dropping PDBbind changes no other row.
      - PDBbind-only molecules and targets drop out of the lookup tables too.
      - The command refuses to write PDBbind rows unless `--with-pdbbind` is given, and that
        variant's README says "internal, not for redistribution".
   4. **Target export columns.**
      - PDB ID, chains, entity description, structure sequence MD5, SIFTS UniProt.
      - Target: ChEMBL target ID or BindingDB name, type, organism, variant, both VASTTARs.
      - Match: identity, coverage, E-value, bit score, number of HSPs.
      - Whether a ligand of the entry also links to an activity on that target.
      - Size: 254k ChEMBL + 123k BindingDB target links.
   5. **Lookup tables** shared by both exports:
      - molecules: VASTMOL ↔ ChEMBL IDs, CCD codes, BindingDB monomers, InChIKey, SMILES;
      - targets: VASTTAR ↔ ChEMBL targets, UniProt, sequences;
      - documents: DOIs and PMIDs.
   6. **Tests and runs.**
      - Unit tests for the column definitions and the PDBbind guard.
      - A postgres test on a small build.
      - Run on `linker_sample` first, then `linker`.
      - Document in `README.md`, `CLAUDE.md` and a decision entry (D22: exports, grain,
        licences).

   **Decided and done (2026-12-12, D23):** the target export first covered only the 136,228
   of 263,889 PDB entries with a linkable ligand. Now every PDB entry with a protein chain is
   on the structure side and in BLAST, so `pdb_chain_targets` is the complete PDB-chain ↔
   target map (`entry_has_ligand` marks the entries without a linkable ligand).
   Later: hosting (Zenodo DOI per data release, a link from the public explorer).
   Implemented differently from the plan above: one command `export` writes all tables
   (no `ligands|targets` subcommands); the PDBbind rule is applied in the export itself, not
   through the `pub_*` views (they exist only where the explorer roles are set up); the
   target table has one row per PDB chain, target and matched target sequence. The Docker
   image needs `docker compose build app` for the new dependency `pyarrow`.
9. **Obsolete PDBbind ligand codes** (added 2026-12-10). 264 of PDBbind's 16,470 complexes
   (PDB entry, index ligand code) are not linked at levels 1–4. 259 of them are the Venn's
   "PDBbind only" region (Figure 2).

   | reason | complexes |
   | --- | ---: |
   | obsolete code with `replaced_by`, linked under the new code (BAM→BEN ×6, LIG→89E, I6P→IHP, …) | 20 |
   | oligosaccharides retired in the 2020 carbohydrate remediation (now branched entities) | 112 |
   | obsolete code without `replaced_by`, same ligand under a new code (TDP→TPP ×10, X4Z→7KC ×2, 75F→6VL, FU4→FUL, …) | 19 |
   | no linkable part (D12: citrate, HIS tag, CYS, buffers, glycerol, Zn) | 64 |
   | index code not among the entry's ligands (`pdbbind_ligand_not_in_entry.csv`) | 37 |
   | code not in the CCD | 11 |
   | PDB entry obsolete (1JT1) | 1 |

   1. **Venn (paper):** `paper/analysis/venn_five.py` reads PDBbind's raw index code. Map
      obsolete codes through `pdb_staging.ccd_components.replaced_by` before comparing. All
      20 are linked under the replacement, so "PDBbind only" drops to about 239. Then
      regenerate the figure, `paper/numbers.tex` (`vn*`), and the comparison report §9.
   2. **PDBbind build (`ingestion/sources/pdbbind/entries.py`):** when the index code is
      obsolete without a replacement, or is not among the entry's ligand instances, look for
      a ligand of the entry with the same InChIKey (or connectivity block) as the code's CCD
      definition. This would recover the 19, and some of the 37 that look like renamed codes
      (1N7M NMP vs MMP, 2FPZ/2FX6 270 vs AX7; not checked). Others are real mismatches
      (4NRK SIA vs NAG) and stay reported. Record the mapping in the skip or not-in-entry
      report, and check it on the sample first.
   3. Oligosaccharides as ligands (branched entities) would be a separate design decision,
      not part of this item.

## BindingDB as a third activity source (D18)

**Status 2026-12-08: done.** Tasks 1–11 are complete. Release 202612 is
loaded, migration 0015 applied, and the sample and full runs are done on
`linker_sample` and `linker`. The report is
`docs/bindingdb-integration-report-2026-12-08.md`, the cases are 14 and 15 in
`docs/cases.md`. Nothing is committed yet.

**Open for the owner:**

- **Q12, BindingDB's patent rows that ChEMBL imported.** 875,240 BindingDB
  activities (55 %) are the same measurement as a ChEMBL activity from ChEMBL
  source 37 (`BINDINGDB`). They give 4 new PDB entries. Suggested: leave out
  BindingDB rows whose patent is in ChEMBL source 37. Until decided, both are
  kept.
- **Stereo, confirm.** BindingDB stereo is read as absolute, as planned below,
  and ChemAxon's `|r|` flag is ignored. The first full run had read `|r|` as
  relative. That was wrong: the drawing matches the name's CIP label for
  98.3 % of `|r|` monomers, and enantiomer pairs got merged (case 15). The
  second full run uses the absolute reading.

Differences from the plan below:

- **Targets:** one per (target name, sequence set), not per sequence set, so
  the named mutation stays visible (`activity_targets.mutation`).
- **Mutations:** about 600 of the 850 non-ChEMBL (name, sequence) pairs that
  name a mutation carry all of it in the sequence; the others are wild type,
  numbered differently, or mutated on another chain. Linking uses the
  sequence as given.
- No `--limit` for `download bindingdb`: it is a single file (resumable).

**Decided (owner, 2026-12-07):**

- **Leave out BindingDB's ChEMBL rows** (`Curation/DataSource = ChEMBL`, about
  half of BindingDB). They are already in ChEMBL 37. Following "keep
  everything, filter later", load them into staging and exclude them in the
  build.
- **Same paper curated by both BindingDB and ChEMBL: keep both for now.**
  They are told apart by `source`. No deduplication or duplicate marking yet;
  the open `measurement_duplicates` question in `docs/data-model.md` stays
  open.
- **Don't fix the chiral flag problem (§1) for now.** Consequence to keep in
  mind: BindingDB gives SMILES, which have no chiral flag, so its stereo will
  be read as absolute (like the CCD), while ChEMBL flag-0 compounds stay `&1`.
  The same compound can therefore be `identical` via BindingDB but
  `set_subset` via ChEMBL. Note this in D18 and in the run report.

**Facts checked 2026-12-07** (bindingdb.org download and info pages, TSV
format PDF of 2025-07-07):

- Licence: data curated by BindingDB staff are CC BY 4.0 (cite BindingDB);
  ChEMBL-imported data are CC BY-SA 3.0. Free download, no login, md5 per
  file, so it can be scripted (unlike PDBbind). PubChem, PDSP Ki and CSAR
  rows have no explicit licence statement: check before publishing them.
- Release 202612: 3,251,093 measurements, 1,451,627 compounds, 11,527 targets
  (1.6M measurements, 784K compounds curated by BindingDB itself).
  `BindingDB_All_202612_tsv.zip` is 567 MB; there are also TSVs per source
  (articles 17 MB, patents 164 MB, PubChem 22 MB, PDSP Ki 5 MB, ChEMBL 329 MB,
  …) and `BindingDB_Assays_*_tsv.zip` with assay descriptions (not in the main
  TSV). Archived quarterly releases: library.ucsd.edu.
- TSV: one row per measurement.
  - Columns `Ki (nM)`, `IC50 (nM)`, `Kd (nM)`, `EC50 (nM)` (values sometimes
    `>X`), `kon`, `koff`, `pH`, `Temp (C)`.
  - `Curation/DataSource`, `Article DOI`, `PMID`, `PubChem AID`,
    `Patent Number`.
  - Ligand SMILES, InChI and InChIKey, `BindingDB MonomerID`, `ChEMBL ID of
    Ligand` (no ChEMBL activity ID).
  - `Ligand HET ID in PDB`, `PDB ID(s) for Ligand-Target Complex` (85 %
    identity).
  - `Number of Protein Chains in Target`, then one block per chain: full
    chain sequence, PDB IDs, UniProt names and IDs. So the column count varies
    per row.

**Tasks:**

1. **Download** the real TSV first and look at it, especially:
   - the actual header;
   - the `Curation/DataSource` values and their counts;
   - how `<`/`>` values are written;
   - **whether chain sequences contain the mutations and truncations named in
     `Target Name`** (e.g. `[262-930, L692P]`). That decides whether
     binding-site mutation detection works for BindingDB.
2. **D18** in `docs/decisions.md`: the decisions above, plus which other
   sources to include (articles, patents, PubChem, PDSP Ki, CSAR, …;
   suggestion: all except ChEMBL) and how to treat EC50, kon/koff, pH and
   temperature.
3. **`download bindingdb`** (`ingestion/sources/bindingdb/download.py`):
   - through `ingestion/http.py` (resume, retries), release `YYYYMM`,
     manifest, md5 check;
   - `--limit`-style partial runs recorded as `partial`.
4. **Parser** (`bindingdb/tsv.py`, pure):
   - variable chain blocks;
   - one measurement per non-empty activity column;
   - `>`/`<` relations;
   - ChEMBL-style normalization (nM, pChEMBL only for `=`, ChEMBL's
     UO/QUDT/BAO IDs) as in `pdbbind/index.py`.

   Unit tests on a real excerpt in `tests/fixtures/bindingdb/`.
5. **`load bindingdb`** into `bindingdb_staging`:
   - COPY into `bindingdb_staging_loading`, then a schema swap;
   - tables for measurements, chain sequences (deduplicated), and documents;
   - `load_info`.
6. **Migration 0015** (models + Alembic; `test_migrations_match_the_models`):
   - `activity_entries`: the check "exactly one of `chembl_activity_id` /
     `pdbbind_pdb_id`" must allow a BindingDB ID (`bindingdb_reactant_set_id`,
     or generalize to `source` + source ID).
   - `activity_documents`: `chembl_doc_id` is required and unique. Needs a
     non-ChEMBL path (DOI, PMID, patent), which later also gives PDBbind
     documents.
   - `activity_targets.sequence_set_md5` is unique across sources, so a
     BindingDB and a PDBbind target with the same chains collide. Share the
     target, or add `source` to the key.
   - `activity_molecule_sources`: BindingDB monomer ID.
   - The `source` values and documentation (`docs/data-model.md`).
7. **Build** (`bindingdb/entries.py`, staged and filled inside
   `build activity` after PDBbind; `--no-bindingdb`):
   - molecules standardized from SMILES, unique per (source, InChIKey), not
     merged with ChEMBL or PDBbind (D17 rule);
   - targets from the chain-sequence set (one target per sequence set, like
     PDBbind), `SINGLE PROTEIN` / `PROTEIN COMPLEX` by chain count;
   - measurements in ChEMBL's fields;
   - skip reports in `DATA_DIR/builds/activity/`;
   - the 1/10 sample rule on the InChIKey (`entries.sample_condition`).

   Check that ChEMBL's and PDBbind's keys stay unchanged.
8. **Linking:** best links are already per source. Check `entry_links.py`,
   `selection.py` and `sides.py` for two-source assumptions. Record
   `bindingdb_release` in `build_info`.
9. **Integration tests** (`tests/integration/test_core_build.py`, postgres)
   and a CLI test.
10. **Run on the sample first (D14), then the full data:**
    - `build activity`, `link molecules`, `link sequences` (a new search, not
      `--reload-only`), `link targets`, `link entries`;
    - expected about 3–4 h in total, plus about 30–45 min of standardization
      for ~0.8M compounds.
11. **Report** (as for PDBbind):
    - what BindingDB adds (structures, activities, high quality);
    - validation against BindingDB's own `PDB ID(s) for Ligand-Target
      Complex` (D9);
    - same-paper overlap with ChEMBL (counted, not removed);
    - the chiral-flag consequence above.

    Update `CLAUDE.md`, `README.md` (roadmap), `ingestion/README.md`,
    `docs/architecture.md` and `docs/cases.md`.

---

Found on 2026-12-07 while comparing PDBbind with ChEMBL
([`docs/pdbbind-chembl-value-agreement-2026-12-07.md`](docs/pdbbind-chembl-value-agreement-2026-12-07.md),
§5.4). Nothing here is fixed yet. Numbers are from the full run of 2026-12-03
(PDB 2026-11-26, ChEMBL 37, PDBbind v2020.R1).

## 1. ChEMBL's chiral flag: we read it differently from how ChEMBL uses it

**Status (2026-12-09):** tried on the sample as part of the molecule registry
(`docs/decisions.md` D19, Proposed; `docs/cases.md` case 17): ChEMBL stereo
read from `canonical_smiles` as absolute (option B), with an AND group only for
`chirality = 0` (option D as refinement). On the sample, 636 of 1,285 ChEMBL
`set_subset` links become `identical`/`parent`, 160 `stereo_different`. The
`core` builds still use D11 until the owner decides.

**Current treatment (D11, Accepted).**
`molecules/representations.py::read_standardized` turns a ChEMBL molfile
with chiral flag 0 into an AND group (`&1`, "racemic or relative"), and one
with flag 1 into the absolute group (`a`). CCD molecules are always written
as absolute. `identical` (D2) needs the same CXSMILES *and* the same standard
InChI (`linking/molecule_links.py`), and the CXSMILES carries the stereo group.
So a ChEMBL compound drawn with exactly the CCD's stereo, but with the flag
off, is never `identical`. It becomes `set_subset`
(`structure_in_activity`), because `&1` enumerates both enantiomers.

**Why that is probably wrong for ChEMBL.**

- Standard InChI ignores the flag (stereo is absolute), so these pairs
  already have the same InChI (`same_inchi = true` on the link).
- ChEMBL leaves the flag off for known single stereoisomers. In
  `chembl_37.molecule_dictionary`, where `chirality` is curated (about 3,100
  compounds with stereocentres):

  | ChEMBL `chirality` | flag off (`&1`) | flag on (`a`) |
  | --- | --- | --- |
  | 1 = single stereoisomer | 1,611 | 1,386 |
  | 0 = racemic | 64 | 46 |

  Example: sitagliptin (CHEMBL1422, a single R enantiomer) is `&1`.
  Overall, 367,792 of 539,309 ChEMBL compounds with stereocentres have the
  flag off.
- PDBbind and ChEMBL give the same value from the same paper for 1,168
  PDBbind complexes whose cleanest ChEMBL link is such a `set_subset`, with
  stereo fully drawn and the flag off. These are the same compound.

**Size of the effect** (current links):

| | links | CCD molecules | ChEMBL molecules |
| --- | --- | --- | --- |
| `set_subset`, `structure_in_activity`, `same_inchi` | 6,079 | 5,688 | 6,077 |
| `set_subset`, `structure_in_activity`, not `same_inchi` | 5,917 | 4,365 | 5,361 |

On entry links: 110,815 ChEMBL links on 14,186 ligand copies in 7,543 PDB
entries are `set_subset` with `same_inchi`, against 80,083 without. The
status report's `identical` count (13,841 PDB entries) is therefore too low.
Best-link selection (D4 step 1) and every "identical only" filter treat these
as second class. The high-quality definition (level ≤ 3) is not affected.

**Options** (the decision belongs to the owner; record it in `docs/decisions.md`):

- **A. Linking only (cheapest).** Treat `set_subset` with `same_inchi` as
  `identical`, or as a new type between `identical` and `parent`, in
  `linking/molecule_links.py`. Needs `link molecules` (≈ 6 min), then
  `link entries` (≈ 18 min); no rebuild.
- **B. Representation.** Read ChEMBL flag 0 as absolute when every
  stereocentre is defined (as for CCD). That changes D11, needs
  `build activity` (≈ 74 min) and all link steps, and loses the racemate
  meaning for the few real racemates drawn with stereo (64 of 1,675 curated
  ones with the flag off).
- **C. Keep D11, document it.** Downstream code uses `same_inchi` to treat
  these as identical where it matters.
- **D. Use `molecule_dictionary.chirality`** where curated. That covers only
  about 3,100 compounds, so not enough on its own; at most a tie-breaker.

Either way, also check `set_subset` / `equal` (33 with `same_inchi`).

**Also an argument (2026-12-08):** with flag 0, separated enantiomers merge on
the ChEMBL side. In `docs/cases.md` case 15 (1ZS0/1ZVX, MMP-8), CHEMBL202932
(R) and CHEMBL382201 (S) are both `&1` with one CXSMILES, so Ki 0.6 nM and
700 nM link to both structures as `set_subset`. Option A doesn't separate
them, B does. BindingDB has the same pair; it was the reason BindingDB's
`|r|` is read as absolute (D18), and there the two are now separated.

## 2. Explicit imine hydrogen breaks `set_subset` / `stereo_different` (molecule linking bug)

**Status (2026-12-09):** fixed in the registry experiment only (D19,
`molecules/registration.py::_remove_hs`: `RemoveHs` with
`removeDefiningBondStereo`, so the H and its C=N stereo go; C=C stereo stays).
On the sample, 38 ChEMBL `scaffold` links move up and 10 missing ones appear
(`docs/cases.md` case 17). `molecules/standardize.py` and the `core` builds
still have the bug.

Case 13 in `docs/cases.md` (1U6Q, CCD `745`).

**What happens.** CCD stereo SMILES can put a stereo-bearing hydrogen on an
amidine or guanidine imine (`[H]/N=C(\N)…`). `clean_part` uses
`Chem.RemoveHs`, which keeps hydrogens that define double-bond stereo. In
`describe_part`, `smiles_without_stereo` is written from that molecule with
`isomericSmiles=False`, which still writes the explicit atom: `[H]N=C(N)…`.
ChEMBL's part gives `N=C(N)…`. The string join in `molecule_links.py`
(`pa.smiles_without_stereo = ps.smiles_without_stereo`) fails, so the pair
falls through to `scaffold`. The standard InChI also differs (the CCD's has
a C=N stereo layer), so `identical` / `parent` fail as well.

**Size.**

- 919 of 47,338 structure molecules have such an imine hydrogen.
- 367 `scaffold` molecule links connect molecules with the same InChIKey
  connectivity block (297 CCD molecules; 322 of the links have an explicit
  `[H]` in the CCD SMILES).
- Among PDBbind complexes whose value ChEMBL reproduces from the same paper,
  86 are affected.

**Fix idea.**

- Write `smiles_without_stereo` from a copy with stereo removed *and then*
  explicit hydrogens removed (`Chem.RemoveStereochemistry`, then
  `Chem.RemoveHs`).
- Decide whether imine C=N stereo should count at all (amidines and
  guanidines interconvert). If not, drop it before computing the stereo
  CXSMILES, the stereoisomers (`stereoisomers()`), and possibly the InChI
  input.
- Add a unit test with CCD 745 against ChEMBL's
  `N=C(N)c1ccc2cc(C3CC3c3ccccc3)ccc2c1`.
- Then `build structure` (both sides if the activity side can have the same
  pattern), and all link steps.

**Check after the fix:**

```sql
SELECT count(*) FROM derived.molecule_links ml
JOIN core.structure_molecules sm USING (structure_molecule_id)
JOIN core.activity_molecules am USING (activity_molecule_id)
WHERE ml.molecule_link_type_id = 5 AND left(sm.inchikey, 14) = left(am.inchikey, 14);
-- 367 now; should drop to near 0
```

## 3. Smaller pipeline issues seen in the same analysis

- **Target links lost on coverage.** 18 same-paper complexes have a best BLAST
  hit with ≥ 90 % identity but < 70 % coverage of the shorter sequence (D3),
  so ChEMBL's target doesn't link. The cause is not yet checked: constructs
  with deletions split into several HSPs? Look at `sequence_matches.n_hsps`
  and whether merged HSP coverage would pass. Rows: `values_agree_weak_link.csv`
  with `weak_reasons` containing "target not linked" and
  `best_hit_identity >= 90`.
- **PDBbind is not deduplicated against ChEMBL, and has no document.**
  PDBbind's reference (`<pdb>.pdf`) names a PDB entry whose primary citation
  (`pdb_staging.entries.doi`, `pubmed_id`) gives the paper for 16,111 of
  16,263 activities; 6,018 are ChEMBL documents. 2,243 complexes have exactly
  the same measurement in ChEMBL from the same paper. Options:
  - fill a document for PDBbind rows in `core.activity_documents` (or a
    `reference_pdb_id` / DOI column);
  - mark the duplicates (paper + molecule + endpoint + value).

  Changes D17; decide first.
- **Compare values on `standard_value`, never on `pchembl_value`.** ChEMBL's
  stored pChEMBL is 0.01 off the correctly rounded value for 96,389 of 3.5
  million activities (2.7 %). Our PDBbind pChEMBL is correctly rounded. This
  matters for any deduplication.
- **PDBbind's own flags are unused.** PDBbind's note (stored as
  `activity_comment`) marks `[Different protein in assay`,
  `[Different ligand in assay`, `[Covalent complex`, `[Incomplete ligand`,
  `[Nonstandard assay`. The high-quality filter doesn't look at them. 43 of
  the PDBbind assignments in §5.4 are flagged this way; flagged rows could be
  excluded from high quality, or exposed as a column.
