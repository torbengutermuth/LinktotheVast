# To do

(`processed_identical` and `stereo_subset` were `parent` and `set_subset` until
2026-12-09; older sections use the old names.)

## Next session (2026-12-10): start here

1. **Decide the tautomer stereo fix** (`docs/cases.md` case 19). The canonical
   tautomer merges 14 groups of stereoisomers on the full data (D/L-ribose,
   aldohexoses, and cyclohex-1-enyl enantiomer and diastereomer pairs from
   BindingDB and ChEMBL), and gives the affected molecules wrong stereoisomer
   sets. Proposed: in `representations.canonical_tautomer`, when the tautomer set
   holds the canonical skeleton in several stereo forms, take the one whose bonds
   agree most with the drawn form (tautomers keep the drawn atom numbering), not
   the alphabetical tie-break. Cost: the correct cis-4,5-diaryl-2-imidazoline and
   H-phosphinate merges are lost (as before D19); one more tautomer enumeration per
   molecule with defined stereo. Alternative: document as a known issue.
   - If fixed: unit tests (704137/704138, D/L-erythrose, cis/trans
     1,4-cyclohexanes stay apart, alanine), sample rebuild and `registry compare`,
     then full rebuild (~4 h, script in the scratchpad was `rebuild_full.sh`:
     alembic upgrade, `build structure`, `build activity`, `link molecules`,
     `link sequences --reload-only` or a new search, `link targets`,
     `link entries`). Measure the extra registration time.
   - The sample checks (`ambiguity_check.py`, flip test) are described in case 19.
2. **Update D19 and case 19** with the result; D19's "Full run" section holds the
   numbers of 2026-12-09 to compare against.
3. **Paper** (`paper/`): bring it to D19 (postponed by the owner on 2026-12-09).
   Methods: "Standardization and Representations" (registration hash instead of
   `chembl_structure_pipeline` + InChI; ChEMBL stereo absolute unless
   `chirality = 0`; drawn-form fallback), the molecule-link table (`identical`,
   `processed_identical`, `stereo_subset`, `stereo_different`), the 1/N sample
   description, Discussion (chiral flag no longer read as racemic). Results and
   comparisons: `numbers.tex` comes from the 2026-12-08 run, so `compare.py` and
   `diversity.py` (data/builds/comparison_2026-12-08/) must be rerun on the
   final build and `make_diversity_numbers.py` regenerated. Do this after item 1,
   so the numbers are final.
4. **Stable public IDs** (next section), then D20.

## Stable public IDs (`VASTM…`, `VASTT…`, `VASTA…`), planned for 2026-12-10

**Status 2026-12-09: agreed in principle by the owner, not started.** First
step: write it down as **D20** in `docs/decisions.md`. Once IDs are published,
the allocation rules can't easily be changed.

**Why:** the keys in `core` (`structure_molecule_id`, ...) are regenerated on
every build (`TRUNCATE ... CASCADE`). So they can't be cited, bookmarked or
compared between releases. Prefixing them would only make them look citable.
Public IDs must stay **stable across rebuilds**, as ChEMBL's `chembl_id` does
next to its internal `molregno`.

**Plan:**

1. **Persistent allocation tables** in a new schema (e.g. `ids`, managed by
   Alembic) that the builds never truncate. Each maps an identity to a number
   that is never reused:
   - molecules: registration hash → number (as lwreg's `molregno` with
     `ON CONFLICT (fullhash) DO NOTHING`);
   - targets: the sorted set of sequence MD5s, plus the source target for
     named activity targets (D16) → number;
   - activities: (source, source activity ID) → number.
2. **Builds look up each identity's ID and allocate only new ones** (a join
   plus `INSERT ... ON CONFLICT`). `core` rows get a public-ID column with a
   foreign key into `ids`. That foreign key is safe: `TRUNCATE core ... CASCADE`
   only reaches tables that reference `core`, not those `core` references. The
   internal `<table>_id` keys stay for joins (CLAUDE.md convention); never add
   a bare `id`.
3. **Store integers and add the prefix only for display and export**
   (`'VASTM' || n`): upper case, no zero-padding, e.g. `VASTM12345`.
4. Explorer and exports show the public IDs. Update `docs/data-model.md`,
   `README.md` and `CLAUDE.md`.

**Agreed choices:**

- **One molecule ID for both sides:** one `VASTM` per registration hash,
  shared by structure and activity molecules. An `identical` link is then
  "same `VASTM`". It doesn't conflict with D17: the per-source rows stay
  separate and only share the ID.
- **Separate prefixes per type** (`M`/`T`/`A`), one counter each.
- **Identity changes:** the IDs hang on the registration hash, which depends
  on the standardization and the RDKit version (the drawn-form fallback of
  2026-12-09 changed a few hashes). Old IDs are kept, marked obsolete with a
  successor, and never reused, as PDB and ChEMBL do.
- **Only the full `linker`'s IDs are public.** `linker_sample` allocates its
  own numbers.
- **Order:** molecules and targets first. Activities already have stable
  source IDs, so `VASTA` mainly gives one uniform handle across the three
  sources.

**Effort:** about a day: migration, allocation steps in both builds,
explorer/export, D20 and docs. Build time hardly changes.

**Related, optional:** views in schema `registry` (sample only) that show the
joins to `core` through `registration_hash = registry.hashes.fullhash`. There
are no foreign keys between the two on purpose: builds truncate `core`, and
`registry` doesn't exist in the full `linker`. 4 of 278,901 sample activity
molecules have no registry match, probably because the registry was built
before the drawn-form fallback; `registry build --replace` should fix it.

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
