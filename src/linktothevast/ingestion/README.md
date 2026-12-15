# Ingestion

This package downloads source data into `DATA_DIR` and turns it into tables.
Source-specific code lives in adapters under `sources/`. Shared pieces live
next to `base.py`:

- [`base.py`](base.py): release directories, `manifest.json`, atomic writes;
- [`http.py`](http.py): HTTP client, retries with back-off, and resumable,
  SHA-256-verified downloads.

## Guarantees

- **Idempotent:** every command can be re-run. Finished parts (recorded as
  `complete` in the release manifest) are skipped.
- **Resumable:** file downloads stream into `<file>.part` and resume with HTTP
  range requests. `If-Range` makes a changed upstream file restart from scratch.
  GraphQL batches are written atomically, one file per batch.
- **Verified:** files are hashed and renamed into place only when complete.
  ChEMBL archives are checked against EBI's published checksums, and the
  extracted database against the expected version and core tables.
- **Never silently partial:** a release is marked `complete` only when all its
  parts are. Failed GraphQL entries are listed in the manifest and retried on
  the next run.

## PDB (`sources/pdb/`)

`linktothevast download pdb` creates `DATA_DIR/pdb/<UTC date>/`. Without
`--release` it resumes the latest release if that one is incomplete, and
otherwise starts a new one.

| Part | Source | Files |
| --- | --- | --- |
| `ccd` | wwPDB `components.cif.gz` | `components.cif.gz` |
| `seqres` | wwPDB `pdb_seqres.txt.gz` (SEQRES of every chain of every entry) | `pdb_seqres.txt.gz` |
| `ligands` | RCSB REST (current entry IDs) and GraphQL (per entry) | `entry_ids.json`, `ligands/batch_NNNNN.json.gz` |
| `sifts` | EBI SIFTS `pdb_chain_uniprot.tsv.gz`: UniProt accession and ranges per author chain and segment (D21) | `pdb_chain_uniprot.tsv.gz` |

`sifts` was added on 2026-12-10: an older release gets it with
`download pdb --release <date> --part sifts`. SIFTS is updated weekly and keeps no
archive, so the file is newer than the release it is stored with; its own release
line (`# 2026/12/06 - 23:05 | PDB: 49.26 | UniProt: 2026.04`) goes into
`load_info.sifts_release`. EBI's server sometimes refuses connections; the download
retries.

The GraphQL query ([`ligands.py`](sources/pdb/ligands.py)) fetches, for every
entry:

- method, resolution, release date, and primary citation (DOI, PubMed);
- the polymer chains, with label and author chain IDs, polymer type, source
  organism, description, and canonical SEQRES sequence;
- the glycan (branched) chains, with label and author chain IDs;
- every non-polymer ligand instance: CCD component, label and author chain,
  author residue number, the RCSB "ligand of interest" flag, and covalent
  connections;
- the residues next to each ligand instance, as computed by RCSB: one row per
  residue with the closest atom pair, within 5 Å.

Each batch file is tied to the query it was fetched with (`query_sha256` in
the manifest). After the query changes, the next `download pdb` refetches the
batches and keeps the other files.

Coordinate files are not downloaded.

Options: `--part` to fetch only some parts, `--workers` (parallel requests,
default 4), `--batch-size` (default 100), and `--limit` for test runs. Runs
with `--limit` are recorded as `partial`, never `complete`.

`linktothevast load pdb` loads the latest release into schema
`pdb_staging` of the `linker` database (`DATABASE_URL`). Rows go in with
`COPY` into `pdb_staging_loading`, which replaces `pdb_staging` in one
transaction when the load has finished. `--sqlite` builds
`DATA_DIR/pdb/<release>/pdb.sqlite` instead, the same way (temporary file,
then rename). Both record the release in table `load_info`.

| Table | Content |
| --- | --- |
| `ccd_components` | One row per CCD entry: name, type, formula, charge, atom counts, preferred SMILES, InChI, InChIKey, release status, and the full CIF block |
| `ccd_descriptors` | All SMILES/InChI descriptors from the CCD, with program and version |
| `seqres` | Entry, author chain, molecule type, length, description, sequence, and `source`: `pdb_seqres` from `pdb_seqres.txt`, or `rcsb_graphql` for chains missing there (about 0.2 % of entries) |
| `entries` | Experimental method, best resolution, release date, DOI, PubMed ID |
| `polymer_chains` | Label ↔ author chain ID, entity, polymer type, taxonomy |
| `ligand_instances` | Entry, CCD component, label/author chain, `resid_chain` (e.g. `201_A`), ligand-of-interest flag, covalent link to a polymer |
| `ligand_chain_contacts` | Per ligand instance and nearby chain: minimum distance, number of neighbouring residues, and `target_kind` (`polymer`, or `branched` for glycan chains) |
| `ligand_neighbor_residues` | The neighbouring residues with atom pair and distance |
| `sifts_chain_uniprot` | SIFTS: entry, author chain, UniProt accession, SEQRES range (`res_beg`/`res_end`), author residue numbers (`pdb_beg`/`pdb_end`, text: empty if unobserved, insertion codes), UniProt range. All rows, also for entries newer than the release |
| `unwanted_ligands` | The project's [unwanted-ligand list](../resources/unwanted_ligands.csv) |
| `load_info` | Loaded release, load time, code version, and the SIFTS file's release line |
| `entry_ligand_counts` (view) | How often each component occurs in each entry |

Keys (label chain ID = `asym_id`, author chain ID = `auth_asym_id`):

```
entries (entry_id)
 ├─ seqres (entry_id, auth_asym_id)
 │   └─ polymer_chains (entry_id, asym_id)          unique (entry_id, auth_asym_id) → seqres
 └─ ligand_instances (entry_id, asym_id)            comp_id → ccd_components
     └─ ligand_chain_contacts (entry_id, ligand_asym_id, target_asym_id)
         └─ ligand_neighbor_residues                 no primary key
ccd_components (comp_id)
 └─ ccd_descriptors (comp_id, type, program, program_version)
unwanted_ligands (het_code)                          no foreign key: `not_in_ccd` codes
sifts_chain_uniprot                                  no keys: several segments and accessions
                                                     per chain; joins seqres by author chain
```

Two relations have no foreign key: `ligand_chain_contacts.target_asym_id`
(glycan targets, `target_kind = 'branched'`, have no table of their own;
polymer targets join to `polymer_chains.asym_id`) and
`seqres` → `polymer_chains` (`pdb_seqres.txt` has chains RCSB does not
list, such as one with an empty chain ID in 36ZA, and after `--limit` covers
more entries than the ligand tables). The keys hold for the full PDB.

On PostgreSQL the foreign keys are added after `COPY` and then validated. If
the data violates one, the load still succeeds: the key stays `NOT VALID`, a
warning gives the number of orphaned rows, and `load_info` lists it under
`unvalidated_foreign_keys` (empty after a full load). This is expected after
a `--limit` download (`fk_seqres_entries`) or without the CCD part
(`fk_ligand_instances_ccd_components`). SQLite gets the same keys but does
not enforce foreign keys.

Example: where imatinib (`STI`) is bound, and which chains are close to it
(in `psql`, run `SET search_path TO pdb_staging;` first).

```sql
SELECT l.entry_id, l.resid_chain, c.target_auth_asym_id, c.min_distance, c.n_residues
FROM ligand_instances l
JOIN ligand_chain_contacts c
  ON c.entry_id = l.entry_id AND c.ligand_asym_id = l.asym_id
WHERE l.comp_id = 'STI'
ORDER BY l.entry_id, l.resid_chain;
```

`pdb_seqres.txt` omits a few hundred entries entirely, and chains of some very
large assemblies. `load pdb` fills those chains from RCSB's entity sequences,
which match `pdb_seqres.txt` wherever both exist.

Chain IDs: `ligand_instances.auth_asym_id` and `seqres.auth_asym_id` are author
chain IDs. `ligand_chain_contacts.target_asym_id` is the label chain ID, and
`target_auth_asym_id` the matching author ID, which joins to `seqres`.

## ChEMBL (`sources/chembl.py`, `sources/chembl_postgres.py`)

`linktothevast download chembl [--version N]` downloads the official
PostgreSQL dump:

1. Look up the latest version from EBI's `latest/README`, with retries.
2. Download `chembl_<v>_postgresql.tar.gz` resumably and check it against
   `checksums.txt`.
3. Extract only the custom-format dump to
   `DATA_DIR/chembl/<version>/chembl_<v>_postgresql.dmp` and delete the
   archive (unless `--keep-archive`).

`linktothevast load chembl [--version N]` then restores it, following
EBI's instructions (`pg_restore --no-owner`):

1. Create the database `chembl_<v>_loading` on the server from
   `CHEMBL_DATABASE_URL` (default: `DATABASE_URL`).
2. Run `pg_restore --jobs 4` into it, either inside the compose service
   (`--runner docker`, the dump is visible there under `/data`) or with the
   host's client tools (`--runner local`). `auto` prefers Docker for a server
   on this machine. In the `app` container (`docker compose run --rm app load
   chembl`) the server is `postgres`, so `auto` uses the image's own
   `pg_restore`. The table of contents (`pg_restore --list`) is passed on
   standard input with the indexes below commented out.
3. Build those indexes again as hash indexes.
4. Move the tables from `public` into topic schemas (below).
5. Check the version table, the core tables, and that they have rows.
6. Rename it to `chembl_<v>`. An existing `chembl_<v>` is only replaced with
   `--replace`, and only after the new copy passed the checks.

A failed restore leaves `chembl_<v>_loading` for inspection; the next run
drops and recreates it.

EBI builds the dump with PostgreSQL 10, whose B-tree index entries may be up to
2712 bytes; PostgreSQL 12 and later allow 2704. In ChEMBL 37 one assay
description is too long for the B-tree index `idx_assays_desc`, which fails
with "index row size 2712 exceeds btree version 4 maximum 2704". The restore
therefore skips that index and creates `idx_assays_desc` as a hash index on
`assays.description` (same name, equality lookups only; ordering by
description no longer uses an index). The list of such indexes is
`REPLACED_INDEXES` in `chembl_postgres.py`; the manifest records which were
replaced (`postgres.replaced_indexes`).

EBI's dump puts all 71 tables into `public`, which schema browsers (such as
the VS Code PostgreSQL extension's "Visualize Schema") draw as one diagram.
The restore therefore moves them into topic schemas, following the areas of
the official ChEMBL schema diagram and the foreign keys (`SCHEMAS` in
`chembl_postgres.py`):

| Schema | Tables |
| --- | --- |
| `molecule` | `molecule_dictionary`, `compound_structures`, `compound_properties`, `compound_records`, `molecule_hierarchy`, `molecule_synonyms`, structural alerts, biotherapeutics |
| `target` | `target_dictionary`, `target_components`, `component_sequences` and the other `component_*` tables, `protein_classification`, `domains`, `go_classification`, `binding_sites`, `site_components`, `variant_sequences`, `organism_class`, `target_type`, `target_relations` |
| `assay` | `assays`, `assay_type`, `assay_parameters`, assay classification, `bioassay_ontology`, `cell_dictionary`, `tissue_dictionary`, `confidence_score_lookup`, `relationship_type` |
| `activity` | `activities`, `activity_properties`, `activity_supp`, `activity_supp_map`, `activity_smid`, `activity_stds_lookup`, `data_validity_lookup`, `ligand_eff`, `predicted_binding_domains` |
| `drug` | mechanisms, indications, warnings, metabolism (each with `*_refs`), `action_type`, products, formulations, patents, ATC classification, `defined_daily_dose`, `usan_stems`, pesticide classification |
| `document` | `docs`, `source` |
| `meta` | `version`, `chembl_release`, `chembl_id_lookup` |

`ALTER TABLE ... SET SCHEMA` only changes the catalogue: rows, indexes, and
foreign keys (now across schemas) stay as restored. The database's
`search_path` lists all these schemas, so unqualified ChEMBL SQL (EBI's
examples, `SELECT * FROM activities`) keeps working in every new session.
Tables of a newer release that are not in `SCHEMAS` stay in `public`, with a
warning; add them to `SCHEMAS`. Running `load chembl` again on a database
restored before this change only moves the tables, without a new restore.
In the VS Code extension, right-click a schema and choose "Visualize Schema"
to see one area at a time.

`download chembl --format sqlite` stores the official SQLite release in
`DATA_DIR/chembl/<version>/chembl_<version>.db` instead, via
`chembl-downloader` (archive download as above, extraction by
`chembl-downloader`, then the same checks). With `CHEMBL_HOME` pointing at
`DATA_DIR/chembl`, `chembl_downloader.connect(version="37")` opens it.

## PDBbind (`sources/pdbbind/`, decision D17)

Only PDBbind's binding data are used; the structures are the PDB's. v2020 is
the last free release (2021 and later are sold as PDBbind+); its revised form
v2020.R1 (2025) is free for registered PDBbind+ users. Downloading needs a
login, so it can't be scripted. Put the index package into the release
directory by hand (here: `data/pdbbind/2020/index.tar.gz`), then:

```bash
uv run linktothevast download pdbbind --from data/pdbbind/2020/index.tar.gz
uv run linktothevast load pdbbind      # -> schema pdbbind_staging in linker
```

- `download pdbbind` ([`download.py`](sources/pdbbind/download.py)) accepts
  the archive or its unpacked `index/` folder and copies only the binding
  data (v2020.R1: `INDEX_general_PL.2020R1.lst`; v2020:
  `INDEX_general_PL_data.2020`) and, if present, `INDEX_general_PL_name.*`
  and `INDEX_refined_data.*` into `DATA_DIR/pdbbind/2020/index/`, hashed and
  recorded in `manifest.json`. Archive members are read by name and written
  to that folder, never extracted with their own paths. No network access.
- `load pdbbind` ([`load.py`](sources/pdbbind/load.py)) parses the files
  ([`index.py`](sources/pdbbind/index.py)) into `pdbbind_staging_loading` and
  swaps it in. Every line is kept; lines that can't become activities carry a
  `skip_reason` (`peptide`, `several_codes`, `qualified_code`, `unparsed_ligand`,
  `unparsed_affinity`, `unparsed_line`, `duplicate_pdb_id`). The measurement
  is stored in ChEMBL's fields: as published, and in nM with ChEMBL's
  pChEMBL rule and unit/endpoint identifiers. For v2020 the load reports how
  many of our -log10 values differ from PDBbind's own column (R1 has none).
  `load_info.version` is the data file's version (`2020R1`), which the build
  records as `pdbbind_release`.
- `build activity` includes PDBbind whenever `pdbbind_staging` exists
  (`--no-pdbbind` to leave it out); see below.

PDBbind's licence does not allow redistribution: keep exports that contain
PDBbind rows private.

## BindingDB (`sources/bindingdb/`, decision D18)

BindingDB publishes one release a month (`YYYYMM`) without a login. We take
the full TSV, `BindingDB_All_<YYYYMM>_tsv.zip` (about 600 MB, 9 GB unpacked,
3.2 million lines in 202612):

```bash
uv run linktothevast download bindingdb            # newest release on bindingdb.org
uv run linktothevast download bindingdb --from PATH/BindingDB_All_202609_tsv.zip  # archived
uv run linktothevast load bindingdb                # -> schema bindingdb_staging in linker
```

- `download bindingdb` ([`download.py`](sources/bindingdb/download.py)) reads
  the newest release from the download page (or takes `--release`), streams
  the archive into `DATA_DIR/bindingdb/<release>/` (resumable, SHA-256) and
  checks it against BindingDB's published `.md5`; on a mismatch the file is
  deleted and the release stays incomplete. `--from` registers a
  hand-downloaded archive (only the SHA-256 then).
- `load bindingdb` ([`load.py`](sources/bindingdb/load.py)) reads the TSV
  straight from the zip, parses it ([`tsv.py`](sources/bindingdb/tsv.py):
  columns by header name, measurements the ChEMBL way, chain sequences
  upper-cased) and streams it with three parallel `COPY`s into
  `bindingdb_staging_loading`, then swaps it in (about 6 minutes). Every line
  is kept, ChEMBL's imports included; unusable lines carry a `skip_reason`
  (`no_smiles`, `invalid_sequence`, `no_measurement`, `unparsed_line`),
  unparsed values `unparsed_value`.
- `build activity` includes BindingDB whenever `bindingdb_staging` exists
  (`--no-bindingdb` to leave it out), without the rows whose
  `Curation/DataSource` is `ChEMBL`; see below. In return the ChEMBL rows leave
  out ChEMBL's import of BindingDB's patents (`src_id = 37`, D18), so each
  measurement comes from the group that curated it.

Licence: data curated by BindingDB are CC BY 4.0, its ChEMBL imports CC BY-SA
3.0; rows from PubChem, PDSP Ki, and CSAR have no explicit licence statement,
so check before publishing exports that contain them.

## UniProt (`sources/uniprot/`, decision D21)

The sequences of the UniProt entries annotated to the public targets
(`ids.public_target_accessions`: ChEMBL, BindingDB, and SIFTS for PDB chains). The
explorer compares chains and activity sequences with them (differences in UniProt
numbering on the PDB entry page). The accessions come from the database, so this
runs after the builds:

```bash
uv run linktothevast download uniprot --database-url <URL>   # only accessions not yet fetched
uv run linktothevast load uniprot --database-url <URL>       # -> schema uniprot_staging
```

- `download uniprot` ([`download.py`](sources/uniprot/download.py)) asks UniProt's
  REST API for its release (`X-UniProt-Release`, e.g. `2026_04`) and fetches the
  accessions that `DATA_DIR/uniprot/<release>/` doesn't hold yet, 500 per request
  from `/uniprotkb/accessions` (TSV: entry name, reviewed, protein and gene name,
  taxon, sequence version, sequence). That endpoint leaves out secondary and
  inactive accessions; each is looked up at `/uniprotkb/<accession>.json` without
  following the redirect: a redirect names the entry it was merged into (`secondary`,
  that entry's sequence), an inactive entry is `deleted` (its last sequence from
  UniParc, `/uniparc/upis`) or `demerged` (no sequence, `note` lists the new
  entries). Isoform accessions (`P00519-2`) are fetched as such. Each batch is one
  TSV in `batches/` (atomic, recorded in the manifest), so a run resumes with the next
  batch; a release change during a run stops it, and the next run starts the new
  release's directory. 429 answers are retried after `Retry-After`.
- `load uniprot` ([`load.py`](sources/uniprot/load.py)) copies every batch of the
  newest complete release into `uniprot_staging_loading` and swaps it in. Table
  `sequences`: one row per requested accession (key `requested_accession`), with
  `resolved` (`current`, `secondary`, `deleted`, `demerged`, `not_found`,
  `invalid`), the entry's accession, name, `reviewed`, names, `organism_id`,
  `sequence_version`, `uniparc_id`, `note`, the sequence, its length and MD5 (as
  `core.*_sequences.sequence_md5`); `load_info` has the release and counts.

Sample (2026-12-10, UniProt 2026_04): 16,600 accessions in about two minutes, one
429 on the way.

## Building `core` (`entries.py`, `sources/pdb/entries.py`, `sources/chembl_entries.py`)

After `load pdb` and `load chembl`, and once `alembic upgrade head` has
created the tables:

```bash
uv run linktothevast build structure   # pdb_staging → core.structure_*
uv run linktothevast build activity    # chembl_<version> → core.activity_*
```

Both commands run on one connection to `linker`. They first collect source
rows into session `TEMP` tables, committing as they go. ChEMBL rows are
streamed from `chembl_<version>` with `COPY ... TO STDOUT` into `COPY ... FROM
STDIN`, because PostgreSQL cannot join across databases. Molecules are
standardized in worker processes (`--workers`, default: CPUs − 2).
Then one transaction truncates the side's `core` tables and refills them with
SQL; readers keep seeing the previous build until it commits.

Rules (decisions D1, D3, D5, D10; tables in
[`docs/data-model.md`](../../../docs/data-model.md)):

- **Structure side:** all ligand instances except `exclude` codes, in PDB
  entries with at least one protein chain; one entry per (PDB ID, molecule);
  the target is the set of the entry's protein SEQRES sequences.
- **Activity side:** activities whose compound has a molfile and whose
  assay's target has a protein sequence (component or variant). One target per
  ChEMBL target, plus one variant target `<name>_variant<n>` per (target,
  variant sequence); variant assays link only to it (D16).
- **PDBbind on the activity side** (D17,
  [`pdbbind/entries.py`](sources/pdbbind/entries.py)): staged and filled in the
  same build, after ChEMBL's rows, whose keys don't change. The ligand is the
  named CCD component (standardized from the CCD's SMILES; an obsolete code
  follows `replaced_by` once); the target is the PDB entry's distinct protein
  sequences (one target per sequence set, `SINGLE PROTEIN` or `PROTEIN
  COMPLEX`). Unusable lines are written to
  `DATA_DIR/builds/activity/pdbbind_skipped.csv` with the reason; ligands not
  among the entry's ligand instances to `pdbbind_ligand_not_in_entry.csv`.
- **BindingDB** (D18, [`bindingdb/entries.py`](sources/bindingdb/entries.py)):
  staged and filled in the same build, after PDBbind's rows. Only the
  non-ChEMBL rows; the ligand is the monomer's SMILES (stereo absolute,
  ChemAxon's `|r|` flag ignored), the target one per (target name, distinct chain sequences), one
  entry per (reactant set, measurement), documents per `BindingDB Entry DOI`.
  Unusable rows are written to `DATA_DIR/builds/activity/bindingdb_skipped.csv`.
- **Molecules:** registered (D19, `molecules/registration.py`), one per registration
  hash (on the activity side one per source and hash: PDBbind's and BindingDB's are
  not merged with ChEMBL's, D17, D18). ChEMBL compounds are read from
  `compound_structures.canonical_smiles` with `molecule_dictionary.chirality`
  (drawn stereo absolute, an AND group only for `chirality = 0`). Each build writes
  `DATA_DIR/builds/<side>/molecule_duplicates.csv` (hashes shared by several source
  molecules, flagging different InChIKeys) and `standardization_failures.csv`, and
  prints the counts.

`core.build_info` records the source release, tool versions, and row counts
of the current build of each side.

## Licences

Licence terms differ per source: PDB data is CC0, ChEMBL is CC BY-SA 3.0,
BindingDB is CC BY 4.0 (its ChEMBL imports CC BY-SA 3.0), UniProt is CC BY 4.0,
and PDBbind may not be redistributed. Check the current terms before publishing derived data.
