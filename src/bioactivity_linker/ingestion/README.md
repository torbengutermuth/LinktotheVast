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

`bioactivity-linker download pdb` creates `DATA_DIR/pdb/<UTC date>/`. Without
`--release` it resumes the latest release if that one is incomplete, and
otherwise starts a new one.

| Part | Source | Files |
| --- | --- | --- |
| `ccd` | wwPDB `components.cif.gz` | `components.cif.gz` |
| `seqres` | wwPDB `pdb_seqres.txt.gz` (SEQRES of every chain of every entry) | `pdb_seqres.txt.gz` |
| `ligands` | RCSB REST (current entry IDs) and GraphQL (per entry) | `entry_ids.json`, `ligands/batch_NNNNN.json.gz` |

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

`bioactivity-linker load pdb` builds `DATA_DIR/pdb/<release>/pdb.sqlite`, or
the database given with `--database-url`:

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
| `unwanted_ligands` | The project's [unwanted-ligand list](../resources/unwanted_ligands.csv) |
| `entry_ligand_counts` (view) | How often each component occurs in each entry |

Example: where imatinib (`STI`) is bound, and which chains are close to it.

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

## ChEMBL (`sources/chembl.py`)

`bioactivity-linker download chembl [--version N]` stores the official SQLite
release in `DATA_DIR/chembl/<version>/chembl_<version>.db`. It works as follows:

1. Look up the latest version from EBI's `latest/README`, with retries.
2. Download the archive resumably into the directory `chembl-downloader` uses,
   and check it against `checksums.txt`.
3. Extract it with `chembl-downloader`.
4. Check the version table and core tables.

With `CHEMBL_HOME` pointing at `DATA_DIR/chembl`,
`chembl_downloader.connect(version="37")` opens the database. `query()` and
the other DataFrame functions also need pandas, which isn't installed. The archive is
deleted after extraction unless `--keep-archive` is given.

ChEMBL is stored as SQLite for now. Loading it into PostgreSQL (from the
`chembl_<version>_postgresql.tar.gz` dump with `pg_restore`) needs a running
server and is not implemented yet.

## Not yet implemented

BindingDB and PDBbind adapters (placeholders in `sources/`). Licence terms
differ per source; ChEMBL is CC BY-SA 3.0 and PDB data is CC0. Check the
current terms before publishing derived data.
