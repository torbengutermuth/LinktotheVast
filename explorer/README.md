# LinktotheVast explorer

A read-only web front end for the databases on the LinktotheVast server
(`linker`, `linker_sample`, `chembl_<v>`). It is a separate uv project and
doesn't import `src/linktothevast`; locally it only reads `DATABASE_URL` from
the repository's `.env`. It can also run as a public website where PDBbind
data need a login ([Public server](#public-server)).

```bash
cd explorer
uv sync
uv run streamlit run app.py          # http://localhost:8501
```

Every session is opened with `default_transaction_read_only=on` and a
5-minute statement timeout, so nothing here can change the data.

## Pages

| Page | What it shows |
|---|---|
| **Dashboard** | Build info, counts of entries, molecules, targets, and sequences per side and source, molecule/target/entry links by type, target types, histograms (molecular weight on a ~20 000-entry sample, heavy atoms, pChEMBL, sequence length, target-link identity and coverage, PDB resolution). Results are cached for 6 hours (*Clear cache* in the sidebar). The first load of the full database takes about 30 s. |
| **Molecules** | Search by ChEMBL ID, ChEMBL name or synonym, InChIKey, CCD code, BindingDB monomer ID (`BDBM…`), SMILES, or core key. For a ChEMBL ID, it shows the parent and salt forms from the ChEMBL hierarchy, the standardized core molecules, the same compound from the other sources (shared linkable part), the PDB ligands, and the molecule links. Select a row to see its parts. |
| **Molecule links** | `derived.molecule_links` filtered by link type, activity source, subset direction (`stereo_subset`: structure ⊂ activity, activity ⊂ structure, equal sets), same InChI, tautomeric stereo only (`stereo_different`, from migration 0016), ligand (CCD) and activity molecule; key order or a random sample. Each row draws both whole molecules as registered (mixtures, salts and isotopes as recorded) and, where they differ from them, the compared parts. A summary per type and source counts directions and flags. Select a row to see both whole molecules and the compared parts drawn (a part also when it is the only one but differs, e.g. by isotopes), with the differences highlighted (toggle *Highlight differences*; `differences.py`: atoms and bonds outside the largest common substructure, and common atoms or bonds whose isotope, charge, hydrogen count, R/S or E/Z label, or stereo group differs; whole molecule against whole molecule, part against part) (CIP and enhanced-stereo labels), every string representation side by side with equality marked (CXSMILES, InChI, InChIKey of molecule and part, stereo-free SMILES, scaffold, stereoisomer count), the stereoisomer sets with the shared ones, the subset direction in words, and all parts of both molecules. Link type names come from the database, so databases before and after the rename (`parent`/`set_subset` → `processed_identical`/`stereo_subset`) both work. |
| **Targets** | Activity targets by ChEMBL target ID, UniProt accession, or name: sequences, linked structure targets with example PDB IDs, entry-link counts. A PDB ID shows the entry's chains, ligand × target entries, and linked activity targets. |
| **PDB entry** | Everything about one PDB code: method, resolution, release, DOI. Every ligand, drawn, with its status (kept, excluded by the unwanted list, or no linkable part), copies, contact chains, and link counts. Chains, and the activity targets linked to the entry's targets (with entry links here). The linked activity molecules, the assays and documents behind the links, and the activity values per standard type (counts, pChEMBL statistics, histogram). Also the measurements PDBbind and BindingDB attach to the entry themselves. Filters: one linked ligand, link types, best links only. |
| **Entry links** | `derived.entry_link_details` filtered by activity target, PDB IDs, ligand (CCD), activity molecule, link type, source, best links, and binding-site mutation. Select a row to see both molecules drawn, the activity value, assay, document, and every column. |
| **Compare molecules** | Two molecules (any identifier above, or `a:<id>` / `s:<id>` for core keys) drawn in the same orientation. Atoms outside their maximum common substructure are yellow; common atoms whose CIP label differs are green. Also shows Tanimoto similarity, a property table with differences marked (formula, weight, stereocentres, enhanced stereo, InChIKey blocks, scaffold), and what the database holds for the pair: molecule links and entry links (structure × activity), targets measured for both with the pChEMBL difference (activity × activity), or shared PDB entries (structure × structure). |
| **Compare targets** | Two targets (ChEMBL target ID, UniProt accession, name, PDB ID, `a:<id>` / `s:<id>`): metadata side by side; a pairwise alignment of every sequence pair (Biopython, global with free end gaps, BLOSUM62) with identity, coverage, and substitutions numbered in A or B; for a structure × activity pair, the stored D3 target link, BLAST matches, and entry links. For two activity targets it shows the molecules measured on both, with a pChEMBL scatter plot (selectivity); for two structure targets, their shared ligands. |
| **Tables & SQL** | Any table of any database, with a column filter, a free `WHERE` condition, sorting, and paging, plus a SQL box. |
| **About & licences** | What the data are, versions, licences and attribution of each source. |

Columns whose name contains `smiles` or `molfile` (or, failing those, `inchi`)
are drawn with RDKit, for at most 500 rows per table.

All colours come from viridis (`common.VIRIDIS`). Each entity has a fixed
position on it (ChEMBL, BindingDB, PDBbind; activity and structure side).
Light mode uses the 0–0.8 part (no pale yellow on white), dark mode the
0.3–1.0 part (no dark purple on black). The mode comes from
`st.context.theme`. When Streamlit's own theme setting differs from the
system's, Streamlit only reports the correct mode from the second run of a
session, so the first page view can use the other range until you interact
with the page.

## Public server

With `EXPLORER_MODE=public` the explorer is a website for anyone. PDBbind may
not be redistributed, so its data are hidden from anonymous visitors and shown
only after a login. Without `EXPLORER_MODE=public` nothing of this applies:
the local explorer connects with `DATABASE_URL` and shows everything.

**How PDBbind stays hidden.** The database enforces it, not the pages:

| | anonymous visitor | logged-in user |
|---|---|---|
| PostgreSQL role | `explorer_public` | `explorer_licensed` |
| reads | views in `pub_core`, `pub_derived` (the `core`/`derived` tables without PDBbind rows), `pdb_staging`, `bindingdb_staging`, ChEMBL | `core`, `derived`, all staging schemas incl. `pdbbind_staging`, ChEMBL |
| free SQL, free `WHERE` | no | yes |

[`deploy/sql/linker_access.sql`](deploy/sql/linker_access.sql) creates the
views. They drop PDBbind activity entries and their details, PDBbind
molecules (with parts, stereoisomers and sources), PDBbind targets, sequences
used only by PDBbind targets, every molecule, sequence, target and entry link
to those, and the PDBbind keys and counts of `build_info`/`run_info`.
`explorer_public` has no access to `core`, `derived` or `pdbbind_staging` at
all. The views select `l.*` and similar, so a column added by a migration
(`molecule_links.tautomeric_stereo_only`, 0016) appears in them only after the
file has run again; until then the *Molecule links* page leaves out that filter. For anonymous sessions the app rewrites `core.`/`derived.` to
`pub_core.`/`pub_derived.` (`common.public_sql`); a query the rewrite missed
fails with "permission denied" instead of showing PDBbind rows. Results are
cached per role, so a cached logged-in result is never shown to an anonymous
visitor. Best links are ranked per source (D4), so removing PDBbind rows
leaves every other link's `is_best_link` as it is. Both roles are read-only,
not superusers, and have statement timeouts (2 and 5 minutes).

**Accounts.** `users.json` (`EXPLORER_USERS_FILE`, gitignored) holds user
names and scrypt password hashes, written by
[`deploy/manage_users.py`](deploy/manage_users.py) (`add`, `passwd`,
`remove`, `list`; passwords of at least 12 characters). Five wrong passwords
lock a name for 15 minutes. A login lasts for the browser tab's session:
reloading the page logs out. Give accounts only to people whose PDBbind
licence allows the use.

**Settings** (environment, or the repository's `.env` when running locally):

| Variable | Meaning |
|---|---|
| `EXPLORER_MODE` | `public` for a public server; default `local` |
| `EXPLORER_PUBLIC_DATABASE_URL` | connection as `explorer_public` (any database name; the page picks the database) |
| `EXPLORER_LICENSED_DATABASE_URL` | connection as `explorer_licensed` |
| `EXPLORER_DATABASES` | databases offered, e.g. `linker,chembl_37` (otherwise all the role can connect to) |
| `EXPLORER_USERS_FILE` | the accounts file; default `explorer/users.json` |
| `EXPLORER_STATEMENT_TIMEOUT_MS` | per-statement limit; default 120 000 anonymous, 300 000 otherwise |

### Running it on a server

The files are in [`deploy/`](deploy/): a [`compose.yaml`](deploy/compose.yaml)
with PostgreSQL 18, the explorer ([`Dockerfile`](deploy/Dockerfile)) and Caddy
([`Caddyfile`](deploy/Caddyfile)), which gets the HTTPS certificate and passes
Streamlit's WebSocket through. Only Caddy's ports 80 and 443 are open. The
server needs about 60 GB of disk for `linker` and `chembl_37` and their dumps,
4 cores and 8 GB of memory are enough for a few users at once.

1. On the workstation, dump the databases (custom format, the `pub_` views
   left out), and copy them to the server's `explorer/deploy/dumps/` over ssh:

   ```bash
   explorer/deploy/export_databases.sh /path/with/space      # linker, chembl_37
   rsync -av /path/with/space/ server:LinktotheVast/explorer/deploy/dumps/
   ```

   The `linker` dump contains PDBbind data: copy it only to the server,
   never to a shared place, and delete the local copy afterwards.
2. On the server, `cp deploy/.env.example deploy/.env` and fill it in (domain,
   three long random passwords, e.g. `openssl rand -hex 24`).
3. In `explorer/deploy`:

   ```bash
   docker compose up -d postgres
   ./restore_databases.sh          # each dumps/<db>.dump replaces <db>
   ./setup_access.sh               # roles, pub_ views, grants (deploy/sql/)
   docker compose up -d --build    # explorer and Caddy
   docker compose run --rm explorer python deploy/manage_users.py add NAME
   ```

**Updating the data** after a new build: export again, `docker compose stop
explorer`, `./restore_databases.sh`, `./setup_access.sh`, `docker compose
start explorer`. Run `setup_access.sh` after every restore: the views select
`t.*`, so their columns are fixed when they are made.

**On the workstation's own server** (to try the public mode locally) the
roles and views go into the existing databases:

```bash
docker exec -i linktothevast-postgres-1 psql -U linker -d postgres \
    -v public_password=... -v licensed_password=... -f - < deploy/sql/roles.sql
docker exec -i linktothevast-postgres-1 psql -U linker -d linker -f - < deploy/sql/linker_access.sql
docker exec -i linktothevast-postgres-1 psql -U linker -d chembl_37 -f - < deploy/sql/chembl_access.sql
```

The views depend on the `core`/`derived` tables. A migration that drops or
retypes a column of a viewed table fails while they exist: run `DROP SCHEMA
pub_core, pub_derived CASCADE` first, migrate, then `linker_access.sql`
again. Loads that swap a staging schema (`load pdb`, `load bindingdb`, `load
pdbbind`) drop its grants, so run the file after those too.

### Tests

```bash
uv run pytest tests      # the rewrite, password hashes, lockout (no database)
```
