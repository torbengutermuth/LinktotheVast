# LinktotheVast explorer

A read-only web front end for the databases on the LinktotheVast server
(`linker`, `linker_sample`). It is a separate uv project and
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
| **Dashboard** | Build info, counts of entries, molecules, targets, and sequences per side and source, molecule/target/entry links by type, target types, histograms (molecular weight on a ~20 000-entry structure sample and a ~10 000-entry sample per activity source, heavy atoms, pChEMBL, sequence length, target-link identity and coverage, PDB resolution). Results are cached for 6 hours (*Clear cache* in the sidebar). The first load of the full database takes about 30 s. |
| **Molecules** | Search by ChEMBL ID, public molecule ID (`VASTMOL…`, D20: the molecule and every molecule with it as a part), ChEMBL name or synonym, InChIKey, CCD code, BindingDB monomer ID (`BDBM…`), SMILES, or core key. For a ChEMBL ID, it shows the parent and salt forms from the ChEMBL hierarchy (`core.activity_chembl_molecules`), the standardized core molecules, the same compound from the other sources (shared linkable part), the PDB ligands, the PDB structures that contain the molecule (method, resolution, release, the protein chains its copies touch with UniProt accessions, VASTTAR, linked activities; optionally also those of its stereoisomers; a summary per protein; select a row to open the PDB entry page), and the molecule links. Select a row to see its parts. |
| **Molecule links** | `derived.molecule_links` filtered by link type, activity source, minimum Tanimoto (slider, migration 0023; within a type the most similar first), subset direction (`stereo_subset`: structure ⊂ activity, activity ⊂ structure, equal sets), same InChI, tautomeric stereo only (`stereo_different`, from migration 0016), ligand (CCD) and activity molecule; key order or a random sample. Each row draws both whole molecules as registered (mixtures, salts and isotopes as recorded) and, where they differ from them, the compared parts. A summary per type and source counts directions and flags. Select a row to see both whole molecules and the compared parts drawn (a part also when it is the only one but differs, e.g. by isotopes), with the differences highlighted (toggle *Highlight differences*; `differences.py`: atoms and bonds outside the largest common substructure, and common atoms or bonds whose isotope, charge, hydrogen count, R/S or E/Z label, or stereo group differs; whole molecule against whole molecule, part against part) (CIP and enhanced-stereo labels), every string representation side by side with equality marked (CXSMILES, InChI, InChIKey of molecule and part, stereo-free SMILES, scaffold, stereoisomer count), the stereoisomer sets with the shared ones, the subset direction in words, and all parts of both molecules. Link type names come from the database, so databases before and after the rename (`parent`/`set_subset` → `processed_identical`/`stereo_subset`) both work. |
| **Targets** | Activity targets by ChEMBL target ID, public target ID (`VASTTAR…`, D20: one per protein sequence set), UniProt accession (D21: also one that another source or SIFTS annotates to the same sequences), or name: sequences, UniProt accessions by source, linked structure targets with example PDB IDs, entry-link counts. A PDB ID shows the entry's chains, ligand × target entries, and linked activity targets. |
| **PDB entry** | Everything about one PDB code: method, resolution, release, DOI. Every ligand, drawn, with its status (kept, excluded by the unwanted list, or no linkable part), copies, contact chains, and link counts. Chains, and the activity targets linked to the entry's targets (with entry links here). The linked activity molecules, the assays and documents behind the links, and the activity values per standard type (counts, pChEMBL statistics, histogram). Also the measurements PDBbind and BindingDB attach to the entry themselves. Filters: one linked ligand, link types, minimum Tanimoto, best links only (under the type and Tanimoto filters: the best remaining link per copy and source). The first tab is a **3D view** ([3D viewer](#3d-viewer)): choose a ligand copy and one of its linked activity targets; each chain and its sequence are coloured by how its residues compare with the target (click a residue in the sequence to zoom to it), the binding site shows side chains, and tables list the binding-site residues (with their UniProt position), the compared chains with their substitutions, and the differences of the chains and the target's sequences from their annotated UniProt entries ([3D viewer](#3d-viewer)). |
| **Entry links** | `derived.entry_link_details` (with the activity's `VASTACT…`, D20) filtered by activity target, PDB IDs, ligand (CCD), activity molecule, link type, source, minimum Tanimoto, best links, and binding-site mutation. The **Tanimoto slider** (off, ≥ 0.5 … ≥ 1.0, also on Molecules) moves in the band steps of the best-link ranking (D4), so *best links only* under a type or Tanimoto filter shows each copy's best remaining link: rank 1 (`level_rank`) at the most specific remaining type (`common.best_links_sql`). Select a row to see both molecules drawn, the activity value, assay, document, and every column. |
| **Compare molecules** | Two molecules (any identifier above, or `a:<id>` / `s:<id>` for core keys) drawn in the same orientation. Atoms outside their maximum common substructure are yellow; common atoms whose CIP label differs are green. Also shows Tanimoto similarity, a property table with differences marked (formula, weight, stereocentres, enhanced stereo, InChIKey blocks, scaffold), and what the database holds for the pair: molecule links and entry links (structure × activity), targets measured for both with the pChEMBL difference (activity × activity), or shared PDB entries (structure × structure). |
| **Compare targets** | Two targets (ChEMBL target ID, UniProt accession, name, PDB ID, `a:<id>` / `s:<id>`): metadata side by side; a pairwise alignment of every sequence pair (Biopython, global with free end gaps, BLOSUM62) with identity, coverage, and substitutions numbered in A or B; for a structure × activity pair, the stored D3 target link, BLAST matches, and entry links. For two activity targets it shows the molecules measured on both, with a pChEMBL scatter plot (selectivity); for two structure targets, their shared ligands. |
| **Tables & SQL** | Any table of any database, with a column filter, a free `WHERE` condition, sorting, and paging, plus a SQL box. On a public explorer only after a login. |
| **About & licences** | What the data are, versions, licences and attribution of each source. |

ChEMBL gives one target ID to a protein and all its variants (CHEMBL1862 is
ABL1 and each ABL1 mutant ChEMBL records). Wherever activity targets are listed
(PDB entry, Targets, Entry links), a *sequence* column and the target labels say
which one a row is: `canonical` (ChEMBL's target without a mutation: the
UniProt sequence) or `variant T315I` (ChEMBL's variants, BindingDB's `[T315I]`
names; several mutations joined by `+`; D16). The names are ChEMBL's preferred
names, without the build's `_variant<n>` suffix.

Columns whose name contains `smiles` or `molfile` (or, failing those, `inchi`)
are drawn with RDKit, for at most 500 rows per table. A table cell's own preview
stays small, so such tables have an *Enlarge a molecule* button: a dialog draws
the chosen row's molecule across its width, and the drawing's full-screen button
fills the screen (drawings are SVGs with four times their shown size as natural
size, `common.ZOOM`, because Streamlit's full-screen view stops there).

Where activity sources are compared in one histogram (activity molecular weight,
pChEMBL values), each source is a step line of its own distribution (% of the
source's entries, counts in the legend and tooltip): as stacked counts, PDBbind's
16,000 entries are about 0.3 % of ChEMBL's and don't show. The pChEMBL chart can
switch back to stacked counts.

**Search suggestions** ([`suggest.py`](suggest.py)). The search fields for molecules
(Molecules, Compare molecules, the ligand and molecule filters of Molecule links and
Entry links) and for targets (Targets, Compare targets, Entry links) suggest names
while one types: ChEMBL preferred names and synonyms (of the build's compounds and their
salt forms, copied into `core.activity_chembl_molecules` and `activity_molecule_names` by
`build activity`, so no ChEMBL database is needed), the CCD names of the build's
PDB ligands, ChEMBL and BindingDB target names, UniProt genes and protein names
(`uniprot_staging`). A suggestion (↑↓ and Enter, or a click) searches the identifier
it stands for (and sets the search mode); Enter on its own searches the typed text
at once, so IDs (VASTMOL…), InChIKeys and SMILES are searched as typed, also when
pasted. The field is a small Streamlit component without a build step
([`search_box.js`](search_box.js), [`search_box.css`](search_box.css)). The names
are read once per database and tier (about 180,000 for molecules and 65,000 for
targets on the full data, 2 s) and searched in memory (about 20 ms; exact first
word, then prefix, then word start, then substring).

All colours come from viridis (`common.VIRIDIS`). Each entity has a fixed
position on it (ChEMBL, BindingDB, PDBbind; activity and structure side).
Light mode uses the 0–0.8 part (no pale yellow on white), dark mode the
0.3–1.0 part (no dark purple on black). The mode comes from
`st.context.theme`. When Streamlit's own theme setting differs from the
system's, Streamlit only reports the correct mode from the second run of a
session, so the first page view can use the other range until you interact
with the page.

## 3D viewer

The PDB entry page embeds [PDBe Mol*](https://github.com/molstar/pdbe-molstar)
(`pdbe-molstar` 3.14.0, Apache-2.0, with Mol* bundled, MIT). Its code is
self-hosted: [`deploy/fetch_molstar.py`](deploy/fetch_molstar.py) downloads
that pinned release from the npm registry, checks its SHA-512, and puts the
plugin, its stylesheet and the licences into `static/molstar/` (gitignored).
Streamlit serves that folder at `/app/static/molstar/`
(`server.enableStaticServing`, set in [`.streamlit/config.toml`](.streamlit/config.toml)
and on the Docker image's command line). The visitor's browser fetches only the
coordinates, from PDBe (`www.ebi.ac.uk`); on the public server from the server's own
`/pdbe/` path instead (`EXPLORER_PDBE_URL=/pdbe/`), which Caddy forwards to PDBe without
the visitor's IP address, cookies, referrer or browser details
([`Caddyfile`](deploy/Caddyfile)), so no visitor data reach EMBL-EBI. Without the files
the tab says how to get them.

```bash
cd explorer
uv run python deploy/fetch_molstar.py    # once; the Docker image does it while building
```

What is coloured ([`residues.py`](residues.py), [`molstar.py`](molstar.py)):
each chain of the entry that has a linked sequence (`derived.sequence_matches.is_linked`)
of the chosen activity target is compared through the stored BLAST alignment
(`derived.sequence_alignments`, first HSP, its btop) with the best-scoring such
sequence. Every SEQRES position (= `label_seq_id`) is then *identical*,
*substituted* (the target has another residue), *missing in target* (a gap in
the target), or *unaligned* (outside the local alignment). Chains without a
linked sequence of the target are *not compared*. The binding site is RCSB's
neighbour residues of the chosen copy (`pdb_staging.ligand_neighbor_residues`,
~5 Å, no coordinates of ours), drawn with side chains in their class colour:
crimson substituted, orange missing, sky blue unaligned, dark teal identical;
the rest of a compared chain is mid grey, chains not compared near white. The
ligand copy has gold carbons and its other atoms in element colours. The
classes are categories, not a scale, so not viridis: the colours were chosen
so that every pair stays apart (OKLab distance ≥ 10) under simulated
protanopia, deuteranopia and tritanopia (`molstar.COLORS`). Hover a residue
for its class and the target's residue. Above the view, Mol*'s sequence panel
shows one chain at a time (switch it in the panel's header) in the same
colours, with white letters on crimson and dark teal: hovering a residue
highlights it in 3D, clicking zooms to it.

**UniProt** ([`uniprot.py`](uniprot.py), D21): below the tables, each compared chain
(without a target: each binding-site chain) and each of the target's own
sequences is aligned with the UniProt entries annotated to it (SIFTS for a
chain, ChEMBL or BindingDB for the target's sequences, as stored in
`ids.public_target_accessions`; sequences from `uniprot_staging`, so `download
uniprot` and `load uniprot` must have run). Local alignment, BLOSUM62; the
table shows the covered UniProt range, identity, the differences in UniProt
numbering (`K103N`, `K103del`, `K103_L104insGSG`), those at binding-site
residues, and ChEMBL's own variant description. A tag or another domain
outside the covered range is not a difference. Below 30 % identity (or 20
aligned residues) no differences are listed. The binding-site table gives each
residue's UniProt position (the chain's first SIFTS entry, else the target's). With "none: binding site only" the site is shown without comparison.

## Public server

With `EXPLORER_MODE=public` the explorer is a website for anyone. PDBbind may
not be redistributed, so its data are hidden from anonymous visitors and shown
only after a login. Without `EXPLORER_MODE=public` nothing of this applies:
the local explorer connects with `DATABASE_URL` and shows everything.

**How PDBbind stays hidden.** The database enforces it, not the pages:

| | anonymous visitor | logged-in user |
|---|---|---|
| PostgreSQL role | `explorer_public` | `explorer_licensed` |
| reads | views in `pub_core`, `pub_derived`, `pub_ids` (the `core`/`derived`/`ids` tables without PDBbind rows), `pdb_staging`, `bindingdb_staging` | `core`, `derived`, `ids`, all staging schemas incl. `pdbbind_staging` |
| the Tables & SQL page (raw tables, free SQL, free `WHERE`) | no | yes |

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
| `EXPLORER_DATABASES` | databases offered, e.g. `linker` (otherwise all the role can connect to) |
| `EXPLORER_USERS_FILE` | the accounts file; default `explorer/users.json` |
| `EXPLORER_STATEMENT_TIMEOUT_MS` | per-statement limit; default 120 000 anonymous, 300 000 otherwise |
| `MATOMO_URL`, `MATOMO_SITE_ID`, `MATOMO_TOKEN` | usage statistics ([Usage statistics](#usage-statistics)); off unless the first two are set |

### Running it on a server

The files are in [`deploy/`](deploy/): a [`compose.yaml`](deploy/compose.yaml)
with PostgreSQL 18, the explorer ([`Dockerfile`](deploy/Dockerfile)), Matomo with MariaDB
([Usage statistics](#usage-statistics)) and Caddy ([`Caddyfile`](deploy/Caddyfile)), which gets the HTTPS certificate and passes
Streamlit's WebSocket through. Only Caddy's ports 80 and 443 are open. The
image build fetches the 3D viewer ([3D viewer](#3d-viewer)), so it needs the
npm registry once. The
server needs no ChEMBL database, since ChEMBL's names and salt forms are in `linker`.
A small cloud server is enough for a few users at once: 4 vCPUs, 8 GB of memory
(the PostgreSQL settings in `.env.example` assume 8 GB) and an 80 GB SSD. `linker`
takes about 31 GB in the database (2026-12-11: `core` 17 GB, `bindingdb_staging` 4 GB,
`derived` 4 GB, `pdb_staging` 3 GB, `ids` 3 GB; 9 GB of it indexes), its dump about
2.5 GB, the Docker images a few GB. A restore drops the old database first, so an update
needs no second copy of it. 2 vCPUs and 4 GB also work, with slower queries (lower
`POSTGRES_SHARED_BUFFERS` to 1GB and `POSTGRES_EFFECTIVE_CACHE_SIZE` to 3GB).

1. On the workstation, dump the databases (custom format, the `pub_` views
   left out), and copy them to the server's `explorer/deploy/dumps/` over ssh:

   ```bash
   explorer/deploy/export_databases.sh /path/with/space      # linker
   rsync -av /path/with/space/ server:LinktotheVast/explorer/deploy/dumps/
   ```

   The `linker` dump contains PDBbind data: copy it only to the server,
   never to a shared place, and delete the local copy afterwards.
2. On the server, `cp deploy/.env.example deploy/.env` and fill it in (the explorer's and
   Matomo's domains, four long random passwords, e.g. `openssl rand -hex 24`: hex only,
   since Docker Compose and the scripts read `$`, `&` and the like as shell syntax).
3. In `explorer/deploy`:

   ```bash
   docker compose up -d postgres
   ./restore_databases.sh          # each dumps/<db>.dump replaces <db>
   ./setup_access.sh               # roles, pub_ views, grants (deploy/sql/)
   docker compose up -d --build    # explorer, Matomo and Caddy
   docker compose run --rm explorer python deploy/manage_users.py add NAME
   ```
4. Set up Matomo ([Usage statistics](#usage-statistics)).
5. Publish the privacy notice ([Privacy notice](#privacy-notice)).

**A database to share.** `export_shareable.sh` dumps `linker` without PDBbind, as a plain
SQL script (`OUTFILE.sql.gz`) that anyone can restore with `psql`. It holds what anonymous
visitors see: `core`, `derived` and `ids` read through the views of
`deploy/sql/linker_access.sql`, plus `pdb_staging`, `bindingdb_staging` and `uniprot_staging`.
The views exist only inside its transaction, which is rolled back, so no filtered copy of the
database is needed. It refuses a database with a schema it doesn't know.

```bash
explorer/deploy/export_shareable.sh data/backups/<name>/linker_public.sql.gz   # ~3 min, 2.4 GB
gunzip -c linker_public.sql.gz | psql -X -q -v ON_ERROR_STOP=1 -d <new database>
```

**Updating the server** after a new build or a code change, with two scripts:

```bash
# workstation: the code, and the dump if given (only the dump files, never a backup folder)
explorer/deploy/push_to_server.sh --host link --dump data/backups/<server dump folder> \
    [--public-copy data/backups/<public dump folder>]
# server: checksums, stop, restore, setup_access.sh, build, start, wait until healthy
cd ~/LinktotheVast/explorer/deploy && ./update_server.sh [--keep-dumps]
```

Without `--dump`, only the code is copied, and `update_server.sh` skips the restore. By hand
the steps are: `docker compose stop explorer`, `./restore_databases.sh`,
`./setup_access.sh`, `docker compose up -d --build`. Run `setup_access.sh` after every restore: the views select
`t.*`, so their columns are fixed when they are made.

### Many visitors

A Streamlit session lives in one Python process, which reruns the page script on every click
and uses about one core. One process serves a few dozen active visitors. For more, the
setup scales out on one larger server (settings in `deploy/.env`, `.env.example`):

- **Several explorer processes.** `EXPLORER_REPLICAS=N` starts N explorer containers. Caddy
  finds them through Docker's DNS and keeps every browser on its process with a cookie
  (`lb_explorer`), because a session's state and media files live in that process. A process
  that is down is skipped (health check). Use about one replica per core that PostgreSQL
  doesn't need.
- **A PDBbind-free database for anonymous visitors.**
  1. Put `linker_public.sql.gz` from `export_shareable.sh` into `deploy/dumps/` next to
     `linker.dump`.
  2. Set `EXPLORER_PUBLIC_DATABASES=linker=linker_public`.
  3. `restore_databases.sh` restores both databases. `setup_access.sh` runs
     `sql/public_db_access.sql` on the copy; it refuses a database that holds PDBbind.

  Anonymous visitors then read plain tables instead of the filtering views in `linker`,
  which makes their queries cheaper, and no PDBbind row is in the database they reach.
  Logged-in users keep reading `linker`. This needs about 30 GB more disk.
- **Bounded resources.**
  - Each process caches at most 2,000 query results and 10,000 drawings.
  - An anonymous visitor's query is cancelled after 30 s with the public copy, 120 s on the
    filtering views (`EXPLORER_PUBLIC_STATEMENT_TIMEOUT_MS`). The dashboard's statistics are
    exempt: they are computed once per process.
  - At most 1,000 Matomo requests wait; more are dropped.
  - Connections: each process opens up to `EXPLORER_POOL_SIZE` + `EXPLORER_POOL_OVERFLOW` per
    tier. Raise `EXPLORER_ROLE_CONNECTION_LIMIT` (rerun `setup_access.sh`) and
    `POSTGRES_MAX_CONNECTIONS` with the replicas (formula in `.env.example`).
  - There is no PgBouncer: in transaction mode it refuses the per-connection settings
    (read-only, statement timeout) that the explorer sends.
- **Browsers cache the 3D viewer's files** for a day (Caddyfile), so the processes don't serve
  them again on every PDB entry page.

**Load test.** `deploy/loadtest/loadtest.py` drives headless browsers (Playwright) through a
typical visit: the pages, two PDB entries, Entry links. It reports the median, 95th
percentile and maximum seconds per step. Run it from another machine than the server, against
a staging copy:

```bash
uv run --with playwright python -m playwright install chromium
uv run --with playwright python explorer/deploy/loadtest/loadtest.py https://staging.example.org \
    --visitors 200 --ramp 120 --out run-200.csv
```

Meanwhile, watch `docker stats` and `pg_stat_activity` on the server.

Measured on the workstation (2026-12-15), with one process, the 1/10 sample in a public copy,
and visitors clicking every 1–4 s (far busier than people):
- 4 visitors: median 0.7 s per step with warm caches. The slowest steps are a PDB entry not
  seen before (4–9 s) and Entry links (5–8 s).
- 20 visitors: median 1.5 s, 95th percentile 13 s.
- The process grew from 520 to 773 MB, so about 12 MB per session.

For 1000 open sessions (of which perhaps 50–100 click at the same moment), plan with:
- 8–10 replicas;
- about 12 GB of RAM for the sessions;
- PostgreSQL with enough memory to keep `linker_public` cached.

That means a dedicated server with about 16 cores, 64 GB RAM and 240 GB NVMe, or a database
server and an explorer server. Matomo can move to a small server of its own. Check the sizing
with the load test before relying on it. Not built yet: a per-IP request limit, which needs a
Caddy build with the `caddy-ratelimit` module.

### Usage statistics

The server runs [Matomo](https://matomo.org) (with its own MariaDB) for usage statistics; its
dashboard is at `https://MATOMO_DOMAIN`, which needs its own DNS record. Streamlit switches
views over a WebSocket, so Matomo's JavaScript snippet would only see the first page load.
Instead the explorer reports to Matomo's tracking API from the server
([`analytics.py`](analytics.py)): a page view for each view a session opens, and the events
`auth/login`, `auth/login_failed`, `auth/login_locked` and `auth/logout`. A visitor is a
Streamlit session (a new one per tab or reload); a logged-in user is sent as Matomo's user
ID, so Matomo's "User IDs" report lists who logged in and when. Nothing runs in the
browser and no cookie is set. Tracking is off while `MATOMO_SITE_ID` is empty.

Once, after `docker compose up -d --build`:

1. Open `https://MATOMO_DOMAIN` and follow the installer. The database step is prefilled
   (host `matomo-db`, user and database `matomo`, password `MATOMO_DB_PASSWORD`). Create the
   superuser, and as the first website the explorer's URL (`https://EXPLORER_DOMAIN`): it
   gets ID 1.
2. Tell Matomo that it runs behind Caddy's HTTPS:

   ```bash
   docker compose exec -u www-data matomo ./console config:set \
       'General.assume_secure_protocol=1' \
       'General.proxy_client_headers[]="HTTP_X_FORWARDED_FOR"' \
       'General.proxy_host_headers[]="HTTP_X_FORWARDED_HOST"'
   ```

3. In Matomo: Administration > Privacy > Anonymize data: anonymize IPs (2 bytes) and
   use the anonymized IP for enrichment; optionally delete raw data after some months.
   Administration > Personal > Security > Auth tokens: create a token for the explorer.
   Without it Matomo sees the explorer container's address instead of the visitor's.
4. Put `MATOMO_SITE_ID=1` and `MATOMO_TOKEN=...` into `deploy/.env` and recreate the
   explorer: `docker compose up -d explorer`.

The visitor's IP (shortened by Matomo), the user name of logged-in users, browser and
language are personal data: mention them in the site's privacy notice.
Browsers that send Do Not Track (`DNT: 1`) or Global Privacy Control (`Sec-GPC: 1`) are
never counted, and the Privacy page has a switch that leaves out the current session.

### Privacy notice

The Privacy page (in the navigation, so on every page) shows `deploy/legal/privacy.md`,
mounted into the container as `EXPLORER_PRIVACY_FILE`. It exists only on the server, since it
holds the operator's address (gitignored). The repository has a template that describes the
server as `deploy/` sets it up: hosting at Hetzner, no access logs, Matomo on the same
server, user accounts, the PDBe proxy, links to other sites, visitors' rights:

```bash
cd explorer/deploy
cp legal/privacy.example.md legal/privacy.md
nano legal/privacy.md           # fill in every [BRACKETED] part, delete the comment
```

The page reads the file on every visit, so a change needs no restart. Hetzner processes the
data on the operator's behalf: conclude its data processing agreement (Auftragsverarbeitung)
in the Hetzner account. Change the notice when the setup changes (another tracker, access
logs, a third-party resource).

**On the workstation's own server** (to try the public mode locally) the
roles and views go into the existing databases:

```bash
docker exec -i linktothevast-postgres-1 psql -U linker -d postgres \
    -v public_password=... -v licensed_password=... -f - < deploy/sql/roles.sql
docker exec -i linktothevast-postgres-1 psql -U linker -d linker -f - < deploy/sql/linker_access.sql
```

The views depend on the `core`/`derived` tables. A migration that drops or
retypes a column of a viewed table fails while they exist: run `DROP SCHEMA
pub_core, pub_derived, pub_ids CASCADE` first, migrate, then `linker_access.sql`
again. Loads that swap a staging schema (`load pdb`, `load bindingdb`, `load
pdbbind`) drop its grants, so run the file after those too.

### Tests

```bash
uv run pytest tests      # the rewrite, password hashes, lockout, Matomo parameters (no database)
```
