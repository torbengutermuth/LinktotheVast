# Tests

- `unit/`: offline tests. HTTP is served by a local test server
  (`conftest.py::file_server`, with injected failures and range support) or by
  `httpx.MockTransport`. Parsers run on real data excerpts in
  `fixtures/pdb/`: four CCD blocks, SEQRES records, and a recorded GraphQL
  response for 1IEP, 2RH1, and 4HHB.
  `fixtures/pdbbind/index/` (v2020 layout) and `fixtures/pdbbind_r1/index/`
  (v2020.R1 layout) hold PDBbind index lines in the real formats, written by
  hand with made-up values: PDBbind may not be redistributed, so no real
  lines are committed. The ligand-name forms are the ones found in the real
  R1 file (`_Y3`, `SIA-GAL`, `FMN ox`, ...).
  `unit/test_sequences.py` covers the pure parts of the BLAST step (FASTA,
  `btop` expansion, command lines, run fingerprint); it needs no BLAST+
  installation, and was written on 2026-12-02 without being run.
- `integration/`: live checks against RCSB, wwPDB, and EBI, marked `network`,
  and checks against PostgreSQL, marked `postgres`. Both are excluded by
  default. `postgres` tests use the server from `DATABASE_URL` but each
  creates and drops its own `linker_test_*` database (`make_pg_database`
  creates more than one, e.g. a fake ChEMBL database for
  `test_core_build.py::test_build_activity`).
  `test_core_build.py::test_pdbbind_activities` loads the PDBbind fixtures
  on top of both sides and checks that a PDBbind activity links to its own
  complex.

Unit tests never read your `.env`: the `isolated_settings` fixture in
`conftest.py` removes it and the `DATA_DIR`/`DATABASE_URL` variables.

```bash
uv run pytest             # unit tests
uv run pytest -m network  # live checks (needs internet)
uv run pytest -m postgres # database checks (needs `docker compose up -d`)
```

To refresh `fixtures/pdb/graphql_entries.json` after a deliberate query change,
re-run the query in `ligands.QUERY` for the same three entries.
