# Tests

- `unit/`: offline tests. HTTP is served by a local test server
  (`conftest.py::file_server`, with injected failures and range support) or by
  `httpx.MockTransport`. Parsers run on real data excerpts in
  `fixtures/pdb/`: four CCD blocks, SEQRES records, and a recorded GraphQL
  response for 1IEP, 2RH1, and 4HHB.
- `integration/`: live checks against RCSB, wwPDB, and EBI, marked `network`
  and excluded by default.

```bash
uv run pytest             # unit tests
uv run pytest -m network  # live checks (needs internet)
```

To refresh `fixtures/pdb/graphql_entries.json` after a deliberate query change,
re-run the query in `ligands.QUERY` for the same three entries.
