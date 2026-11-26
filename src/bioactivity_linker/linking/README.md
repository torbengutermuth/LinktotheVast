# Structure/activity linking

This package will combine PDB structure and chain data with bioactivity
records from PDBBind, ChEMBL, and BindingDB. It will use sequence-alignment and
molecule-registry results to create explicit, queryable links and preserve
the evidence for each link.

At minimum, results should distinguish link existence, sequence identity and
coverage, and whether the molecules are identical, related, or unmatched.
Persist source provenance and matching-run details; keep evidence dimensions
available as columns rather than only a composite score. `service.py` is a
placeholder and does not generate links yet.
