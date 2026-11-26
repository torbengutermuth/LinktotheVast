# Sequence matching

This package will compare entries in the normalized `sequences` table and
persist queryable alignments and residue-level differences. BLAST and MMseqs2
are candidate search engines; selection, parameters, and executable versions
should be recorded with each run. Expected alignment evidence includes
identity, coverage, coordinates, score, and mutations/substitutions.

`matching.py` is currently a placeholder. The search engine and the meaning of
“match” thresholds have not yet been selected.
