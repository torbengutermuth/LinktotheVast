# Sequences and target linking

This package compares all sequences with BLAST and links targets. See decision
D3 in
[`../../../docs/decisions.md`](../../../docs/decisions.md).

## Planned responsibilities

1. **Deduplicate** identical amino-acid sequences from all targets so each
   one is stored once.
2. **BLAST all-against-all:** build a BLAST database of the unique sequences
   and run `blastp` with every sequence as a query. Store hits with identity,
   alignment length, coverage of both sequences, mismatches, gaps, E-value, and
   bit score.
3. **Link targets:** two targets are linked if at least one sequence pair
   passes the identity rule: ≥ 90 % identity on the best HSP, the alignment
   covers ≥ 70 % of the shorter sequence, and E-value ≤ 1e-10. Sequences
   shorter than 30 residues are not BLASTed.
4. **Keep all links:** each target link records the best identity and how many
   sequences of each target are linked. Choosing the best match among several
   linked targets is a later step.

BLAST+ is an external program and must be installed separately (system
package, bioconda, or a container). Record its version and parameters with
each run.

`matching.py` is currently a placeholder.
