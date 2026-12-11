# Sequences and target linking

This package compares all sequences with BLAST and links targets. See decisions
D3 and D15 in [`../../../docs/decisions.md`](../../../docs/decisions.md), and
the run book and risk list in
[`../../../docs/next-blast-matching.md`](../../../docs/next-blast-matching.md).

**Status (2026-12-03): verified on the 1/10 sample** (BLAST+ 2.16.0, results
in `next-blast-matching.md` §2a), run on the full data the same day (§2b). BLAST+ is an
external program and must be installed separately (`apt install ncbi-blast+`,
bioconda, or a container).

## Modules

| Module | What it does |
| --- | --- |
| [`sites.py`](sites.py) | binding-site comparison: classifies a ligand's neighbour residues through an alignment's `btop` as identical, substituted, gap, or unaligned (D4) |
| [`target_match.py`](target_match.py) | which sequence pairs count for one target: several for complex-like target types, otherwise the single best-fitting sequence (D4) |
| [`merge.py`](merge.py) | merges the distinct sequence pairs behind one entry link into one identity, coverage, and bit score (D4) |
| [`fasta.py`](fasta.py) | FASTA export; every sequence is named by its MD5, and sequences shorter than 30 residues are left out (D3) |
| [`blast.py`](blast.py) | `makeblastdb`/`blastp` command lines, the tabular output format, `BlastParams`, and the run fingerprint |
| [`rules.py`](rules.py) | the storage thresholds and the identity rule of D3, in one place |
| [`btop.py`](btop.py) | expands BLAST's `btop` trace-back into residue positions, for the binding-site comparison |
| [`search.py`](search.py) | `linktothevast link sequences`: export, run `blastp` per chunk, load the hits |

Target linking itself lives next door, in
[`../linking/target_links.py`](../linking/target_links.py)
(`linktothevast link targets`).

## What a run does

1. **Deduplicate:** already done by the builds; `core.structure_sequences` and
   `core.activity_sequences` hold each sequence once.
2. **Search:** the activity sequences become the BLAST database (the smaller
   set), the structure sequences the queries, in chunks of 2,000. Hits are
   written per chunk to `DATA_DIR/blast/<fingerprint>/hits/`, and
   `manifest.json` records a chunk only once its file is complete, so an
   interrupted search resumes.
3. **Store:** `derived.sequence_alignments` keeps every stored HSP with its
   identity, mismatches, gaps, start and end on both sequences, E-value, bit
   score, and `btop`; `derived.sequence_matches` keeps one row per sequence
   pair with its chained HSPs merged (`hsp_chain.py`, D3 amendment of
   2026-12-11), the coverages, and the flags
   `is_best_for_structure`, `is_best_for_activity`, and `is_linked`.
   `derived.run_info` records the BLAST+ version, the parameters, and the
   thresholds.
4. **Link targets:** two targets are linked if at least one of their sequence
   pairs passes the rule of D3 (identity ≥ 90 % over the chained HSPs, the alignment
   covering ≥ 70 % of the shorter sequence, E ≤ 1e-10). Every link keeps the
   strongest pair and how many sequences of each side are linked; nothing is
   ranked or filtered (D3).

## Two things that are easy to get wrong

- **The thresholds are in three layers on purpose.** `blastp` searches at
  E ≤ 1e-5 and the hit files are never filtered; loading stores pairs from
  70 % identity and 50 % coverage; linking applies 90 % / 70 % / 1e-10. So a
  lower link threshold costs a `link targets` run (minutes), a lower storage
  threshold a `link sequences --reload-only` (minutes), and only a different
  BLAST parameter costs a new search (hours).
- **Hits survive a rebuild of `core`, derived rows do not.** The generated keys
  change with every build, so the derived tables are emptied; the FASTA and hit
  files are named by sequence MD5 and stay valid. `--reload-only` maps them
  onto the new keys.
