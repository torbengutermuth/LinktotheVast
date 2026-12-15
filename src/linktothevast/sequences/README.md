# Sequences and target linking

This package compares the structure sequences with the activity sequences
using BLAST and links targets. The rules are D3 and D15 in
[`../../../docs/decisions.md`](../../../docs/decisions.md). BLAST+ (2.16.0 on
the current runs) is an external program and must be installed separately
(`apt install ncbi-blast+`, bioconda, or a container).

## Modules

| Module | What it does |
| --- | --- |
| [`sites.py`](sites.py) | binding-site comparison: classifies a ligand's neighbour residues through an alignment's `btop` as identical, substituted, gap, or unaligned (D4) |
| [`target_match.py`](target_match.py) | which sequence pairs count for one target: several for complex-like target types, otherwise the single best-fitting sequence (D4) |
| [`merge.py`](merge.py) | merges the distinct sequence pairs behind one entry link into one identity, coverage, and bit score (D4) |
| [`fasta.py`](fasta.py) | FASTA export; every sequence is named by its MD5, and sequences shorter than 30 residues are left out (D3) |
| [`blast.py`](blast.py) | `makeblastdb`/`blastp` command lines, the tabular output format, `BlastParams`, and the run fingerprint |
| [`rules.py`](rules.py) | the storage thresholds and the identity rule of D3, in one place |
| [`hsp_chain.py`](hsp_chain.py) | chains a pair's collinear HSPs and merges their identity, coverage and bit score (D3) |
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

## Checks after a run

Run these on a new build before trusting the result. (b) must return 0: a
sequence that exists verbatim on both sides must have a linked 100 % match.

```sql
-- a) Sizes, and what the 30-residue rule of D3 drops.
SELECT count(*) AS sequences, min(length), max(length), round(avg(length)) AS mean,
       sum(length) AS residues, count(*) FILTER (WHERE length < 30) AS too_short
FROM core.structure_sequences;
SELECT count(*) AS sequences, min(length), max(length), round(avg(length)) AS mean,
       sum(length) AS residues, count(*) FILTER (WHERE length < 30) AS too_short
FROM core.activity_sequences;

-- b) Nothing was silently lost: every sequence that exists on both sides
--    verbatim must have a 100 % match. This must return 0.
SELECT count(*)
FROM core.structure_sequences s
JOIN core.activity_sequences a USING (sequence_md5)
LEFT JOIN derived.sequence_matches m
       ON m.structure_sequence_id = s.structure_sequence_id
      AND m.activity_sequence_id = a.activity_sequence_id
WHERE m.identity IS DISTINCT FROM 100.000 OR NOT m.is_linked;

-- c) Where the target links come from, by identity band.
SELECT width_bucket(best_identity, 90, 100, 10) AS band, count(*)
FROM derived.target_links GROUP BY 1 ORDER BY 1;

-- d) Spot check: imatinib in 1IEP should reach ChEMBL's ABL1.
SELECT t.pref_name, t.organism, l.best_identity, l.best_coverage,
       l.n_linked_structure_sequences, l.n_structure_sequences
FROM core.structure_entries e
JOIN derived.target_links l USING (structure_target_id)
JOIN core.activity_targets t USING (activity_target_id)
WHERE e.pdb_id = '1IEP'
ORDER BY l.best_identity DESC LIMIT 20;

-- e) How many activity targets a structure target links to (the fan-out that
--    entry linking will have to deal with).
SELECT n_links, count(*) FROM (
    SELECT structure_target_id, count(*) AS n_links
    FROM derived.target_links GROUP BY 1
) q GROUP BY 1 ORDER BY 1 DESC LIMIT 20;
```

And the two checks the **binding-site step depends on** — run these before
designing it further:

```sql
-- f) Can a close residue be placed in a sequence at all? target_seq_id is the
--    1-based position in the entity sequence; if it is often NULL, the mapping
--    needs data that is not downloaded (auth → label numbering).
SELECT count(*) AS residues,
       count(*) FILTER (WHERE target_seq_id IS NULL) AS without_position
FROM pdb_staging.ligand_neighbor_residues;

-- g) Does that position really index into the stored SEQRES sequence?
--    Compare the residue's CCD code with the letter at that position.
WITH sampled AS (
    SELECT n.target_seq_id, n.target_comp_id, q.sequence, q.source
    FROM pdb_staging.ligand_neighbor_residues n
    JOIN pdb_staging.polymer_chains p
      ON p.entry_id = n.entry_id AND p.asym_id = n.target_asym_id
    JOIN pdb_staging.seqres q
      ON q.entry_id = p.entry_id AND q.auth_asym_id = p.auth_asym_id
    WHERE n.target_seq_id IS NOT NULL AND p.polymer_type = 'Protein'
    LIMIT 200000
)
SELECT s.source,
       count(*) AS checked,
       count(*) FILTER (WHERE substr(s.sequence, s.target_seq_id, 1)
                             = left(c.one_letter_code, 1)) AS agree,
       count(*) FILTER (WHERE substr(s.sequence, s.target_seq_id, 1)
                             <> left(c.one_letter_code, 1)) AS disagree
FROM sampled s
LEFT JOIN pdb_staging.ccd_components c ON c.comp_id = s.target_comp_id
GROUP BY s.source;

-- h) Are the chains the ligands touch in core.structure_chains?
SELECT lc.target_kind,
       count(*) AS contacts,
       count(ch.pdb_id) AS with_chain_row,
       count(ch.structure_sequence_id) AS with_sequence
FROM pdb_staging.ligand_chain_contacts lc
LEFT JOIN core.structure_chains ch
       ON ch.pdb_id = lc.entry_id AND ch.asym_id = lc.target_asym_id
GROUP BY lc.target_kind;
```

If (g) disagrees for a noticeable share of rows, especially for one `source`,
the SEQRES string and RCSB's residue positions are not the same coordinate
system, and the binding-site mapping has to be built on something else (the
entity sequence as RCSB returns it, stored per chain).

## Pitfalls

- **`-max_target_seqs` is applied during the search**, not afterwards. Set
  too low, it drops hits that would have passed. The code uses 5,000; check
  (b) above shows if it cuts anything.
- **The search runs in one direction** (structure → activity). BLAST's
  heuristic is not symmetric, so a few hits of the reverse direction can be
  missing; at ≥ 90 % identity this is marginal.
- **Constructs against full-length proteins.** A crystallized domain is the
  shorter sequence and covers well (hence coverage of the shorter sequence).
  Fusion inserts, deleted loops and split domains are handled by chaining
  HSPs (D3); expression tags lower identity slightly.
- **A target link is not an entry link.** A structure target is every protein
  chain of the entry, so a fusion partner or a nanobody links to whatever
  matches it. Entry linking (D4) checks which chains the ligand touches.
- **Fan-out.** Sequences in many PDB entries (lysozyme, trypsin, HIV protease)
  make the intermediate pairs of `link targets` much larger than the result;
  raise `work_mem`/`temp_file_limit` if it runs out of temporary space.
- **`X` and non-standard letters:** `clean_sequence` turns anything outside
  `A`-`Z` into `X`; chains with long unmodelled stretches link less often.
- **Short chains** (< 30 residues) are not searched, so entries whose only
  protein chain is a peptide get no target link.
- **BLAST+ version drift:** the version is part of the fingerprint, so an
  upgrade starts a new run directory and a fresh search. Old directories under
  `DATA_DIR/blast/` can be deleted by hand.
