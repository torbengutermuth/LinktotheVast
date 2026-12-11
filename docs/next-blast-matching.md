# BLAST matching: what is implemented, how to run it, what to watch out for

Written on 2026-12-02 on a machine without the data; **run and verified on the
1/10 sample on 2026-12-03** without code changes (§2a), then run on the full
data the same day (§2b). It is the next step after molecule links: compare every structure
sequence with every activity sequence, store the alignments, and link targets
(decision D3). It also prepares the step after that, recording how a ligand's
binding site differs between the PDB structure and the protein the activity was
measured on.

Read [`decisions.md`](decisions.md) D3 and the new D15 next to this file.

## 1. What was added

| File | What it does |
| --- | --- |
| `sequences/fasta.py` | FASTA export; sequences are named by their **MD5**, not by the generated key |
| `sequences/blast.py` | `blastp`/`makeblastdb` command lines, the tabular output format, `BlastParams`, run fingerprint |
| `sequences/btop.py` | expands BLAST's `btop` trace-back into residue positions (for the binding-site step) |
| `sequences/rules.py` | the storage thresholds and the identity rule of D3, in one place |
| `sequences/search.py` | `link sequences`: export → `blastp` per chunk → load into `derived.sequence_alignments` / `sequence_matches` |
| `linking/target_links.py` | `link targets`: the identity rule over the stored matches → `derived.target_links` |
| `linking/sides.py` | the "both sides come from comparable builds" check, shared with `link molecules` |
| `db/models.py`, `migrations/versions/0008_*` | `derived.sequence_alignments`, `sequence_matches`, `target_links`, `run_info`; `core.structure_chains` |
| `ingestion/sources/pdb/entries.py` | fills `core.structure_chains` (needs a `build structure` rerun) |
| `tests/unit/test_sequences.py` | offline tests for the pure parts (FASTA, btop, commands, fingerprint) |

New commands:

```bash
uv run linktothevast link sequences [--threads N] [--chunk-size 2000] \
    [--evalue 1e-5] [--max-target-seqs 5000] [--max-hsps 10] \
    [--min-identity 70] [--min-coverage 50] [--reload-only]
uv run linktothevast link targets [--min-identity 90] [--min-coverage 70] \
    [--max-evalue 1e-10]
```

### How the search is organized

- **Queries are the structure sequences, the database is the activity set.**
  The activity set is the small one (ChEMBL component and variant sequences,
  order 10⁴); the structure set is the large one (unique SEQRES sequences of
  the PDB entries that have a linkable ligand, order 10⁵). One BLAST database,
  many queries.
- **Chunked and resumable.** Queries are written as FASTA chunks of 2,000
  sequences; each chunk's hit file is recorded in `manifest.json` only when it
  is complete (written to `.part`, then renamed). An interrupted search
  continues with the next chunk.
- **The run directory is a cache key.** `DATA_DIR/blast/<fingerprint>/`, where
  the fingerprint covers the BLAST+ version, every parameter that can change a
  hit, and the MD5 of both sequence sets. Same inputs → same directory → no
  search runs twice. Changed inputs → a new directory, the old one is left
  alone.
- **A rebuild of `core` does not throw the search away.** Sequences are named
  by MD5 in the FASTA files, so after `build structure` (which renumbers
  sequences and, through `TRUNCATE ... CASCADE`, empties the derived tables)
  `link sequences --reload-only` maps the existing hit files onto the new keys.
  That is minutes instead of hours.
- **The hit files keep everything; the thresholds only decide what is stored.**
  `blastp` runs at E ≤ 1e-5. Loading stores a sequence pair when its best
  alignment has ≥ 70 % identity over ≥ 50 % of the shorter sequence
  (`--min-identity`, `--min-coverage`). Lowering that costs a `--reload-only`,
  not a new search. The linking rule (90 % / 70 % / 1e-10) is applied later by
  `link targets`, so it can be changed in minutes.
- **No parsing on the way in.** `-outfmt 6` is already valid `COPY ... FROM
  STDIN` input, so the hit files are streamed into a staging table unchanged.

### The new tables

- `derived.sequence_alignments` — one row per stored HSP: identity, alignment
  length, mismatches, gaps, start/end on both sequences, E-value, bit score,
  and **`btop`**. `hsp_index = 1` is the best alignment of the pair; `is_chained`
  marks the HSPs merged into the match (D3 amendment, 2026-12-11).
- `derived.sequence_matches` — one row per sequence pair: its chained HSPs merged
  plus `structure_coverage`, `activity_coverage`, `shorter_coverage`,
  `n_hsps`, and the flags `is_best_for_structure`, `is_best_for_activity`,
  `is_linked`. **This is the "best aligned sequences" table**: for the best
  match of a structure sequence, `WHERE is_best_for_structure`.
- `derived.target_links` — one row per linked (structure target, activity
  target): the strongest linked sequence pair (`best_*`), how many sequences of
  each side are linked, and how many each target has in total.
- `derived.run_info` — `(component, key, value)`, like `core.build_info`:
  BLAST+ version, parameters, thresholds, counts. It replaces the
  `pipeline_runs` table sketched in `data-model.md`, because the derived tables
  are rebuilt completely and a run key on tens of millions of alignment rows
  would only cost space.
- `core.structure_chains` — every polymer chain of a kept PDB entry
  `(pdb_id, asym_id)` with `auth_asym_id`, `polymer_type`, organism, and the
  `structure_sequence_id` it carries. **The missing join** between a ligand
  contact and a sequence (see §4).

## 2. Run book for the PC with the data

```bash
docker compose up -d
blastp -version                      # install BLAST+ first if this fails
uv run alembic upgrade head          # migration 0008

# 1/10 sample first (D14), in the linker_sample database
export SAMPLE_URL='postgresql+psycopg://...@localhost:5432/linker_sample'
DATABASE_URL=$SAMPLE_URL uv run alembic upgrade head

# structure_chains is new, so the structure side has to be built again;
# that empties derived.molecule_links, hence link molecules afterwards
uv run linktothevast build structure --sample 10 --database-url "$SAMPLE_URL"
uv run linktothevast link molecules   --database-url "$SAMPLE_URL"
uv run linktothevast link sequences   --database-url "$SAMPLE_URL" --threads 8
uv run linktothevast link targets     --database-url "$SAMPLE_URL"

# then the full data
uv run pytest -m postgres -k "migration or build"   # alembic check, model/migration match
uv run linktothevast build structure
uv run linktothevast link molecules
uv run linktothevast link sequences --threads 12
uv run linktothevast link targets
```

Order matters: `build structure|activity` → `link molecules` → `link sequences`
→ `link targets`. Every build empties the derived tables by design.

Rough expectations (guesses, not measurements): ~10⁵ structure sequences
against ~10⁴ activity sequences, ~50 chunks, a few hours of `blastp` on a dozen
threads, a few GB of hit files, and 10⁶–10⁷ stored alignments. If the hit files
are much larger than that, raise `--min-identity`; if `blastp` is much slower,
lower `--max-target-seqs` (see the pitfalls).

The sample run (§2a) worked on the first attempt, and migration 0008 passes
`alembic check`. There are still no automated tests for the SQL in `search.py`
and `target_links.py`; the sample run is their only check so far.

## 2a. Sample run, 2026-12-03

On `linker_sample` (1/10, D14), BLAST+ 2.16.0 from Ubuntu's `ncbi-blast+`,
10 threads, default parameters. A sample built before 2026-12-01 has no
recorded tautomer limit, so `link molecules` refuses it until the side is
rebuilt (expected).

| Step | Time | Result |
| --- | --- | --- |
| `build structure --sample 10` | 17 s | 98,205 `structure_chains`, 16,535 sequences (355 < 30 residues) |
| `link sequences --threads 10` | 1:43 (blastp 95 s, 9 chunks of ~12 s) | 16,180 × 7,759 sequences, 443,748 hits (250 MB of hit files), 22,303 alignments, 20,328 sequence pairs, 12,917 linked |
| `link targets` | 1 s | 22,502 target links; 3,835 of 8,576 structure targets and 3,471 of 8,261 activity targets linked |

Extrapolated to the full data (about 10x the structure sequences, 2x the
activity sequences): roughly half an hour of `blastp` and a few GB of hit
files, far less than the guess above.

Checks of §3:

- (b) all 449 sequences present verbatim on both sides have a linked 100 %
  match: nothing is lost to `-max_target_seqs` or the E-value.
- (c) identity bands from 90 to 100 % all populated; 7,445 links at exactly 100 %.
- (d) 1IEP is not in the sample; other ABL structures (3MS9, 3HMI) link to
  ABL1, Bcr/Abl, ABL2, and the T315I variant target (99.65 %, the one
  mismatch).
- (e) the largest fan-outs (up to 186 activity targets for one structure
  target) are recent cereblon ternary complexes (9XZG, 9SAI, 9OTY), which link
  to every ChEMBL complex containing cereblon or the partner protein: pitfall 8,
  for entry linking to resolve through the contacts.
- (f) 9,507 of 15.7 million neighbour residues have no position.
- (g) 199,929 of 200,000 sampled residues agree with the letter at that
  position of the stored SEQRES sequence, 2 disagree: the binding-site mapping
  can be built on `target_seq_id`.
- (h) every protein contact of the sample's entries has a chain row with a
  sequence; glycan (branched) contacts have none, as expected. Four nucleic
  acid chains carry a "protein" sequence (poly-G or all `X`, labelled
  `mol:protein` in `pdb_seqres.txt`); none can match anything.

Caching: a second `link sequences` searches no chunk; after
`build structure` (new keys, derived tables emptied) `link sequences
--reload-only` and `link targets` reproduce the same counts and the same
checksum over all matches; `link targets --min-identity 95` relinks in 1 s.

## 2b. Full run, 2026-12-03

The whole pipeline on `linker` (PDB release 2026-11-26, ChEMBL 37, BLAST+
2.16.0, 12 logical CPUs), without code changes. Log:
`data/builds/full_run_2026-12-03.log`.

| Step | Time | Result |
| --- | --- | --- |
| `build structure` | 2 min | 47,338 molecules, 89,240 sequences, 595,962 chains, 200,013 entries, 740,916 ligand copies |
| `build activity` (10 workers) | 65 min (standardization 50 min) | 1.92 million molecules, 15,745 targets, 14,308 sequences, 10.8 million entries |
| `link molecules` | 5 min (scaffold 292 s) | identical 11,918; parent 1,283; set_subset 12,723; stereo_different 5,134; scaffold 6.6 million |
| `link sequences --threads 10` | 17 min (blastp 997 s, 44 chunks of ~23 s) | 86,436 × 14,299 sequences, 3.7 million hits (1.9 GB), 184,140 alignments, 167,950 pairs, 101,284 linked |
| `link targets` | 6 s | 254,059 target links; 27,181 of 63,145 structure and 10,753 of 15,745 activity targets linked |
| `link entries` | 16 min | 2.79 million entry links, 742,573 best links for 69,589 ligand copies (`cases.md` case 9) |

Total 1 h 46 min. The activity build dominates (standardizing 1.9 million
ChEMBL structures); BLAST took about half the time extrapolated from the
sample. 3QRJ gives the same result as on the sample (§4a).

## 3. Checks to run before trusting the result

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

## 4. The step after: binding-site differences

What you want to record: for a linked (structure entry, activity entry) pair,
the residues around the ligand in the structure, and whether the protein the
activity was measured on has the same residue there. The chain is:

```
ligand instance (pdb_staging.ligand_instances)
  → ligand_chain_contacts (ligand_asym_id, target_asym_id, min_distance)
  → ligand_neighbor_residues (target_seq_id = position in the chain's sequence,
                              target_comp_id, distance)
  → core.structure_chains (pdb_id, asym_id) → structure_sequence_id      <- new
  → derived.sequence_matches / sequence_alignments (btop, start positions)
  → sequences/btop.py position_map() → position in the activity sequence
  → compare the two residues
```

`sequences/btop.py` already does the last mapping step:
`position_map(btop, structure_start, activity_start)` gives
structure position → activity position (`None` for a gap), and
`substitutions(...)` gives only the columns where the residues differ.

A table for it (not written yet) would be one row per (structure entry, ligand
instance, chain, activity sequence, binding-site residue) with: the position on
both sides, both residues, the minimum distance, and a classification —
`identical`, `substituted`, `gap`, `outside_alignment`. Aggregated per entry
link: how many binding-site residues differ, and which. Points to settle first:

- **Which cutoff.** `ligand_neighbor_residues` is RCSB's precomputed ~5 Å
  neighbourhood (no coordinates are downloaded, D1). Anything tighter is a
  query filter on `distance`; anything wider needs coordinates, which is a
  design change, not an addition.
- **Modified residues.** `target_comp_id` can be `MSE`, `PTR`, `SEP`, … The CCD
  is loaded, so `ccd_components.one_letter_code` and `parent_comp_id` give the
  letter to compare with. Decide whether a modified residue counts as a
  difference (phosphotyrosine vs tyrosine is chemistry, not a mutation).
- **`X` in SEQRES.** Unknown residues (`UNK`) are `X` and BLAST scores them as
  mismatches, so a binding site full of `X` looks mutated when it is only
  unmodelled.
- **Several chains per site.** A ligand usually touches two or more chains, and
  in a complex those chains map to different sequences, possibly to different
  activity targets. The record has to be per chain, aggregated afterwards.
- **ChEMBL variants are the cross-check.** `activity_targets.mutation` already
  names the mutation ChEMBL recorded (`T315I`). Where the alignment finds a
  substitution at a binding-site residue, it should agree with that string —
  a free validation of the whole chain, and worth reporting per run.
- **Numbering.** The position in the activity sequence is the UniProt position
  for an unmutated ChEMBL component sequence; the position in the structure
  sequence is the SEQRES index, not the author numbering shown in the PDB.
  Store `target_auth_seq_id` as well, or nobody will recognize the residue.

## 4a. Validation case: 3QRJ (reproduced 2026-12-03)

The BioChemGraph publication uses PDB 3QRJ as its example: ABL1 kinase domain
with the engineered mutation T315I in the binding site, ligand 919
(rebastinib, CHEMBL1738757), target CHEMBL1862. Only assay CHEMBL5108948,
which has ChEMBL's T315I variant sequence, matches the structure at 100 %; the
assays a UniProt mapping assigns otherwise carry the wild-type T315 in the
binding site. 3QRJ and CHEMBL1862 are sample extras (D14), so the case is in
every sample build. Reproduced on `linker_sample` with ChEMBL 37:

- `919` ↔ `CHEMBL1738757`: molecule link `identical`.
- Binding site of 919 (RCSB neighbour residues, both chains): 23 residues,
  among them Ile315 (SEQRES position 93) at 3.7 Å.
- Target links of 3QRJ: `Tyrosine-protein kinase ABL1_variant8` (T315I)
  100.000 % identity over 271 residues (97.8 % of the 277-residue SEQRES), no
  mismatch. The wild-type target and the 21 other ABL1 variant targets reach
  99.26–99.63 % and are linked as well (≥ 90 %), each with I315T, and some
  with a second binding-site difference (F317L/V/I, V299L, F359V, V379I).
- Rebastinib on ABL1 in ChEMBL 37: 21 activities (the publication, on an older
  release, had 5 assays). The 8 on variant 801 (T315I; CHEMBL5108948,
  CHEMBL5680952, ...) have no binding-site difference, IC50 4–6.6 nM. The 12
  on the wild-type target and the one on H396P differ at Ile315: IC50
  0.75–2 nM, and a Kd of 317 nM (CHEMBL3991603), so values on either side of
  the T315I measurements, as the publication notes.
- Not reproducible here: the identity against the ATOM sequence (98.10 % for
  chain B in the publication) needs coordinate files, which are not
  downloaded (D1).

The binding-site differences were first computed with an ad-hoc script;
since `link entries` (D4) the pipeline produces them for every entry link:
in `derived.entry_link_details` for 3QRJ, the 8 T315I activities have
`has_site_mutation = false` (22 of 22 site residues identical per copy), the
13 others `site_mutations = 'A:I315T'` (copy C) or `'B:I315T'` (copy D).

## 5. Problems to expect

**Already handled, but worth knowing**

1. *A rebuild of `core` invalidates every derived row.* Keys are generated per
   build. Hence MD5-keyed FASTA files and `--reload-only`.
2. *E-values depend on the size of the searched database.* With the real size,
   the same alignment gets a different E-value in a sample run than in a full
   one. `BlastParams.dbsize` is therefore fixed at 1e9 and recorded. Do not
   compare E-values with other tools' output.
3. *Coverage can exceed 100 % if computed from the alignment length* (an
   insertion in the other sequence makes the alignment longer than the
   sequence). Coverage here is the alignment's **span** (`end - start + 1`)
   over the sequence's length.
4. *Several HSPs per pair.* Repeats, multi-domain chains, and tandem constructs
   produce several alignments. D3 says "identity on the best HSP", so the best
   HSP (by bit score) decides, and `--max-hsps 10` keeps the others for
   inspection. Note that coverage therefore does **not** sum several domains:
   a chain that matches a ChEMBL sequence in two separate blocks of 40 % each
   does not reach 70 % and is not linked. *Changed on 2026-12-11 (D3 amendment):*
   collinear HSPs are chained and merged (`sequences/hsp_chain.py`), so an
   interrupted construct (a fusion insert, an S1S2 domain) is judged as a whole;
   two domains aligned to the same stretch are still not summed.

**Open risks**

5. **`-max_target_seqs` is applied during the search, not afterwards.** Set too
   low, it drops hits that would have passed; and BLAST's own documentation is
   misleading about it. The default is 500, this code uses 5,000. The ≥ 90 %
   hits we care about are the top-scoring ones, so they are safe, but check (b)
   in §3 confirms it on the data: if an identical sequence pair is missing, the
   limit (or the E-value) cut it.
6. **The search runs in one direction only** (structure → activity). BLAST's
   heuristic is not symmetric, so a few hits that the reverse direction would
   find can be missing. At ≥ 90 % identity this is marginal; one reverse run as
   a one-off check (swap the two sides by hand) would quantify it.
7. **PDB chains are constructs, ChEMBL sequences are full-length proteins.**
   Expect systematic misses from this, and nothing in the thresholds fixes all
   of them:
   - a crystallized **domain** (kinase domain out of a 900-residue protein) is
     the shorter sequence, covered well → links (this is why D3 uses the
     shorter sequence);
   - a **fusion construct** (GPCR with T4 lysozyme or BRIL inserted) is longer
     than the receptor, and the receptor part may cover less than 70 % of the
     full-length ChEMBL sequence → no link, although the README's own 2RH1
     example is exactly this case. Worth measuring once the first full run
     exists: how many linked and unlinked pairs have `structure_coverage` far
     below `activity_coverage`.
   - **expression tags** (His tags, thrombin sites) lower identity slightly;
     harmless at a 90 % threshold.
8. **A linked target does not mean the ligand is near the matched chain.**
   A structure target is *every* protein chain of the entry (D1), so a receptor
   fused to lysozyme also links to a lysozyme activity target, and a nanobody
   or antibody Fab in the entry links to whatever matches it. Entry linking
   (D4) must check the contacts; that is what `core.structure_chains` is for.
   Until then, do not read `target_links` as "this structure shows this
   activity's protein".
9. **Fan-out.** Any sequence that occurs in many PDB entries (lysozyme,
   trypsin, HIV protease, carbonic anhydrase) belongs to many structure
   targets, so `tmp_pairs` in `link targets` is much larger than the number of
   linked sequence pairs. If that step runs out of temporary space, raise
   `work_mem`/`temp_file_limit` or materialize it per identity band.
10. **`X` residues and non-standard letters.** `clean_sequence` turns anything
    outside `A`-`Z` into `X`; chains with long unmodelled stretches lose
    identity. Nothing is dropped, but such chains link less often.
11. **Short sequences are not searched at all** (< 30 residues, D3). Peptide
    chains in the PDB are often shorter, so entries whose only protein chain is
    a short peptide get no target link. Deliberate, but it should be reported:
    count them after the first full run.
12. **BLAST+ version drift.** The version is part of the cache fingerprint, so
    a system upgrade starts a new run directory and a fresh search. That is
    correct but surprising when the disk is nearly full. Old directories can be
    deleted by hand.
13. **Disk.** The hit files plus `sequence_alignments` with `btop` are the
    largest derived data so far. `btop` is far smaller than storing both
    aligned strings, but still hundreds of bytes per alignment. Watch
    `DATA_DIR/blast/` and the size of the `derived` schema.

## 6. Decisions for the owner

1. **Cross-side only.** D3 says "every sequence is compared with every other
   sequence"; this implements structure × activity, which is all that entry
   linking needs. Comparisons *within* a side (redundancy of the PDB,
   clustering of ChEMBL targets) are not run. Confirm.
2. **Storage thresholds** (70 % identity, 50 % coverage) as the cheapest way to
   keep the option of relaxing the link rule. Lower them if the band below 70 %
   is interesting; the cost is table size, not search time.
3. **`derived.run_info` instead of `pipeline_runs`** and no run key on the rows
   (§1). If links from several runs ever have to coexist, this has to change.
4. **One entry per `(pdb_id, asym_id)` in `core.structure_chains`**, including
   DNA/RNA chains (with no sequence). Glycan ("branched") contact targets have
   no chain row at all; check (h) says how many contacts that affects.
