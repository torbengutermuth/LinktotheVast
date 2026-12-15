# Structure/activity entry linking

This package links structure entries to activity entries. See decisions D4,
D6, and D9 in [`../../../docs/decisions.md`](../../../docs/decisions.md).

## Rule

A structure entry and an activity entry are linked **only if both** of these exist:

- a molecule link between the structure entry's molecule and the activity
  entry's molecule, and
- a target link between the structure entry's target and the activity entry's
  target.

## Implemented: molecule links

[`molecule_links.py`](molecule_links.py) (`linktothevast link molecules`)
fills `derived.molecule_links`: one row per structure molecule and activity
molecule with their most specific link type (D2): `identical` (same registration
hash of the whole molecule, D19; same CXSMILES and InChI before 2026-12-09),
`processed_identical` (same registration hash of a linkable part), `stereo_subset` (same stereo-free SMILES, one part's
enumerated stereoisomers within the other's, either direction, recorded in
`subset_direction`), `stereo_different` (same stereo-free SMILES;
`tautomeric_stereo_only` if the parts' tautomer hash layers agree), `scaffold` (same Bemis–Murcko scaffold with at
least 7 heavy atoms, or a sugar ring on the allow-list; `--min-scaffold-atoms`,
`../molecules/scaffolds.py`), `similar` (Tanimoto ≥ 0.5 over Morgan fingerprints of the
parts' stereo-free canonical tautomer; `--min-tanimoto`, `../molecules/similarity.py`).
Types 1–5 are one SQL statement each over the representations of D13, run most specific
first with `ON CONFLICT DO NOTHING`; for `similar`, both sides' distinct stereo-free parts
are fingerprinted, searched in Python (popcount bounds, threads) and the hits copied back.
Every link stores its `tanimoto` (1 at levels 1–4). The links refer to the current builds'
keys: both sides must come from the same sample (D14) and registration (D19;
`link molecules` refuses older builds), and every build empties the table.

## Implemented: target links

[`target_links.py`](target_links.py) (`linktothevast link targets`) fills
`derived.target_links` from the alignments that `link sequences` stored
(`../sequences/`, decisions D3 and D15): two targets are linked if at least one
of their sequence pairs reaches 90 % identity over its chained HSPs (D3 amendment,
2026-12-11), covering 70 % of
the shorter sequence, with E ≤ 1e-10. Each link keeps the strongest linked
sequence pair and how many sequences of each side are linked, out of how many
the targets have. The thresholds are options, and the run records them in
`derived.run_info` and on `sequence_matches.is_linked`.

A target link is **not** a statement that the ligand sits on the matched chain:
a structure target is every protein chain of the PDB entry (D1), so a receptor
with a T4-lysozyme fusion also links to a lysozyme activity target. Entry
linking has to check the contacts, through `core.structure_chains` and
`pdb_staging.ligand_chain_contacts`.

## Implemented: entry links

[`entry_links.py`](entry_links.py) (`linktothevast link entries`, D4)
links each ligand copy of a structure entry to the activity entries whose
molecule is linked to the ligand's, if a linked sequence pair joins a chain
the copy touches to a sequence of the activity's target. Per (copy, activity
target) it compares the binding site with the target's sequence
(`../sequences/sites.py`): every neighbour residue on a compared chain is
identical, substituted, gap, or unaligned in the chained HSPs' `btop`s. A copy
none of whose protein site residues is compared (`site_coverage` 0) is flagged
`site_outside_match`.
`derived.entry_links` holds the links; `derived.entry_link_details` one
lookup row per link with all identifiers, the molecule link, the identity,
and the binding-site mutations (`A:I315T`). [`selection.py`](selection.py)
holds the rules for the best link of every ligand copy (`is_best_link`,
`target_rank`, and `level_rank` at every level): most specific molecule link type, then
the Tanimoto band (0.1), site coverage, mutations, matched sequences, bit score, identity,
target type, and the exact coefficient; complex-like
target types may count several sequences, all others only one. Run it last:
`link molecules` → `link sequences` → `link targets` → `link entries`; each
earlier step empties the entry links.

## Validation

PDBbind's and BindingDB's own complexes serve as ground truth (D9): how many
of them are recovered through another source's activities, by molecule link
type and target identity. The queries are in `paper/analysis/validation.py`;
the results in `docs/reports/`.

[`sides.py`](sides.py) holds the check that both sides come from comparable
builds (the same sample, D14, and the same tautomer limit, D13), shared by
all four link commands.
