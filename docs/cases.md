# Cases

Concrete structure/activity pairs that show how the linker behaves: each with
what was asked, what the data says, and how to look at it again. New cases are
appended at the end. Numbers are from the database and date given with each
case; they can change with a new release or a changed rule.

The queries run against any database built with `build structure|activity`
and linked with all four `link` commands (`linker`, or `linker_sample` for the
1/10 sample, D14). 3QRJ and CHEMBL1862 are sample extras
(`resources/sample_extras.toml`), so case 1 is in every sample.

---

## 1. 3QRJ: an engineered mutation in the binding site (T315I)

*Added 2026-12-03, `linker_sample`, ChEMBL 37. Source: the BioChemGraph
publication, which uses 3QRJ as its example.*

**Question.** 3QRJ is the ABL1 kinase domain with the engineered mutation
T315I in the binding site, with ligand 919 (rebastinib, CHEMBL1738757). A
UniProt mapping assigns it to target CHEMBL1862 and so to every ABL1 assay,
although most were measured on the wild type. Does the linker find the assays
that match the structure's sequence, and flag the others?

**Result.**

- Molecule link `919` ↔ `CHEMBL1738757`: `identical`.
- The binding site of 919 has 22 residues per copy (RCSB's ~5 Å neighbours),
  among them Ile315 (SEQRES position 93) at 3.7 Å.
- 3QRJ's SEQRES matches the variant target `Tyrosine-protein kinase
  ABL1_variant8` (T315I, ChEMBL variant 801) at 100 % over 271 residues, and
  the wild-type target at 99.63 % (the one mismatch is I315T). The other 21
  ABL1 variant targets reach 99.26–99.63 %; all pass the 90 % rule (D3).
- Rebastinib has 21 activities on ABL1 in ChEMBL 37 (the publication, on an
  older release, counted 5 assays). Each of the two ligand copies (C on chain
  A, D on chain B) gets 21 entry links:

| Activities | Target | Binding site | Values |
| --- | --- | --- | --- |
| 8, among them CHEMBL5108948 | `ABL1_variant8` (T315I) | 22/22 identical, no mutation | IC50 4–6.6 nM |
| 12 | wild-type ABL1 | `A:I315T` (copy C) / `B:I315T` (copy D) | IC50 0.75–2 nM, Kd 317 nM |
| 1 (CHEMBL5680957) | `ABL1_variant10` (H396P) | `A:I315T` | IC50 1.4 nM |

- The wild-type values lie on both sides of the T315I values, as the
  publication notes.
- One chain, one sequence: every link has `site_coverage = 1.000`, query 1/1,
  target 1/1, `compared_pairs = A:P00519 100.0` (variant 8) or `… 99.6`
  (wild type).
- Best link (D4, 2026-12-03): `ABL1_variant8` is rank 1 for both copies, so
  the 8 T315I activities are `is_best_link`. The wild type (rank 2) has the
  same coverage but a binding-site mutation; H396P (rank 3) the mutation and
  a lower bit score.
- Not reproducible here: identities against the ATOM sequence (98.10 % for
  chain B in the publication) need coordinate files, which are not downloaded
  (D1).

**Look it up.**

```sql
SELECT d.ligand_asym_id, d.chembl_activity_id, a.chembl_id AS assay, t.name AS target,
       d.identity, d.n_site_residues, d.n_site_identical, d.site_mutations,
       x.standard_type, x.standard_value, x.pchembl_value
FROM derived.entry_link_details d
JOIN core.activity_entry_details x USING (activity_entry_id)
JOIN core.activity_assays a USING (activity_assay_id)
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
JOIN core.activity_molecule_sources s ON s.chembl_molregno = x.chembl_molregno
WHERE d.pdb_id = '3QRJ' AND s.chembl_id = 'CHEMBL1738757'
ORDER BY d.ligand_asym_id, d.has_site_mutation, a.chembl_id;
```

---

## 2. 1O5M: a ligand between two subunits of a complex target

*Added 2026-12-03, `linker_sample`, ChEMBL 37.*

**Question.** When a ligand touches two chains and the activity target is a
protein complex whose sequences match both, is the link given twice, and are
the identities merged?

**Result.** Farnesyltransferase, ligand `336` (copy E), sits at the interface
of the α subunit (chain A) and the β subunit (chain B). ChEMBL's target
"Protein farnesyltransferase" (PROTEIN COMPLEX) holds both human subunits. Each
touched chain is compared with its best linked sequence of the target:

| Chain | Activity sequence | Identity | Bit score |
| --- | --- | --- | --- |
| A (α) | P49354 (FNTA) | 93.103 % | 643 |
| B (β) | P49356 (FNTB) | 96.568 % | 886 |

`entry_link_details` has **one row per (ligand copy, activity entry)**, not
one per chain; `n_contact_chains = 2`, `n_compared_chains = 2`, and the
binding site adds up both chains (15 residues, all identical).

Since the merge (D4, 2026-12-03) the two pairs are reported as one:
identity 773/814 = **94.963 %**, bit score 643 + 886 = **1,529**, with
`best_pair_identity = 96.568` and `compared_pairs = A:P49354 93.1 B:P49356
96.6`. All targets the copy links to, sorted as the planned selection would:

| Target | Identity (merged) | Best pair | Bit score | Query | Target | Site coverage |
| --- | --- | --- | --- | --- | --- | --- |
| Farnesyltransferase, rat | 99.877 | 100.000 | 1,683 | 2/2 | 2/2 | 1.000 |
| Farnesyltransferase, mouse | 98.771 | 98.856 | 1,671 | 2/2 | 2/2 | 1.000 |
| Farnesyltransferase, human | 94.963 | 96.568 | 1,529 | 2/2 | 2/2 | 1.000 |
| Farnesyltransferase, bovine (β only in ChEMBL's match) | 95.881 | 95.881 | 875 | 1/2 | 1/2 | 0.800 |
| Geranylgeranyltransferase I, rat (shares only α) | 99.735 | 99.735 | 773 | 1/2 | 1/2 | 0.200 |
| Geranylgeranyltransferase I, human | 93.103 | 93.103 | 643 | 1/2 | 1/2 | 0.200 |

1O5M is the rat enzyme, and it comes first: since the best-link selection
(D4) this is `target_rank` 1 and `is_best_link`, the others ranks 2–6 in the
table's order. By identity alone, rat
GGTase-I (99.7 %) would beat human farnesyltransferase, although it accounts
for only 3 of the 15 binding-site residues: the reason `site_coverage` leads
the planned selection.

On the sample, 242 of 57,235 entry links (0.4 %) go through two different
sequences of one target. Multi-chain comparisons are far more common (8,864
(copy, target) pairs), but almost all are homodimers: two chains with the same
sequence matching one activity sequence.

**Resolved (2026-12-03):** merged identity and bit score, completeness on
both sides, and `site_coverage` are in `entry_link_details`; choosing the
best link is a planned later step (D4).

**Look it up.**

```sql
SELECT DISTINCT t.name, t.organism, d.identity, d.best_pair_identity, d.bit_score,
       d.n_matched_structure_sequences || '/' || d.n_structure_sequences AS query,
       d.n_matched_activity_sequences || '/' || d.n_activity_sequences AS target,
       d.site_coverage, d.compared_pairs
FROM derived.entry_link_details d
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
WHERE d.pdb_id = '1O5M' AND d.ligand_asym_id = 'E'
ORDER BY d.site_coverage DESC, d.bit_score DESC;
```

The pairs per chain (not stored; recomputed from the contacts):

```sql
SELECT DISTINCT ON (ats.activity_target_id, ch.asym_id)
       t.name AS target, ch.auth_asym_id AS chain, ats.accession, m.identity, m.bit_score
FROM core.structure_ligand_instances i
JOIN pdb_staging.ligand_chain_contacts lc
  ON lc.entry_id = i.pdb_id AND lc.ligand_asym_id = i.asym_id
JOIN core.structure_chains ch ON ch.pdb_id = lc.entry_id AND ch.asym_id = lc.target_asym_id
JOIN derived.sequence_matches m
  ON m.structure_sequence_id = ch.structure_sequence_id AND m.is_linked
JOIN core.activity_target_sequences ats ON ats.activity_sequence_id = m.activity_sequence_id
JOIN core.activity_targets t ON t.activity_target_id = ats.activity_target_id
WHERE i.pdb_id = '1O5M' AND i.asym_id = 'E'
ORDER BY ats.activity_target_id, ch.asym_id, m.bit_score DESC;
```

---

## 3. 1NSG: a ligand between two proteins, activity on only one of them

*Added 2026-12-03, `linker_sample`, ChEMBL 37.*

**Question.** What happens to the binding-site residues on a chain that the
activity's target does not contain?

**Result.** Rapamycin (`RAD`, copy C) binds between FKBP12 (chain A, 13
binding-site residues) and the FRB domain of mTOR (chain B, 11 residues). In
the sample, the linked activity (CHEMBL activity 6188457, through a
`scaffold` molecule link) is on the single-protein target mTOR (P42345):

- `n_contact_chains = 2`, `n_compared_chains = 1`: only chain B is compared.
- `n_site_residues = 11`, all identical; the 13 FKBP12 residues are counted
  in `n_site_other_chain_residues` and are **not** mutations (decided
  2026-12-03, D4).
- So `site_coverage = 0.458` (11 of 24) and query 1/2: the activity explains
  less than half of the binding site. Two FKBP12 activities in the sample
  (human P62942 at 100 %, P26883 at 97.2 %) cover the other side, 0.542.
- ChEMBL also has the complex targets "FKBP12A/mTOR" and
  "mTOR/FKBP12A/FKBP12B", whose sequences match both chains at 100 %; the
  sample has no activity of a linked molecule on them.

**Look it up.**

```sql
SELECT d.ligand_asym_id, d.comp_id, t.name AS target, d.chembl_activity_id,
       d.n_contact_chains, d.n_compared_chains, d.n_site_residues,
       d.n_site_other_chain_residues, d.site_mutations
FROM derived.entry_link_details d
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
WHERE d.pdb_id = '1NSG';
```

---

## 4. 1ONP: the same protein under two ChEMBL targets (a tie)

*Added 2026-12-03, `linker_sample`, ChEMBL 37.*

**Question.** What does the best-link selection do when two targets fit
exactly alike?

**Result.** 1-deoxy-D-xylulose 5-phosphate reductoisomerase (DXR) from
*E. coli* is in ChEMBL twice as a SINGLE PROTEIN: CHEMBL4091 ("Escherichia
coli K-12", P45568) and CHEMBL3421521 ("Escherichia coli", W8T2T2), with
identical sequences. Both ligand copies of 1ONP (D on chain A, F on chain B)
match both at 100 %, with the same coverage, bit score, and type. Both
targets are rank 1, `is_best_link`, with `n_best_targets = 2` (decided
2026-12-03: equal targets are all best, nothing arbitrary is hidden). The
same happens for 1Q0H and 1Q0L (DXR again) and 1KI8 (herpes simplex
thymidine kinase, two strains). On the sample 59 of 5,166 linked copies have
such a tie.

**Look it up.**

```sql
SELECT DISTINCT d.pdb_id, d.ligand_asym_id, t.chembl_id, t.organism, d.target_type,
       d.identity, d.compared_pairs, d.n_best_targets
FROM derived.entry_link_details d
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
WHERE d.is_best_link AND d.n_best_targets > 1
ORDER BY 1, 2;
```

---

## 5. 1TVK: a protein family beats a single protein

*Added 2026-12-03, `linker_sample`, ChEMBL 37.*

**Question.** Single proteins are the most specific target type. Can a
PROTEIN FAMILY still be the best link?

**Result.** Yes, when it fits better: the target type only breaks ties
(D4). In 1TVK (tubulin, copy E) the family "Tubulin" has a member that
matches at 100 % (bit score 902), the single protein "Tubulin beta-4B chain"
is another isoform at 98.6 % (895); both cover the whole binding site without
mutation, so the family is rank 1. As a family it may only use one sequence
(the matching member), not several. Similarly in 2CCU, the family "Heat shock
protein HSP90" (99.6 %, no binding-site mutation) beats HSP 90-beta (91.5 %,
with a mutation). On the sample a PROTEIN FAMILY is the best target for 54
copies; for 37 of them it is the only target at the best molecule level.

**Look it up.**

```sql
SELECT DISTINCT d.pdb_id, d.ligand_asym_id, d.target_rank, t.name, d.target_type,
       d.site_coverage, d.has_site_mutation, d.bit_score, d.identity
FROM derived.entry_link_details d
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
WHERE d.pdb_id IN ('1TVK', '2CCU') AND d.target_rank IS NOT NULL
ORDER BY 1, 2, 3;
```
