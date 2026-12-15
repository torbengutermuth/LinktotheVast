# Cases

Concrete structure/activity pairs that show how the linker behaves: each with
what was asked, what the data says, and how to look at it again. New cases are
appended at the end. Numbers are from the database and date given with each
case; they can change with a new release or a changed rule.

The queries run against any database built with `build structure|activity`
and linked with all four `link` commands (`linker`, or `linker_sample` for the
1/10 sample, D14). 3QRJ and CHEMBL1862 are sample extras
(`resources/sample_extras.toml`), so case 1 is in every sample.

The molecule link types `processed_identical` and `stereo_subset` were called
`parent` and `set_subset` until 2026-12-09 (D2, migration 0016); cases written
before use the old names, and their queries need the new ones.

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

---

## 6. HIV-1 reverse transcriptase: K103R from ChEMBL's reference sequence

*Added 2026-12-03, `linker_sample`, ChEMBL 37. Found in the link report.*

**Question.** Why is `K>R` by far the most frequent binding-site mutation
among the best links (2,290 of them)?

**Result.** 2,266 come from HIV-1 reverse transcriptase (target CHEMBL247),
always `A:K103R`, in many NNRTI structures (1FK9, 1IKW, 4B3O, 6BSG, 6BSH, …).
ChEMBL's sequence for the wild-type RT (component Q72547, 566 residues) has
**Arg** at position 103 (`AGLKKRKSVTV`, 98–108), while the structures, like
most laboratory strains, have Lys (`AGLKKKKSVTV`). K103 lines the NNRTI
pocket, so every wild-type RT structure is flagged with a binding-site
mutation against every wild-type RT activity. The flag is technically
right (the sequences differ there), but most of these assays were measured
on a K103 strain: the difference is in ChEMBL's reference sequence, not in
the measured protein. Worth keeping in mind when filtering by
`has_site_mutation` for viral targets, whose reference sequences are often
one strain among many.

**Look it up.**

```sql
SELECT d.pdb_id, d.ligand_asym_id, d.site_mutations, count(*) AS links
FROM derived.entry_link_details d
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
WHERE t.chembl_id = 'CHEMBL247' AND d.is_best_link
GROUP BY 1, 2, 3 ORDER BY links DESC LIMIT 20;
```

---

## 7. Tetrahydrobiopterin in nitric oxide synthase: a cofactor dominates

*Added 2026-12-03, `linker_sample`, ChEMBL 37. Found in the link report.*

**Question.** Why is nitric oxide synthase 1 the best target for far more
ligand copies (925) than any other target?

**Result.** 911 of them are the cofactor `H4B` (5,6,7,8-tetrahydrobiopterin),
which sits in every NOS structure, linked `identical` to ChEMBL's H4B
measurements on human NOS1. RCSB flags only 653 of these copies as "ligand
of interest" (`is_subject_of_investigation`), the other 265 not. Over all
best links, 373 copies are not ligands of interest, mostly cofactors like
this. The links are correct (the molecule and the protein match), but such
cofactors are rarely what a user looks for; `structure_ligand_instances.
is_subject_of_investigation` can filter them.

**Look it up.**

```sql
SELECT d.comp_id, i.is_subject_of_investigation,
       count(DISTINCT d.structure_ligand_instance_id) AS copies
FROM derived.entry_link_details d
JOIN core.structure_ligand_instances i USING (structure_ligand_instance_id)
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
WHERE d.is_best_link AND t.name = 'Nitric oxide synthase 1'
GROUP BY 1, 2 ORDER BY copies DESC;
```

---

## 8. Link report: all links and best links on the sample

*Added 2026-12-03, `linker_sample` (1/10 bucket sample plus the extras 3QRJ
and CHEMBL1862), ChEMBL 37, after `link entries` with the best-link
selection (D4). Scaffold links shrink to about 1/100 in the sample, the
stricter levels to 1/10, so the shares are indicative only; case 9 has the
full data. Cases 6 and 7 came out of this report.*

"Best" links: per ligand copy, the links at its most specific molecule link
type to its rank-1 target(s), i.e. every activity on that target
(`is_best_link`).

### At a glance

| | All links | Best links |
| --- | --- | --- |
| Entry links | 57,235 | 31,851 |
| Ligand copies | 5,166 | 5,166 |
| Structure entries / PDB IDs | 2,829 / 2,798 | 2,829 / 2,798 |
| Distinct ligands (CCD codes) | 1,601 | 1,601 |
| Activity entries | 16,348 | 9,644 |
| Activity molecules | 3,471 | 1,988 |
| Activity targets | 1,180 | 771 |
| Assays / documents | 10,664 / 4,604 | 7,537 / 3,575 |

5,166 of 87,720 ligand copies (5.9 %) are linked, in 2,798 of 14,142 PDB
entries (20 %); 16,348 of 1.1 million activity entries (1.5 %). The selection
halves the links; every linked copy keeps at least one best link.

### Molecule level

| Type | All links | Best links | Copies whose best link has this type |
| --- | --- | --- | --- |
| identical | 26,881 | 19,084 | 3,022 (58 %) |
| parent | 655 | 148 | 67 (1 %) |
| set_subset | 12,521 | 7,908 | 1,482 (29 %) |
| stereo_different | 2,874 | 1,239 | 112 (2 %) |
| scaffold | 14,304 | 3,472 | 483 (9 %) |

### Targets

| Target type | All links | Best links | Best links with several sequences |
| --- | --- | --- | --- |
| SINGLE PROTEIN | 52,403 | 31,428 | 0 |
| PROTEIN COMPLEX | 1,470 | 196 | 41 |
| PROTEIN FAMILY | 1,862 | 118 | 0 |
| PROTEIN NUCLEIC-ACID COMPLEX | 58 | 58 | 5 |
| PROTEIN-PROTEIN INTERACTION | 215 | 30 | 6 |
| PROTEIN COMPLEX GROUP | 948 | 20 | 12 |
| SELECTIVITY GROUP | 224 | 0 | 0 |
| CHIMERIC PROTEIN / ORGANISM | 43 / 12 | 1 / 0 | 0 |

1,321 copies (26 %) reach more than one target (up to 12); 59 copies have
several tied best targets (case 4). Most frequent best targets, by ligand
copies:

| Target | Copies | PDB entries | Best links |
| --- | --- | --- | --- |
| Nitric oxide synthase 1 (human) | 925 | 436 | 1,838 |
| SARS-CoV-2 replicase polyprotein 1ab | 133 | 86 | 1,005 |
| Carbonic anhydrase 2 | 85 | 68 | 1,141 |
| ITPR3 | 78 | 20 | 78 |
| Beta-secretase 1 | 70 | 41 | 247 |
| HIV-1 reverse transcriptase | 68 | 60 | 3,009 |

### Sequence identity (merged)

| Identity | All links | Best links |
| --- | --- | --- |
| 100 % | 36.3 % | 43.7 % |
| 99 – <100 % | 28.9 % | 30.3 % |
| 95 – <99 % | 28.5 % | 23.2 % |
| 90 – <95 % | 6.4 % | 2.8 % |

### Binding site

| | All links | Best links |
| --- | --- | --- |
| With a binding-site mutation | 17.1 % | 13.5 % |
| With residues outside the alignment | 3.5 % | 0.6 % |
| `site_coverage` < 1 | 6.0 % | 2.0 % |
| Binding-site residues per copy (mean) | 13.7 | 13.7 |

Mutations per best link: 0 (27,547), 1 (3,989), 2 (222), 3 or more (93).
318 copies (6 %) keep a mutation in their best link because no mutation-free
target with activities exists. Most frequent substitutions in best links
(structure → activity): `K>R` 2,290 (2,266 of them K103R in HIV-1 RT,
case 6), `A>C` 284, `N>R` 219, `M>T` 214, `A>V` 161.

### Activity data

| | All links | Best links |
| --- | --- | --- |
| With pChEMBL value | 55.7 % | 56.5 % |
| Binding (B) / functional (F) assays | 88.5 % / 9.6 % | 88.3 % / 9.3 % |
| Confidence score 9 | 69.8 % | 77.1 % |
| Confidence score ≥ 8 | 91.6 % | 98.7 % |
| With a data validity comment | 2.1 % | 2.4 % |

The selection raises the assay confidence without using it as a criterion.
Measurement types of the best links: IC50 (34 %), Ki, "Activity",
"Inhibition", EC50, Kd. 4,466 of 5,166 copies (86 %) have a best link with a
pChEMBL value. Best links per copy: 1 (1,522 copies), 2–5 (2,621), 6–20
(717), 21–100 (265), more than 100 (41).

### Findings

- K103R in HIV-1 RT is ChEMBL's reference sequence, not the measured
  protein (case 6).
- Cofactors take a large share: H4B makes up 911 of the 925 best copies on
  NOS1, and 373 best copies are not RCSB "ligands of interest" (case 7).
- Ties are harmless: always the same protein under two ChEMBL targets
  (case 4).

**Look it up.** The numbers come from `derived.entry_link_details`, joined
with `core.activity_entry_details`, `core.activity_assays`, and
`core.activity_targets`; for example the molecule level:

```sql
SELECT t.name, count(*) AS all_links,
       count(*) FILTER (WHERE d.is_best_link) AS best_links,
       count(DISTINCT d.structure_ligand_instance_id) FILTER (WHERE d.is_best_link)
           AS best_copies
FROM derived.entry_link_details d
JOIN derived.molecule_link_types t USING (molecule_link_type_id)
GROUP BY t.molecule_link_type_id, t.name ORDER BY t.molecule_link_type_id;
```


## 9. Link report: the full data

*Added 2026-12-03, `linker` (PDB release 2026-11-26, ChEMBL 37), after the
first full run (`reports/runs.md`). Same definitions as case 8.*

### At a glance

| | All links | Best links |
| --- | --- | --- |
| Entry links | 2,794,696 | 742,573 |
| Ligand copies | 69,589 | 69,589 |
| PDB entries | 32,206 | 32,206 |
| Distinct ligands (CCD codes) | 18,724 | 18,724 |
| ChEMBL activities | 428,844 | 142,976 |
| Activity targets | 4,685 | 2,651 |

69,589 of 740,916 ligand copies (9.4 %) are linked, in 32,206 of 136,229 PDB
entries (24 %); 428,844 of 10.8 million activity entries (4.0 %). The
selection keeps a quarter of the links. 45,471 copies in 23,409 PDB entries
have a best link more specific than a scaffold.

### Molecule level

| Type | All links | Best links | Copies whose best link has this type |
| --- | --- | --- | --- |
| identical | 377,243 | 218,874 | 25,806 (37 %) |
| parent | 10,978 | 997 | 486 (1 %) |
| set_subset | 190,898 | 108,854 | 17,747 (26 %) |
| stereo_different | 30,032 | 6,003 | 1,432 (2 %) |
| scaffold | 2,185,545 | 407,845 | 24,118 (35 %) |

The main difference from the sample: scaffold-only copies rise from 9 % to
35 %, because scaffold links grow with the square of the data (6.6 million
molecule links against 31,000 for the other four types together).

### Targets

| Target type | All links | Best links |
| --- | --- | --- |
| SINGLE PROTEIN | 2,289,025 | 696,823 |
| PROTEIN FAMILY | 224,702 | 5,468 |
| PROTEIN COMPLEX GROUP | 114,702 | 26,898 |
| PROTEIN COMPLEX | 98,036 | 11,351 |
| PROTEIN-PROTEIN INTERACTION | 41,166 | 1,339 |
| SELECTIVITY GROUP | 19,629 | 1 |
| CHIMERIC PROTEIN | 6,145 | 13 |
| PROTEIN NUCLEIC-ACID COMPLEX | 795 | 664 |
| ORGANISM / UNCHECKED / other | 496 | 16 |

805 copies have several tied best targets. Most frequent best targets, by
ligand copies:

| Target | Copies | PDB entries | Best links |
| --- | --- | --- | --- |
| SARS-CoV-2 replicase polyprotein 1ab | 2,126 | 1,448 | 66,382 |
| Nitric oxide synthase 1 (human) | 1,216 | 440 | 2,767 |
| GTPase KRas_variant3 | 1,041 | 510 | 40,254 |
| NMDA receptor 1 (rat) | 990 | 107 | 1,373 |
| Carbonic anhydrase 2 | 908 | 675 | 25,508 |
| Dipeptidyl peptidase 4 | 879 | 111 | 3,112 |
| Nitric oxide synthase 3 | 872 | 211 | 2,156 |

### Sequence identity, binding site, activity data

| | All links | Best links |
| --- | --- | --- |
| Identity 100 % | 38.2 % | 45.5 % |
| Identity 99 – <100 % | 28.6 % | 31.9 % |
| Identity 95 – <99 % | 21.6 % | 16.5 % |
| Identity 90 – <95 % | 11.6 % | 6.1 % |
| With a binding-site mutation | 13.3 % | 10.2 % |
| `site_coverage` < 1 | 4.3 % | 2.7 % |
| Several activity sequences matched | 1.7 % | 2.6 % |
| Ligand of interest (RCSB) | 95.5 % | 92.6 % |
| Covalent ligand | 9.9 % | 16.6 % |
| With pChEMBL value | 43.4 % | 47.5 % |
| Confidence score 9 | 63.3 % | 77.0 % |
| Confidence score ≥ 8 | 81.9 % | 93.8 % |
| Binding (B) / functional (F) assays | 88.9 % / 9.7 % | 88.0 % / 9.9 % |

As on the sample, the selection raises the assay confidence without using
it. 4,425 copies
(6 %) keep a mutation in every best link. Best links per copy: 1 (21,401
copies), 2–5 (27,679), 6–20 (12,583), 21–100 (6,738), more than 100 (1,188).

Most frequent site mutations in best links: `A:K103R` 7,186 (HIV-1 RT,
case 6), `A:D12C` 4,289 and `B:D12C` 2,016 (KRAS G12D structures whose best
target is the G12C variant), `A:V166E`, `D:V318I`, `A:V12C`.

### Findings

- **Glycans link through the sugar allow-list.** NAG is the ligand with the
  most best links (33,352 for 5,127 copies, all scaffold links to 211 ChEMBL
  molecules), mainly on hemagglutinin, the NMDA receptor, DPP4, TLR7 and
  neuraminidase. 6,121 of the 24,118 scaffold-only copies come from the two
  allow-listed sugar rings, and 5,248 of them are flagged as RCSB ligands of
  interest, so that flag does not remove them. The allow-list (D2) needs
  another look: N-glycan sugars are not ligands in the sense of the assays.
- **Nucleotides link to nucleotide analogues.** GDP (788 copies), GNP (566)
  and ADP (505) reach their best target through the purine-riboside scaffold;
  the scaffolds `c1ncc2ncn(C3CCCO3)c2n1` (3,103 copies) and the guanosine one
  (2,355) come next after the sugar ring.
- **Cofactors and steroids:** H4B again (579 copies via its pterin scaffold),
  and the sterane scaffold (888 copies: cholesterol, CHS, and others).
- Specific links behave as on the sample: identical drugs such as
  acetazolamide (AZM), estradiol (EST), paclitaxel (TA1) and nevirapine (NVP)
  have many best links, all to one ChEMBL molecule.
- **3QRJ** is unchanged from case 1: both copies of 919 pick
  `Tyrosine-protein kinase ABL1_variant8` (100 %, no site mutation); the
  wild-type ABL1 target follows at rank 3 with `A:I315T`.

**Look it up.** The queries of case 8 work unchanged on `linker`. Which
scaffolds give the scaffold-only best links:

```sql
SELECT p.scaffold_smiles, count(DISTINCT d.structure_ligand_instance_id) AS copies
FROM derived.entry_link_details d
JOIN core.structure_molecule_parts p USING (structure_molecule_id)
WHERE d.is_best_link AND d.molecule_link_type_id = 5 AND p.is_linkable
GROUP BY 1 ORDER BY 2 DESC LIMIT 10;
```

## 10. BioChemGraph comparison: what we miss and what we add

*Added 2026-12-03, `linker` against the BioChemGraph bioactivity reports of
2026-11-29. The full comparison of that day was superseded by
[`reports/comparison-five-resources-2026-12-10.md`](reports/comparison-five-resources-2026-12-10.md).*

We recover 19,914 of BioChemGraph's 21,583 (PDB, ChEMBL target, ChEMBL
molecule) triplets (92.3 %). Four cases explain most of the differences:

- **ITF / CHEMBL19439 (and metformin MF8 / CHEMBL1431), not linked although
  the InChIKey is identical.** The structure side keeps an explicit imine
  hydrogen with C=N stereo (`[H]/N=C(\N)SCCc1c[nH]cn1`), while ChEMBL gives
  `N=C(N)SCCc1c[nH]cn1`. RDKit doesn't remove hydrogens that define bond
  stereo. 986 CCD molecules are affected (amidines, guanidines); 87
  BioChemGraph triplets are lost and 166 are degraded to scaffold. **Open:**
  a fix in standardization.
- **GluA2 ligand-binding domain (e.g. 1FTJ) against "Glutamate receptor 2",
  not linked at 99 % identity.** The S1S2 construct joins two segments of the
  receptor with a GT linker. BLAST reports two HSPs, and the best one covers
  only 55 % of the 264-residue construct, below the 70 % rule. Same for
  NMDA GluN1 LBDs and A2a-BRIL fusions: 859 BioChemGraph triplets. **Resolved
  2026-12-11** (D3 amendment: chained HSPs): 1FTJ now links to GluA2 at 99.2 % over
  98.9 % (best link), 4EIY to A2a at 92.7 % over 76.5 %.
- **Rosiglitazone (BRL) in 1FM6, 2PRG, 3DZY, ...** BioChemGraph links the
  InChIKey-identical stereo form CHEMBL121106. We also link the racemate
  CHEMBL121 (`set_subset`) with 240 activities, high quality.
- **2YJA (estradiol in ERα), 8U02 (L-DOPA in the D2 receptor, EM)** are not
  in BioChemGraph at all; we link them identically at 100 % (150 and 79
  activities). 3,376 PDB entries have high-quality links but no
  BioChemGraph entry.

**Look it up.** The imine hydrogen:

```sql
SELECT s.comp_id, p.smiles FROM core.structure_molecule_parts p
JOIN core.structure_molecule_sources s USING (structure_molecule_id)
WHERE p.smiles LIKE '%[H]%' LIMIT 20;
```

## 11. PDBbind against ChEMBL: 1BL6 and 1IEP (best-link selection, D17)

After adding PDBbind v2020.R1 (full run, 2026-12-03; report in
[`reports/pdbbind-integration-report-2026-12-03.md`](reports/pdbbind-integration-report-2026-12-03.md)),
a ligand copy can be linked to a ChEMBL target and to the PDBbind target of its
own entry. Both are often perfect, and the target ranking (D4) then decides by
bit score.

- **1BL6** (p38α MAP kinase with SB6): ChEMBL's *Mitogen-activated protein
  kinase 14* links `identical`, 100 % identity, whole binding site, no
  mutation, bit score 752. The PDBbind target 1BL6 (the entry's own SEQRES)
  links the same way with bit score 792 and is now the only best link; before
  PDBbind, MAPK14 was. The construct's sequence aligns over its whole length,
  the UniProt sequence only over the crystallized part.
- **1IEP** (ABL1 kinase with imatinib, STI): the other way round. ChEMBL's
  *Tyrosine-protein kinase ABL1* scores 615, PDBbind's 1IEP target 614;
  ABL1 stays best (rank 1), BCR/ABL1 is rank 2, PDBbind rank 3.

16,641 ligand copies changed like 1BL6 (7,289 of them losing a perfect ChEMBL
match). **Resolved (2026-12-03):** best links are ranked per activity source
(D4 step 4). 1BL6 now has MAPK14 as its best ChEMBL link and 1BL6 as its
best PDBbind link; ChEMBL's best links are exactly those without PDBbind.

**Look it up.**

```sql
SELECT ligand_asym_id, activity_source, pdbbind_pdb_id, molecule_link_type_id,
       identity, site_coverage, bit_score, target_type, target_rank, is_best_link,
       count(*)
FROM derived.entry_link_details
WHERE pdb_id IN ('1BL6', '1IEP') AND target_rank IS NOT NULL
GROUP BY 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 ORDER BY 1, target_rank;
```

## 12. PDBbind and ChEMBL from the same paper: disagreements and weak links

Follow-up of 2026-12-07
([`reports/pdbbind-chembl-value-agreement-2026-12-07.md`](reports/pdbbind-chembl-value-agreement-2026-12-07.md)).
PDBbind's reference `<pdb>.pdf` names a PDB entry, and that entry's primary
citation (DOI, PubMed ID) finds the ChEMBL document. So PDBbind and ChEMBL
values can be compared within the same paper.

**Same paper, different number** (138 complexes):

- **4R4T / 4R4O** (RPA70N): PDBbind Kd = 0.55 / 1.5 µM (note
  "0.55 ± 0.1 µM"), ChEMBL 0.55 / 1.5 nM: a unit error in ChEMBL.
- **3FL9** (DHFR): PDBbind IC50 = 77.2 mM, ChEMBL 77 µM, probably PDBbind's
  unit.
- **4NIE** (RORγt): PDBbind IC50 = 20 nM; ChEMBL has IC50 > 25 µM and
  EC50 = 20 nM, so PDBbind took the EC50 as IC50.
- **1KWR** (CA II): ChEMBL recorded "Log IC50 = 6.61" and standardized it
  to 4·10¹⁵ nM.

**Same value, weak or missing link** (4,030 complexes):

- **3VQU**: ChEMBL's assay is Mps1 (TTK), but its target is RPS27 (gene alias
  *MPS-1*). The chain links to TTK at 100 %, and not at all to RPS27, so the
  same measurement (IC50 = 37 nM) doesn't link.
- **1M2Q**: maize CK2α in the crystal and in ChEMBL's assay description, but
  ChEMBL's target is human CK2α (78 % identity), so no link.
- **4OLH**: the assay measures GK–GKRP binding and is assigned to glucokinase;
  the crystal is GKRP.
- **6DVL**: zebrafish HDAC6 crystal against a human HDAC6 assay (no hit
  ≥ 70 %).

**Look it up** (any of these; the working tables of the analysis script are
dropped, so this goes to the core tables):

```sql
SELECT p.pdbbind_pdb_id, a.reference, en.doi, en.pubmed_id, d.chembl_id AS chembl_doc
FROM core.activity_entries p
JOIN pdbbind_staging.affinities a ON a.pdb_id = p.pdbbind_pdb_id AND a.skip_reason IS NULL
JOIN pdb_staging.entries en ON en.entry_id = upper(regexp_replace(a.reference, '\.pdf$', ''))
LEFT JOIN core.activity_documents d ON lower(d.doi) = lower(en.doi)
WHERE p.source = 'pdbbind' AND p.pdbbind_pdb_id IN ('3VQU', '1M2Q', '4R4T', '4NIE');
```

## 13. 1U6Q: explicit imine hydrogen hides a stereo match (molecule linking)

Found 2026-12-07 while attributing PDBbind/ChEMBL differences
([`reports/pdbbind-chembl-value-agreement-2026-12-07.md`](reports/pdbbind-chembl-value-agreement-2026-12-07.md) §5.4).
CCD **745** (1U6Q, an amidine) and ChEMBL's compound have the same InChI
connectivity (`NQRIWXVAIWPBEM`), and PDBbind and ChEMBL give it the same value
from the same paper. Yet the molecules link only as `scaffold`. The CCD stereo
SMILES has a stereo-bearing hydrogen on the imine (`[H]/N=C(\N)…`), and
`smiles_without_stereo` keeps it as `[H]N=C(N)…`, whereas ChEMBL's is
`N=C(N)…`. The `set_subset` / `stereo_different` comparison works on that
string and fails.

- 919 CCD molecules carry such an imine hydrogen; 367 scaffold links connect
  molecules with identical connectivity (297 CCD molecules, 322 of the links
  with an explicit `[H]`).
- Among PDBbind complexes whose value ChEMBL reproduces from the same paper,
  86 are affected.
- Likely fix (not applied): remove explicit hydrogens after stripping stereo in
  `molecules/representations.py`. That needs `build structure` and a relink.

**Look it up.**

```sql
SELECT p.smiles_without_stereo, p.inchikey
FROM core.structure_molecule_sources s
JOIN core.structure_molecule_parts p USING (structure_molecule_id)
WHERE s.comp_id = '745';
```

## 14. BindingDB 47565 and 4ZXA: the "complex" column lists ligand entries (D18)

Found 2026-12-08 on `linker_sample` while validating BindingDB's links against
its own PDB columns (D9). Reactant set **47565** (carbonic anhydrase 2, ligand
`H8N`) names **4ZXA** in `PDB ID(s) for Ligand-Target Complex`. But 4ZXA's
chains (168 and 339 residues, `GPGSMSNVAV…`, `MAMLESAVDS…`) are not carbonic
anhydrase. The column lists PDB entries that contain the *ligand*, whatever
the protein; the target's entries are in `PDB ID(s) of Target Chain <n>`. So
the molecule link to 4ZXA's H8N exists and the target link is rightly
missing.

- In the 1/10 sample 2,194 linked BindingDB reactant sets name a "complex";
  only 638 link to one of them. 1,550 of the misses have the molecule link but
  no target link; for 1,445 BLAST finds no hit between the two proteins.
- A complex is an entry in both lists (ligand and target chain): 382 reactant
  sets have one, and 363 of them (95 %) link to it, 354 as `identical`, 316 as
  the best link of the ligand copy.
- Consequence: validate against the intersection of the two columns, never
  the "complex" column alone.

**Look it up.**

```sql
SELECT r.reactant_set_id, r.target_name, r.ligand_het_id, r.complex_pdb_ids,
       c.chain_number, c.pdb_ids AS target_chain_pdb_ids
FROM bindingdb_staging.reactant_sets r
JOIN bindingdb_staging.chains c USING (reactant_set_id)
WHERE r.reactant_set_id = 47565;
```

## 15. 1ZS0 and 1ZVX: an enantiomer pair, BindingDB's `|r|` and ChEMBL's chiral flag (D18)

Found 2026-12-08 in the first full run with BindingDB. **1ZS0** (ligand
`EIN`) and **1ZVX** (`FIN`) are MMP-8 (neutrophil collagenase) with the two
enantiomers of [1-(4-methoxybiphenyl-4-sulfonylamino)-2-methylpropyl]phosphonic
acid. The (R) enantiomer binds tightly, the (S) one weakly:

| PDB | CCD | Enantiomer | BindingDB monomer | Ki (BindingDB, PDBbind) |
| --- | --- | --- | --- | --- |
| 1ZVX | FIN | (R) | 12072 (CHEMBL202932) | 0.6 nM |
| 1ZS0 | EIN | (S) | 12073 (CHEMBL382201) | 700 nM |

- **BindingDB** names the monomers "(R)-…" and "(S)-…" and draws them that
  way, but writes both SMILES with ChemAxon's `|r|` flag ("all stereocentres
  relative"). Read as relative (first run), the two are the same `&1`
  molecule: both link to both structures as `set_subset`, both as best
  links, so each structure got 0.6 *and* 700 nM. Read as absolute (D18 since
  the second run), 1ZS0 links `identical` only to 12073 (700 nM) and 1ZVX
  only to 12072 (0.6 nM); the other enantiomer is `stereo_different`. That
  agrees with PDBbind.
- The flag is no exception here: where a BindingDB name has a CIP label, the
  drawing agrees with it for 98.3 % of `|r|` monomers and 98.5 % of the
  others (`docs/reports/bindingdb-integration-report-2026-12-08.md` §6).
- **ChEMBL** has the same problem through its chiral flag (fixed since by D19, case 17):
  both compounds have chiral flag 0, so both are `&1` with one CXSMILES, and
  ChEMBL's values (0.6 to 810 nM) link to both structures as `set_subset`. A
  third ChEMBL molecule without stereo (IC50 2.97 nM) also links as
  `set_subset`.

**Look it up.**

```sql
SELECT d.pdb_id, d.comp_id, d.activity_source, x.bindingdb_monomer_id,
       t.name AS level, d.is_best_link, x.standard_type, x.standard_value
FROM derived.entry_link_details d
JOIN derived.molecule_link_types t USING (molecule_link_type_id)
JOIN core.activity_entry_details x USING (activity_entry_id)
WHERE d.pdb_id IN ('1ZS0', '1ZVX') AND t.name <> 'scaffold'
ORDER BY 1, 3, 4;

SELECT DISTINCT monomer_id, smiles, ligand_name
FROM bindingdb_staging.reactant_sets WHERE monomer_id IN (12072, 12073);
```

## 16. `set_subset` with direction `equal`: why not `parent`? (molecule linking, D2)

**Question (2026-12-08).** `set_subset` links can have `subset_direction =
'equal'`: both parts enumerate the same set of stereoisomers. Shouldn't these
be `parent`?

**Answer.** Not under the rule as written. `parent` needs the part's
CXSMILES **and** its standard InChI to be equal; `set_subset` only compares
the stereo-free SMILES and the enumerated stereoisomers. Of the 14,343
`set_subset` molecule pairs on the full data (second run of 2026-12-08), 493
are `equal` (ChEMBL 339, BindingDB 136, PDBbind 18). They fall into three
groups:

| Group | Pairs | Same CXSMILES | Same InChI | Example |
| --- | --- | --- | --- | --- |
| Tautomers: same canonical tautomer, InChI of the drawn form differs | 409 | yes | no | `22E` (4AW2) / CHEMBL5209373, `A1ADG` (8VQY) / CHEMBL1972381 |
| CCD absolute, ChEMBL flag 0 (`&1`), one isomer each | 33 | no (`a` vs `&1` only) | yes | varenicline `QMR` (4AFG) / CHEMBL1076903; `A1AZC` (9CM3) / CHEMBL5965059 |
| Undefined stereo on one side, racemic (`&1`) on the other | 51 | no | no | `O7Z` (6Y1E) / CHEMBL1256718, `DO0` (7SZC) / CHEMBL5846532 |

- **Tautomers (409).** Both sides write the same SMILES because SMILES come
  from RDKit's canonical tautomer (D13), but standard InChI is computed on the
  drawn structure and only merges some mobile-H tautomers (keto–enol,
  1,3-shifts across carbon, exocyclic methylene are not merged). 94 of them
  have more than one stereoisomer: the tautomer removes a stereocentre the
  InChI still has (thiazolidinediones, e.g. a troglitazone analogue). D2 says
  "structures drawn as different tautomers compare equal", but the SQL of
  `parent` (and of `identical`) also requires the InChI, so they drop to
  `set_subset`. `same_inchi` is false on these links.
- **Absolute against `&1` (33).** The CCD writes the stereo absolute (`a`),
  ChEMBL with chiral flag 0 as `&1`; both enumerate the same single isomer,
  and the InChI is equal. Only the enhanced-stereo label in the CXSMILES
  differs.
- **Undefined vs racemic (51).** The CCD gives no stereo (both
  configurations possible), ChEMBL marks the centre `&1` (racemic or
  relative); both enumerate the same two isomers. "Unknown" and "racemate"
  are different statements, so `set_subset`/`equal` is a fair description.

Tautomer examples (InChI of the CCD component, then of the activity molecule;
the part SMILES is the same on both sides):

- `040` / CHEMBL1829214, keto against enol (ChEMBL draws the enol):
  `…/h2-5H,6H2,1H3,(H,14,15)` against `…/h2-6,13H,1H3,(H,14,15)/b10-6-`.
- `55E` / CHEMBL501724: the CCD puts a CH2 into the pyrimidinone ring
  (`10H2`), ChEMBL has the aromatic NH form (`(H,18,19,21)`).
- `22E` (4AW2) / CHEMBL5209373: the CCD has an H on ring carbon 21 instead of
  the indole NH (`h3-12,21H` against `h3-12,26H`).
- `Y8L` / BindingDB 81441: the CCD has a CH2 in the aniline ring and no NH
  (`h3,5-8,20H,4,9-12H2`), BindingDB the aminopyrimidine
  (`h3-8,20H,9-12H2,…,(H,21,22,23)`).
- `A1ADG` (8VQY) / CHEMBL1972381: here ChEMBL has the odd form, an exocyclic
  methylene with NH (`h3-10,17H,2H2,1H3`) against 2-methylquinazolinone
  (`h3-10H,1-2H3`).
- `TDZ` / PDBbind `GD4` (troglitazone): `/t19-,24-` against `/t19-,24+`.
  C19 is the thiazolidinedione's C5, which the enol tautomer removes; the two
  epimers interconvert in solution, and the canonical tautomer makes them one.

Several of these are CCD definitions with an sp3 carbon in an aromatic ring,
which the canonical tautomer repairs. They are unrelated to the explicit
imine H defect of case 13: there the InChIKey is equal and the SMILES differ.

**Effect.** Small: levels 2 and 3 are both in the high-quality subset; only
the best-link step 1 (most specific level per copy) can prefer another
activity molecule with a real `parent` link. Changing it is a change to D2
(owner's decision); options:

1. `parent` on equal stereoisomer sets plus equal InChI (catches the
   absolute-against-`&1` group);
2. `parent` on equal CXSMILES alone, keeping `same_inchi` as the flag
   (catches the tautomer group, as D2's text on tautomers intends).

Since D19 (registration hash, 2026-12-09) these groups no longer describe the
equal sets: case 18.

**Look it up.**

```sql
SELECT ps.smiles = pa.smiles AS same_smiles, ps.inchi = pa.inchi AS same_inchi,
       ps.n_stereoisomers, count(*)
FROM derived.molecule_links l
JOIN core.structure_molecule_parts ps USING (structure_molecule_part_id)
JOIN core.activity_molecule_parts pa USING (activity_molecule_part_id)
WHERE l.molecule_link_type_id = 3 AND l.subset_direction = 'equal'
GROUP BY 1, 2, 3 ORDER BY 4 DESC;
```

## 17. ChEMBL's chiral flag 0 is not "racemic": morphine, and the registry on the sample (D19)

**Question (2026-12-09).** D11 reads a ChEMBL molfile with chiral flag 0 as an
AND group (`&1`, "racemic or relative"). Is that how ChEMBL means it, and could
`molecule_dictionary.chirality` replace reading the molfiles?

**Answer.** No to both. ChEMBL's molfiles are V2000 without enhanced stereo,
ChEMBL documents no meaning for the flag, and its value follows the depositor:

| | flag 0 | flag 1 |
| --- | --- | --- |
| curated single stereoisomer (`chirality = 1`), stereo drawn | 2,979 | 2,339 |
| curated racemate (`chirality = 0`), stereo drawn | 151 | 165 |

Morphine, tacrolimus, amphotericin B and ergotamine are single natural
stereoisomers with flag 0, so D11 makes them "racemic"; butaclamol, iloprost
and misoprostol are racemates with flag 1. Among compounds with drawn stereo,
flag 1 is set for 25 % of literature compounds, 24 % from BindingDB, 6 % from
patents, 77 % from MMV and 92 % from PubChem. ChEMBL's own standard InChIKey
ignores the flag. `chirality` is curated only for drugs and clinical
candidates (−1, "unchecked", for 2,883,273 of 2,897,819 compounds).

D19 therefore reads ChEMBL's drawn stereo as absolute and uses only
`chirality = 0` for an AND group; the flag becomes a column. In the sample's
registry, 9 ChEMBL molecules get an AND group (the current build: 38,167
linkable parts).

**Effect on the sample** (`registry compare`, ChEMBL pairs, current type →
registry level):

| Current | → identical | → parent | → set_subset | → stereo_different | → scaffold |
| --- | --- | --- | --- | --- | --- |
| identical (1,196) | 1,196 | | | | |
| parent (115) | 2 | 113 | | | |
| set_subset (1,285) | 550 | 86 | 489 | 160 | |
| stereo_different (496) | | | 21 | 475 | |
| scaffold (66,437) | 22 | 6 | 4 | 6 | 66,399 |
| no link | 4 | | 3 | | 3 |

(Rows and columns use the names of the time: `parent` is `processed_identical`,
`set_subset` is `stereo_subset`. After the fresh sample activity build of
2026-12-09 the ChEMBL numbers are the same; BindingDB moves only 4
`stereo_subset` tautomer pairs to `identical` and 8 imine-H pairs, see D19.)

- **Up (636):** all flag 0; 573 with `chirality = −1`, 63 curated single
  stereoisomers. Same compound, same stereo, only `&1` against absolute.
- **Down (160):** ChEMBL drew the other enantiomer of the CCD ligand, which
  `&1` used to hide. Example: `A1C7A` ("Bupivacaine", drawn (R) in the CCD)
  against CHEMBL1200749 (levobupivacaine hydrochloride, (S), flag 0, curated
  single stereoisomer): enantiomers, now `stereo_different`. Also `Y27`
  ((R)-Y-27632) against CHEMBL540097 (drawn (S)) and `SLQ` ((2S)) against
  CHEMBL518800 ((R)).
- **From `scaffold` and no link (48):** mostly the imine-H fix of D19 (case
  13), e.g. `ALG` (`[H]/N=C(\N)/NCCCC(=O)O`) and CHEMBL21157
  (`N=C(N)NCCCC(=O)O`), `LVO` and CHEMBL467058 (laninamivir octanoate),
  `4HX` and CHEMBL427286, and amidines and guanidines in `10V`, `QKK`, `27I`,
  `A1E6D`.
- **Tautomer hash:** before the fix of D19, 36 pairs reached the `tautomer`
  level only because RDKit's tautomer hash drops stereo at tautomeric atoms:
  bupropion's (R) `Y60` and (S) CHEMBL249669 (alpha-amino ketone), the E/Z
  isomers of `2CR`'s cyano-diene, the nitrile alpha-carbon of `ZGW`. With
  the level restricted to different skeletons, nothing is left: the canonical
  tautomer already merges every tautomer pair the hash finds on the sample.

**Follow-up question (2026-12-09): aren't (R)- and (S)-bupropion the same
molecule?** Chemically, close to it. The centre carries an acidic H alpha to
the ketone and racemizes through the enol in water (racemization; with one
centre it is not an epimerization), which is why bupropion is given and
mostly tested as the racemate. An "(S)" value is measured on a mixture that
equilibrates, and the (R) form in `Y60` is the one the protein selected.
`stereo_different` understates that link.

The tautomer hash is still not the right test for it. It drops the stereo
of every atom and bond in a tautomeric system, whether the centre is labile
or not: the E/Z isomers of `2CR` are not interconverting, and with RDKit's
defaults the same reasoning removes the stereo of amino-acid alpha-carbons
and of ibuprofen (D13), which are configurationally stable on assay time
scales. Whether a centre is labile depends on how acidic its C–H is
(1,3-dicarbonyl, alpha-aryl/alpha-amino ketone, thiazolidinedione C5 as in
`TDZ`/`GD4` of case 16, glutarimide C3 as in thalidomide) and on the
conditions. Options (D2/D13 change, owner's decision):

1. keep `stereo_different` and record on the link that the stereo differs
   only at tautomeric atoms (9 pairs on the sample: 7 ChEMBL, 2 BindingDB);
2. a curated SMARTS list of labile centres, set to undefined before the
   stereoisomers are enumerated, so such pairs become `set_subset`.

**Decided (2026-12-09): option 1.** `derived.molecule_links.tautomeric_stereo_only`
(migration 0016, filled by `link molecules`) is true for `stereo_different`
links whose compared parts have the same RDKit tautomer hash (v2), false for
the others, NULL for the other types. The hash keeps the stereo of amino
acids, ibuprofen and stilbene apart, but also flags non-labile E/Z bonds in a
conjugated system (`2CR`), so it is a filter, not a merge. The explorer's
*Molecule links* page filters on it. Since the core builds register (D19,
second step) the flag compares the parts' stored tautomer layers; on the
rebuilt sample 11 links have it.

**Second follow-up (2026-12-09): hash instead of CXSMILES and InChI.** The owner
chose to build `core` with the registration (D19, "option B"): molecules are one
per registration hash, and `identical`/`processed_identical` join on the hashes.
Dropping InChI from the rule alone changes about 10 sample links (tautomers
standard InChI keeps apart, case 16); the rest of the shift comes from the
stereo rule and the imine H (numbers in D19). The rebuild showed a side effect:
the hash is computed on the canonical tautomer, and where that tautomer moves a
double bond, the bond's stereo (or that of a centre next to it) is gone, so
stereoisomers merge. On the sample this merges 83 groups of activity compounds,
e.g. CHEMBL1956800/CHEMBL3623270 (Z/E benzylidene thiohydantoin), CHEMBL1419423/
CHEMBL1560234 (Z/E dehydroamino-acid amide, `C(=O)N/C(=C/Ar)` becomes the
N-acyl imine), CHEMBL5219205/CHEMBL5220856 (deuterated (R)/(S)-bupropion).
Before, the InChI (from the drawn form) kept them apart. The owner chose to
keep them apart: where the canonical tautomer has fewer defined stereo elements
than the drawn form, the drawn form is hashed (`registered_drawn_form`; the
skeleton and stereoisomers stay the tautomer's). That leaves 5 merges with
different InChIKeys (4 tautomers, and BindingDB 704137/704138, a cyclohexene
whose ring double-bond shift turns R into S), and 14 ligand pairs with stereo at
a tautomeric bond (`5BM`, `7YY`, `8E1`, ...) drop from `identical` or
`processed_identical` to `stereo_subset` with equal sets (D19, third step).

```sql
-- in linker_sample: the merged sources of CHEMBL1956800 (no row since the third step)
SELECT m.activity_molecule_id, m.smiles, string_agg(s.chembl_id, ' ')
FROM core.activity_molecules m JOIN core.activity_molecule_sources s USING (activity_molecule_id)
WHERE m.source = 'chembl'
GROUP BY 1, 2 HAVING COUNT(*) > 1 AND m.activity_molecule_id IN (
    SELECT activity_molecule_id FROM core.activity_molecule_sources WHERE chembl_id = 'CHEMBL1956800');
```

**Look it up** (in `linker_sample`; the flag and `chirality` of each ChEMBL
source molecule, and the registered form):

```sql
SELECT sm.label, sm.chembl_chiral_flag, sm.chembl_chirality, sp.smiles
FROM registry.source_molecules sm
JOIN registry.structure_properties sp USING (molregno)
WHERE sm.source = 'chembl' AND sm.label IN ('CHEMBL1200749', 'CHEMBL249669');

-- in chembl_37: flag and curated chirality of morphine
SELECT md.chembl_id, md.chirality,
       btrim(substring(split_part(cs.molfile, E'\n', 4) from 13 for 3)) AS chiral_flag
FROM molecule_dictionary md JOIN compound_structures cs USING (molregno)
WHERE md.chembl_id = 'CHEMBL70';
```

## 18. `stereo_subset` with direction `equal` under the registration hash (molecule linking, D2, D19)

**Question (2026-12-09).** After the switch to the registration hash (D19, with
the drawn form registered where the canonical tautomer loses stereo), why are
there still `stereo_subset` links whose two parts enumerate the same set of
stereoisomers?

**Answer.** The two levels compare different things:

- `identical` and `processed_identical` compare registration hashes, i.e. the
  description as written: which centres and double bonds carry stereo, whether
  it is absolute or in an AND/OR group, and, where the canonical tautomer would
  lose defined stereo, the drawn tautomer.
- `stereo_subset` needs the same stereo-free skeleton and compares the sets of
  concrete stereoisomers, enumerated from the **canonical tautomer**
  (unspecified centres and bonds expanded, AND/OR groups expanded into their
  members).

"Equal" therefore means: the hashes differ, but the enumeration cannot tell
the two descriptions apart. There are two ways this happens.

**1. Stereo that only the drawn tautomer has.** The hash is computed on the
drawn form, the stereoisomers on the canonical tautomer, which does not have
that stereo element. On the sample (`linker_sample`, third step of D19) this is
the cause of all 14 equal pairs of 667 `stereo_subset` links: 9 with one side
hashed as drawn, 5 with both.

| Ligand | Activity molecules | Hashed as drawn | Isomers |
| --- | --- | --- | ---: |
| `100` | CHEMBL473489 | both | 1 |
| `5BM` | CHEMBL100473, CHEMBL34704, CHEMBL95758 | both | 3 |
| `MQY` | CHEMBL1762153 | both | 1 |
| `7YY` | BDBM513874, BDBM749380, CHEMBL5183847 | activity | 1 |
| `ENS` | CHEMBL459141 | activity | 4 |
| `8E1` | CHEMBL1794055, BDBM7744 | structure | 2 |
| `HYM` | BDBM59103 | structure | 1 |
| `OLP` | BDBM50113707 | structure | 1 |
| `XIN` | CHEMBL2136735 | structure | 2 |

- `8E1` / CHEMBL1794055: the CCD draws an enamine with a Z double bond
  (`N/C=C2\C(=O)N…`), ChEMBL the imine/hydroxyindole tautomer without stereo
  (`N=Cc2c(O)[nH]…`). The canonical tautomer is ChEMBL's form, so the CCD side
  would lose its Z and is hashed as drawn: different hashes. In the canonical
  tautomer the former C=C is single and the new C=N has unspecified E/Z, so
  both sides enumerate the same two imine isomers.
- `100` / CHEMBL473489: both draw the same Z enol, with the tetrazole H on
  different nitrogens. Both are hashed as drawn (different hashes); the
  canonical tautomer is the diketone without stereo, one isomer each.
- `5BM` / three ChEMBL compounds: two enamine double bonds; the ligand gives
  E/Z on one, the ChEMBL compounds on both, in different combinations. In the
  canonical tautomer they become imines with two sp3 CH centres; all four
  enumerate the same 3 isomers.
- `MQY` / CHEMBL1762153: the CCD has (R) at the hydantoin's C5, ChEMBL (S). The
  canonical tautomer makes the ring aromatic (a hydroxy-imidazolone), the
  centre disappears, one "isomer" each.

Here "equal" means "equal once the tautomer has erased the stereo the two
drawings disagree about". For `MQY` and `5BM` the drawings disagree (opposite
configurations, different E/Z combinations); the stereo level cannot see it,
because it judges stereo on a structure without those elements, and only the
hash keeps the pair apart. These are the pairs that dropped from `identical` or
`processed_identical` to `stereo_subset` with the drawn-form rule (D19, third
step). The owner decided (2026-12-09) not to flag them.

**2. Different notations for the same set.** Alanine written three ways has
three hashes and one set of two isomers:

| Written | Meaning | Hash (end) | Isomers |
| --- | --- | --- | --- |
| `CC(N)C(=O)O` | undefined | …661938c084 | (R), (S) |
| `C[C@H](N)C(=O)O \|&1:1\|` | racemic mixture (AND) | …aef714a0c8 | (R), (S) |
| `C[C@H](N)C(=O)O \|o1:1\|` | one of the two, unknown which (OR) | …3822236d47 | (R), (S) |

The statements differ ("unknown", "mixture", "one of two"), the enumeration
does not. Such pairs were common while ChEMBL's chiral flag 0 was read as
racemic (case 16: 51 undefined against `&1`). Now ChEMBL stereo is absolute,
an AND group comes only from `chirality = 0` (curated racemates), and
BindingDB's `|r|` is ignored, so the sample has none.

The tautomer group of case 16 (same canonical tautomer, different standard
InChI) is gone: those pairs share a hash and are `identical` or
`processed_identical`.

**Look it up** (in `linker_sample`):

```sql
SELECT (SELECT min(trim(comp_id)) FROM core.structure_molecule_sources x
         WHERE x.structure_molecule_id = l.structure_molecule_id) AS ligand,
       (SELECT string_agg(coalesce(chembl_id, 'BDBM' || bindingdb_monomer_id, comp_id), ' ')
          FROM core.activity_molecule_sources x
         WHERE x.activity_molecule_id = l.activity_molecule_id) AS activity,
       ps.registered_drawn_form AS structure_drawn, pa.registered_drawn_form AS activity_drawn,
       ps.smiles AS structure_smiles, pa.smiles AS activity_smiles, ps.n_stereoisomers
FROM derived.molecule_links l
JOIN derived.molecule_link_types t USING (molecule_link_type_id)
JOIN core.structure_molecule_parts ps USING (structure_molecule_part_id)
JOIN core.activity_molecule_parts pa USING (activity_molecule_part_id)
WHERE t.name = 'stereo_subset' AND l.subset_direction = 'equal'
ORDER BY 1, 2;
```

## 19. BindingDB 704137 and 704138: the canonical tautomer merges two enantiomers (D13, D19)

Found in the full run of 2026-12-09 (numbers in `docs/reports/runs.md`, 2026-12-09). Among
the molecules merged by registration hash, 15 groups have InChIKeys that differ
only in the stereo layer. 14 of them are stereoisomers that should stay apart.

![The tautomer path that turns 704138 (R) into 704137 (S)](images/case19-cyclohexene-tautomer.png)

BindingDB 704137 and 704138 are the (S) and (R) enantiomers of a
4-(aminomethyl)-4-methylcyclohex-1-enyl pyrazolopyrazine, measured as a pair. The
figure shows three tautomers from RDKit's enumeration of 704138, with the same atom
numbering and layout:

1. **As drawn:** the ring double bond is on one side of the cyclohexene, and the
   quaternary carbon is a stereocentre (R) only because the two ring arms differ.
2. **A tautomer:** the pyrazole N–H hydrogen moves to the ring carbon, and the
   double bond becomes exocyclic (to the pyrazine, which turns quinoid). Both ring
   arms are now CH₂–CH₂, so the quaternary carbon is not a stereocentre.
3. **Back into the ring, on the other side:** a hydrogen moves back to the
   pyrazole. Because we keep the drawn stereo through the enumeration (D13:
   `tautomerRemoveSp3Stereo = False`, so that the α-carbon of amino acids keeps
   its configuration), the centre keeps its chiral tag. With the double bond on
   the other side, the same tag is the mirror image: (S), which is 704137.

So the tautomer set of each enantiomer contains the other one with the same score.
RDKit picks the canonical tautomer by score, then by the alphabetically first SMILES,
so both enantiomers get `C[C@@]1(CN)CC=C(…)CC1` (S) and one registration hash.
In reality the double bond doesn't move: carbon–hydrogen shifts across five bonds
are not tautomerism under assay conditions.

Before D19 the two stayed apart, because `identical` also required the same
standard InChI, which neither moves hydrogens on carbon nor drops the drawn stereo.
The drawn-form fallback of D19's third step doesn't catch it: the canonical
tautomer has as many defined stereo elements as the drawing (one), only their
meaning flipped. The same affects the stereoisomer sets, which come from the
canonical tautomer: 704138 enumerates as (S).

**All 15 groups on the full data:**

| group | what it is | correct? |
| --- | --- | --- |
| CCD `RB5`/`ROR` (D/L-ribose, open chain), `3BU`/`AOS` (open-chain aldohexoses) | the C=O walks along the sugar chain to the other end (aldose → enediol → ketose → … → aldose); read from the other end, the kept tags are the mirror image | no |
| BindingDB 704137/704138, 624356/624357, 665223/665224, 665124/665125, 665250/665251, 665260/665261, 217287/217288, 230987/230988, 484921/484923, 484922/484924; ChEMBL CHEMBL3895412/CHEMBL3962125, CHEMBL3970873/CHEMBL4108736 | 4-substituted cyclohex-1-enyl (hetero)aryls, enantiomer or diastereomer pairs: the ring double bond moves through the aryl to an N–H (as in the figure) | no |
| BindingDB 3158/3159 | one drawing with an undefined centre and a bridgehead-N tag | not an enantiomer pair |

On the sample, testing every input with a defined stereocentre whose tautomer set
holds the canonical skeleton in more than one stereo form (820 inputs), and
flipping each centre and all of them: 14 inputs share their registration hash
with another stereoisomer. 4 are wrong (704137/704138, and BindingDB 98622 = ChEMBL
2007601, a 7-oxanorbornadiene whose enantiomer would merge). 10 are right and
should stay merged: 8 cis-4,5-diaryl-2-imidazolines (ChEMBL 299883 and others,
where the real amidine N–H tautomerism makes (4R,5S) and (4S,5R) one compound) and
the H-phosphinates `BR3` and `PM4` (the P is not a real stereocentre).

**Fix (2026-12-10, D19's fourth step):** when the tautomer set
holds the canonical skeleton in several stereo forms, take the form whose bonds and
hydrogens agree most with the drawn form (tautomers keep the drawn atom numbering)
instead of the alphabetical tie-break. 704137 now registers as (S) and 704138 as (R)
(`C[C@]1(CN)CC=C(…)CC1`), D- and L-erythrose and D- and L-ribose stay apart, and so
do the stereoisomer sets. On the sample, which now holds every case-19 molecule
(`resources/sample_extras.toml`, `inchikey_blocks`), all 14 groups split and only
3158/3159 stays merged; no (CCD code, source molecule) pair changes its link type.
The same tie had silently registered open-chain D-glucose (`GLO`) as L-gulose and
D-xylose (`XLS`) as L-xylose, the chain read from the other end; they are now hashed
as drawn. The cis-imidazoline and H-phosphinate (`BR3`, `PM4`) merges depend on the
drawing again, as before D19.

**Full data (2026-12-10):** the rebuilt `linker` splits all 14 groups as well; of the
merges that differ only in the InChIKey's stereo layer, 3158/3159 is the only one left
(15 before). Two ChEMBL molecule links more (`stereo_subset` 5,417, `stereo_different`
6,525); entry links and best links unchanged in every type (`docs/reports/runs.md`, 2026-12-10).

**Look it up** (in `linker`): the merges are listed in
`data/builds/activity/molecule_duplicates.csv` and
`data/builds/structure/molecule_duplicates.csv` (`different_inchikey = True`,
same first InChIKey block).

## 20. Cimetidine is not linked to itself: same InChIKey, different registration (D19)

Found in the comparison with BioChemGraph (2026-12-10,
`docs/reports/comparison-five-resources-2026-12-10.md`): BioChemGraph links `SD9` in 9R10 to CHEMBL30
(cimetidine; target CHEMBL1743126) by identical InChIKeys
(`AQIXAKUUQRKLND-UHFFFAOYSA-N` on both sides), but `derived.molecule_links` has **no link
at all** between them, not even `scaffold` (cimetidine has a ring).

The CCD draws the cyanoguanidine with a defined C=N geometry, ChEMBL does not:

| side | SMILES |
| --- | --- |
| CCD `SD9` | `CN/C(=N/C#N)NCCSCc1[nH]cnc1C` |
| ChEMBL CHEMBL30 (registered form) | `CN/C(=N\CCSCc1[nH]cnc1C)NC#N` |

Standard InChI treats the guanidine as a mobile-H system and ignores the C=N geometry, so
the keys agree. Our canonical tautomer keeps double-bond stereo through the enumeration
(D13), so a C=N that carries E/Z cannot move, and the two drawings end in **different
skeletons** (different stereo-free SMILES): no `identical`, no `stereo_*` level, and their
scaffolds differ too because the C=N sits on the linker.

Over the whole full build (D19 fourth step, 2026-12-10), 39 of the 35,944 structure–activity
molecule pairs with the same standard InChIKey are linked only as `scaffold` (7) or not at
all (32) (`compare_triplets.py`, query `same_inchikey_not_specific`). Four causes:

| cause | CCD codes |
| --- | --- |
| E/Z drawn on an amidine/guanidine C=N on one side only (tautomer blocked) | `SD9` (cimetidine), `VCL`, `2QG`, `H1B`, `XZB`/`5V2`, `DP2`, `DP9`, `D7P`, `6H5`, `7LN` |
| charge on another atom of a delocalized cation, or a charge-separated group | `N1Z`, `8PH`, `BH3`, `BH5`, `BH8` (imidazolium bisphosphonates), `A1EI0`, `GXU`, `WXL`, `IC5`/`M7G`, `MBT` (methylene blue), `A1L` (azide), `7L5` (`[S+][O-]`), `GCP` (`[P+][O-]`), `BTO`, `CDC` |
| thiophosphate P=S vs P(=O)SH | `SP1`, `ZEV`, `GS` |
| thione/thiol, probably the tautomer limit of 100 | `5JL` |

18 BioChemGraph triplets are lost this way, and a part of the 66 ActivityFinder triplets at
its InChIKey level whose ligand is the CCD component but has no molecule link (`DP9`, `DP2`,
`D7P`).

**Options (for the owner, nothing changed yet):**

1. Remove the stereo of double bonds in a tautomeric system before the enumeration
   (the stereo of C=N in amidines and guanidines is rarely meaningful), as the third step
   already does for the hash when the tautomer loses stereo.
2. Add charge-normalization rules (move the charge of a delocalized cation to a canonical
   atom; `[S+][O-]` → `S=O`, `[P+][O-]` → `P=O`), or a resonance-invariant layer.
3. A fallback level `same_inchikey` between `stereo_different` and `scaffold`, so pairs
   that InChI calls identical are never lost.

**Look it up** (in `linker`):

```sql
SELECT s.comp_id, ms.chembl_id, sm.smiles, am.smiles
FROM core.structure_molecules sm
JOIN core.activity_molecules am USING (inchikey)
JOIN core.structure_molecule_sources s ON s.structure_molecule_id = sm.structure_molecule_id
JOIN core.activity_molecule_sources ms ON ms.activity_molecule_id = am.activity_molecule_id
WHERE NOT EXISTS (SELECT 1 FROM derived.molecule_links l
                  WHERE l.structure_molecule_id = sm.structure_molecule_id
                    AND l.activity_molecule_id = am.activity_molecule_id
                    AND l.molecule_link_type_id <= 4);
```

## 21. 2VT4: a PDBbind value reaches β1-receptor structures that PDBbind lacks (D17)

A case where PDBbind as an activity source of LinktotheVast gives PDBbind's curated values
more reach than PDBbind itself has. Found on 2026-12-10 in the full build (queries `pb_other_*` in
`paper/analysis/validation.py`; paper section "PDBbind").

**2VT4** is the turkey β1-adrenergic receptor (SIFTS: P07700, chains A–D) with cyanopindolol
(`P32`, four copies). It has **no line in the PDBbind v2020 index**, and neither ChEMBL nor
BindingDB links to it:

- **Molecule.** ChEMBL and BindingDB have cyanopindolol, but as the racemate (CHEMBL378501,
  BindingDB monomer 81499, `stereo_subset` to `P32`) or as the other enantiomer
  (CHEMBL1516015, (R), `stereo_different`). `P32` is (S)-cyanopindolol.
- **Target.** Their activities are on rat and human β1 and β2 receptors (for example
  CHEMBL3252, rat β1; CHEMBL210, human β2). None of these passes D3 against the turkey
  receptor, so no ChEMBL or BindingDB target is linked to 2VT4's chains. Only PDBbind
  targets are, because they are the crystallized turkey constructs themselves.

**PDBbind 6H7O** (turkey β1 receptor with cyanopindolol, 2018) does have a value:

```
6h7o  2.80  2018  Kd=0.14nM     // 6h7o.pdf (P32) [Incomplete ligand] [Different ligand in assay: Ligand in binding assay is racemic mixture] ligand is cyanopindolol
```

The value is stored as Kd = 0.14 nM, pChEMBL 9.85. Linked like any activity, it reaches every
cyanopindolol copy of 2VT4. All four links are:

- `identical`;
- 98.3 % identity over 98.4 % of the shorter sequence;
- site coverage 1, no binding-site mutation;
- best links.

The same value reaches six PDB entries besides its own, none of them in PDBbind v2020 and
none linked by another source at levels 1–4:

| PDB entry | `P32` copies | identity | site mutation | best link |
| --- | ---: | ---: | --- | --- |
| 6H7O (own complex) | 2 | 100.0 % | no | yes |
| 2VT4 | 4 | 98.3 % | no | yes |
| 2YCX | 2 | 98.3 % | no | yes |
| 2YCY | 2 | 98.3 % | no | yes |
| 4BVN | 1 | 98.0 % | no | yes |
| 5F8U | 2 | 98.3 % | no | yes |
| 8DCS | 1 | 94.9 % | no | yes |

All have full site coverage. Five of the six other entries meet the high-quality criteria.
8DCS falls just below 95 % identity. It was released after PDBbind v2020, so PDBbind could not
have contained it.

**What this shows.** PDBbind curates one value for one complex. In LinktotheVast the same
value becomes available for every structure of the same ligand on a matching protein, with
the sequence identity and binding-site comparison stated per link. Here that is the only
measured value these six structures get, because the measured ChEMBL and BindingDB proteins
are other species. This is the effect counted in the paper: 3,973 PDBbind activities reach
8,039 other PDB entries at levels 1–4, and 2,812 PDB entries owe their only link at these
levels to the value of another complex.

**Caveat: PDBbind's own notes are kept but not used.**

- PDBbind says the Kd was measured on racemic cyanopindolol ("Different ligand in assay").
- The note is stored (`pdbbind_staging.affinities.note`, copied to the activity's
  `activity_comment`), but linking ignores it.
- LinktotheVast registers PDBbind's ligand from the CCD (`P32`, the (S) enantiomer), so the
  links show as `identical`.
- A ChEMBL compound curated as a racemate would link as `stereo_subset`.
- Using the notes ("racemic mixture" → register as a racemate; "Incomplete ligand",
  "Different protein in assay" → flags) is open (`todo.md`, "PDBbind's index notes").

**Look it up** (in `linker`):

```sql
SELECT d.pdb_id, d.pdbbind_pdb_id, d.ligand_auth_asym_id, d.molecule_link_type_id,
       d.identity, d.site_coverage, d.has_site_mutation, d.is_best_link,
       x.standard_type, x.standard_value, x.standard_units, x.pchembl_value
FROM derived.entry_link_details d
JOIN core.activity_entry_details x USING (activity_entry_id)
WHERE d.activity_source = 'pdbbind' AND d.pdbbind_pdb_id = '6H7O'
  AND d.molecule_link_type_id <= 4
ORDER BY d.pdb_id, d.ligand_auth_asym_id;
```

## 22. 9RX1: a clean chain match to the fusion partner, caught by the binding site (D4)

A case where the chain sequences match very well and no mutation is reported, yet the
link is wrong. Comparing the sequences alone cannot tell; comparing the ligand's binding
site per copy can. Found on 2026-12-10 in the explorer's new "PDB structures" tab of the
molecule page (cyanopindolol, `P32`).

**9RX1** (cryo-EM, 4.2 Å, released 2026-07-22) is the turkey β1-adrenergic receptor with
E. coli AmpC β-lactamase inserted into its third intracellular loop: one chain A of
654 residues. SIFTS maps it in three segments:

| chain residues | UniProt | protein |
| --- | --- | --- |
| 3–208 | P07700 33–238 | β1 receptor, TM1 to TM5 |
| 209–560 | P00811 25–376 | AmpC β-lactamase |
| 561–645 | P07700 284–368 | β1 receptor, TM6 and TM7 |

One copy of `P32` ((S)-cyanopindolol) sits in the receptor's orthosteric pocket and
touches 11 residues of chain A (RCSB's neighbours): W117, T118, D121, V122, A208, S211,
F306, F307, N310, F325 and N329 (chain positions 87, 88, 91, 92, 178, 181, 583, 584,
587, 602, 606). All 11 are in the β1 segments.

**What links.** All 101 entry links of 9RX1 go to **AmpC β-lactamase** (`CHEMBL2026`):

- the target match is excellent: BLAST aligns the AmpC sequence (377 residues) to chain
  residues 186–561 at **95.2 % identity over 99.7 %** of the shorter sequence, in one HSP;
- no binding-site mutation;
- best links (rank 1, the only target);
- the molecules are 100 indoles from PubChem's AmpC qHTS (`CHEMBL1614530`, potency) and one
  Ki (`CHEMBL649554`). All are `scaffold` links via the indole ring of cyanopindolol.

The binding-site comparison shows the problem:

- `n_site_residues` 11, `n_site_unaligned` 11, **`site_coverage` 0**;
- none of the residues the ligand touches lies in the part of the chain that matches AmpC.

Judged by the chain alignment alone, nothing marks this match as wrong. Identity and
coverage are near perfect, and there is no substituted site residue to report, because the
site residues are not in the alignment at all. A method that links proteins by sequence
identity of the chain, as ActivityFinder does, has nothing that tells this match from a
real one. (9RX1 itself is not in ActivityFinder's data: it is cryo-EM and was released
after ActivityFinder's dump of 2025-04-25.) LinktotheVast compares the binding site of each
ligand copy against the measured sequence (D4), so the link carries `site_coverage` 0. The
high-quality criteria (`site_coverage = 1`) and the explorer show it as a site outside the
matched protein. Here the molecule link is `scaffold`, which the level 1–4 counts leave out
anyway; the site check would flag an `identical` link on this protein the same way.

**What does not link: the real target.** PDBbind's value for 6H7O (turkey β1 receptor with
`P32`, Kd 0.14 nM, case 21) reaches 2VT4, 8DCS and four other entries, but not 9RX1:

- The 307-residue 6H7O construct aligns to 9RX1's chain in **two HSPs**, either side of the
  AmpC insertion:
  - chain 14–211 ↔ 6–203, 97.5 %;
  - chain 559–645 ↔ 216–302, 95.4 %.
- D3 takes identity and coverage from the best single HSP: 64.5 % coverage, below 70 %, so
  the target is not linked.
- Both HSPs together would cover 92.8 % at 96.8 % identity (276 of 285 aligned residues).
  All 11 site residues lie in them and are identical in the alignment.
- 8DCS is also a fusion (T4 lysozyme + β1 receptor, SIFTS P00720 + P07700), but with the
  lysozyme at the N-terminus. The receptor aligns in one HSP there and the value links
  (94.9 %, 96.4 % coverage).

This is the GPCR-fusion group of the comparison report
(`docs/reports/comparison-five-resources-2026-12-10.md` §4.2) and the open decision on merging HSPs
(D3/D15, case 10; decided 2026-12-11: chained HSPs, D3).

**Decided and implemented on 2026-12-11** (owner: "fix 4 and flag links without binding
site coverage"; D3 amendment, D4):

- **HSPs are chained** (`sequences/hsp_chain.py`). The two β1 HSPs are collinear, so the
  6H7O construct now links to 9RX1's chain at **96.8 % identity over 92.8 %** of the
  shorter sequence. PDBbind's Kd of `P32` (0.14 nM) reaches 9RX1 as an `identical` link
  with all 11 site residues compared and identical (`site_coverage` 1, best PDBbind link).
- **Flag, not exclusion:** the 101 AmpC links keep their rows and stay ChEMBL's best links
  for this copy (AmpC is the only ChEMBL target they reach; best links are ranked per
  source), but carry `site_outside_match` = true. The flag is in `entry_link_details` and
  in the export (`ligand_activities.site_outside_match`). On the full data it marks 1,531
  links (572 ChEMBL, 11 BindingDB, 948 PDBbind).
- ChEMBL's own β1 values do not reach 9RX1: the ChEMBL target is the full-length turkey
  receptor (483 residues), of which the chain holds 291 residues (60 %).

**Look it up** (in `linker`):

```sql
-- The links of 9RX1 and their binding-site comparison
SELECT d.activity_source, d.activity_target_id, d.molecule_link_type_id, count(*) AS links,
       d.identity, d.shorter_coverage, d.n_site_residues, d.n_site_unaligned,
       d.site_coverage, d.site_outside_match, bool_and(d.is_best_link) AS best
FROM derived.entry_link_details d
WHERE d.pdb_id = '9RX1'
GROUP BY 1, 2, 3, 5, 6, 7, 8, 9, 10;

-- The β1 construct of 6H7O against 9RX1's chain: two HSPs, around the insertion
SELECT a.hsp_index, a.is_chained, a.identity, a.alignment_length, a.structure_start,
       a.structure_end, a.activity_start, a.activity_end, m.identity AS chained_identity,
       m.shorter_coverage, m.best_hsp_shorter_coverage, m.is_linked
FROM core.structure_chains c
JOIN derived.sequence_alignments a USING (structure_sequence_id)
JOIN derived.sequence_matches m USING (structure_sequence_id, activity_sequence_id)
WHERE c.pdb_id = '9RX1'
  AND a.activity_sequence_id = (SELECT DISTINCT activity_sequence_id
                                FROM derived.entry_link_details
                                WHERE pdbbind_pdb_id = '6H7O' AND pdb_id = '6H7O')
ORDER BY a.hsp_index;
```

## 23. 1FTJ: a GluA2 ligand-binding domain made of two pieces (D3 amendment)

The first of three links that chaining HSPs added on 2026-12-11 (D3 amendment,
`sequences/hsp_chain.py`). Before, the best HSP alone had to cover 70 % of the shorter
sequence. In each of these cases the binding site lies partly in the piece it missed.

**1FTJ** (X-ray, 1.9 Å, 2000) is the rat GluA2 ligand-binding domain with glutamate
(`GLU`). The "S1S2" construct is not a contiguous part of the receptor: segment S1
(before the first transmembrane helix) and segment S2 (between helices M3 and M4) are
joined by a Gly-Thr linker. The 263-residue chain therefore aligns to GluA2 (883 residues)
in two HSPs:

| HSP | identity | chain | GluA2 (CHEMBL4016) |
| --- | ---: | --- | --- |
| 1 (best) | 98.6 % | 119–263 | 652–796 (S2) |
| 2 | 100 % | 3–117 | 413–527 (S1) |

- **Before:** the best HSP covers 55.1 % of the chain (the shorter sequence), so no GluA2
  target was linked, although the chain is GluA2's own sequence.
- **Now:** chained, 99.2 % identity over 98.9 %. The same holds for every AMPA and kainate
  target in ChEMBL at ≥ 90 % (GluA2–4, rat and human, the AMPA groups).
- **The site needs both pieces.** Glutamate (copy E) touches 9 residues: Y61, P89, T91 and
  R96 in S1 (HSP 2) and L138, G141, S142, T143 and E193 in S2 (HSP 1). With the best HSP
  alone, 4 of 9 would be unaligned. All 9 are compared now and identical.
- **Links:** for copy E, identical links to 12 human and 9 rat GluA2 activities (pChEMBL
  4.2–6.6; rat GluA2 is the best ChEMBL link), plus GluA3, GluA4 and the AMPA groups.

On the full data, the GluA2 group alone gains best ChEMBL links on 149 PDB entries
(2,347 `identical` best links). This is the group that case 10 counted against
BioChemGraph (859 triplets).

## 24. 4EIY: A2a-BRIL, where the HSPs overlap by 31 residues (D3 amendment)

**4EIY** (X-ray, 1.8 Å, 2012) is the human adenosine A2a receptor with BRIL
(apocytochrome b562) in place of its third intracellular loop, bound to ZM241385 (`ZMA`).
The 447-residue chain aligns to A2a (CHEMBL251, 412 residues) in two HSPs:

| HSP | identity | chain | A2a |
| --- | ---: | --- | --- |
| 1 (best) | 90.9 % | 27–258 | 2–233 |
| 2 | 88.8 % | 322–437 | 203–316 |

- **The overlap.** On A2a, the two HSPs share residues 203–233. BLAST extends HSP 1 past
  the insertion point into the first ~25 residues of BRIL while the score holds. With a
  maximum overlap of 10 residues, the first version of the rule did not chain them. The
  limit is 50, and an overlapping column counts once, for the better HSP (decisions D3).
  On the full data, 843 pairs link with 50 that a limit of 10 left out. Most are GPCR
  fusions like this one (A2a, AT1R), and kinases with a deleted insert (PDGFRA, SRPK1).
- **Before:** 56.3 % coverage, not linked. **Now:** 92.7 % identity over 76.5 %, linked.
- **The site.** ZMA touches 13 residues: L85, F168, E169 and M177 (HSP 1); W246, L249,
  H250, N253, H264, L267, M270, Y271 and I274 in TM6 and TM7, after BRIL (HSP 2). With the
  best HSP alone, 9 of 13 would be unaligned. Now all 13 are compared and identical.
- **Links:** 97 `identical` ChEMBL links (pChEMBL 5.4–10.0), the best ChEMBL link; 5
  BindingDB and 2 PDBbind. Before, 4EIY had no ChEMBL or BindingDB link to A2a.

## 25. 1T46: Kit without its kinase insert domain (D3 amendment)

**1T46** (X-ray, 1.6 Å, 2004) is the human Kit kinase domain with imatinib (`STI`). The
construct lacks the kinase insert domain (KID), so the 313-residue chain aligns to Kit
(CHEMBL1936, 976 residues) in two HSPs, one per lobe:

| HSP | identity | chain | Kit |
| --- | ---: | --- | --- |
| 1 (best) | 96.8 % | 124–313 | 746–935 (C-lobe) |
| 2 | 100 % | 1–129 | 565–693 (N-lobe) |

Kit residues 694–745 (the KID) are missing; the HSPs overlap by 6 chain residues.

- **Before:** 60.7 % coverage, not linked. **Now:** 98.1 % identity over 100 %.
- **The site.** Imatinib touches 21 residues. 13 are in the N-lobe (HSP 2): L595, V603,
  A621, K623, E640, V643, L644, L647, V654, T670, Y672, C673, G676. 8 are in the C-lobe
  and DFG motif (HSP 1): C788, I789, H790, R791, L799, C809, D810, F811. With the best HSP
  alone, 13 of 21 would be unaligned.
- **Links:** 103 `identical` ChEMBL links to Kit (pChEMBL 5.0–7.9), the best ChEMBL link,
  and 8 to BindingDB's Kit. Variant targets (D16) link too. Where the variant changes a
  site residue, the substitution is reported (e.g. 20 of 21 identical for `Kit_variant2`).

Not every chained pair adds links. 6OHR (PLD1 with a deleted loop, ligand `MKG`) was
already linked to human PLD1 through its best HSP (72.3 % coverage). Chaining
only added the rat PLD1 sequence (identity 88.7 % for the best HSP, 90.6 % chained), which
has no activity of the molecule.

**Look it up** (in `linker`, for cases 23–25):

```sql
-- The HSPs of a chain against a target, which are chained, and the merged match
SELECT ch.pdb_id, ch.auth_asym_id, a.hsp_index, a.is_chained, a.identity,
       a.structure_start, a.structure_end, a.activity_start, a.activity_end,
       m.identity AS chained_identity, m.shorter_coverage, m.best_hsp_shorter_coverage,
       m.is_linked
FROM core.structure_chains ch
JOIN derived.sequence_alignments a USING (structure_sequence_id)
JOIN derived.sequence_matches m USING (structure_sequence_id, activity_sequence_id)
JOIN core.activity_target_sequences ats USING (activity_sequence_id)
JOIN core.activity_targets t USING (activity_target_id)
WHERE (ch.pdb_id, t.chembl_id) IN (('1FTJ', 'CHEMBL4016'), ('4EIY', 'CHEMBL251'),
                                   ('1T46', 'CHEMBL1936'))
  AND t.mutation IS NULL AND ch.auth_asym_id = 'A'
ORDER BY 1, 3;

-- Links that exist only because of chaining, per target (best ChEMBL links)
SELECT t.name, count(DISTINCT d.pdb_id) AS entries,
       count(*) FILTER (WHERE d.molecule_link_type_id = 1) AS identical
FROM derived.entry_link_details d
JOIN derived.sequence_matches m USING (structure_sequence_id, activity_sequence_id)
JOIN core.activity_targets t USING (activity_target_id)
WHERE m.n_chained_hsps > 1
  AND NOT (m.best_hsp_identity >= 90 AND m.best_hsp_shorter_coverage >= 70)
  AND d.activity_source = 'chembl' AND d.is_best_link
GROUP BY 1 ORDER BY 3 DESC;
```
