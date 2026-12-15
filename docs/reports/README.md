# Reports

Reports are dated snapshots, so their numbers are those of their day's build and are not
updated afterwards. For the current rules read [`../decisions.md`](../decisions.md). Link types
in reports before 2026-12-09 use the old names: `parent` = `processed_identical`, `set_subset`
= `stereo_subset`.

| Report | What it answers |
| --- | --- |
| [`runs.md`](runs.md) | The numbers of every run that introduced or changed a rule (D2–D24), oldest first |
| [`pdbbind-integration-report-2026-12-03.md`](pdbbind-integration-report-2026-12-03.md) | What PDBbind (D17) adds, validation against PDBbind's own complexes (D9), and why best links are ranked per source |
| [`pdbbind-chembl-value-agreement-2026-12-07.md`](pdbbind-chembl-value-agreement-2026-12-07.md) | PDBbind and ChEMBL values on the same complexes; matching papers through the reference entry's citation |
| [`bindingdb-integration-report-2026-12-08.md`](bindingdb-integration-report-2026-12-08.md) | What BindingDB (D18) adds, validation against its complexes, overlap with ChEMBL (Q12), why `\|r\|` is ignored |
| [`comparison-five-resources-2026-12-10.md`](comparison-five-resources-2026-12-10.md) | LinktotheVast against ActivityFinder, BioChemGraph, BindingDB and PDBbind, with every BioChemGraph miss explained; the basis of the manuscript's comparison (`paper/analysis/`) |

Removed on 2026-12-15 because later reports superseded them (they remain in the git history):
the status report of the first full run (2026-12-03), the ActivityFinder/BioChemGraph comparison
of 2026-12-08, and the BLAST run book (`next-blast-matching.md`, whose checks and pitfalls are
now in [`src/linktothevast/sequences/README.md`](../../src/linktothevast/sequences/README.md)).
