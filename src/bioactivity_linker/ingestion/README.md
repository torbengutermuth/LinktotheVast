# Ingestion

This package downloads source data and turns it into activity entries and
structure entries in the shared PostgreSQL data model. Source-specific code
lives in adapters under `sources/`; the common adapter contract and utilities
live alongside `base.py`.

## Adapter contract (planned)

Each adapter implements three idempotent steps, keyed by source release:

1. **fetch**: download raw files into `DATA_DIR/<source>/<release>/` and
   record checksums in `source_releases`. Skip the download if the
   checksummed files already exist.
2. **transform**: parse raw files into a per-source staging schema with `COPY`.
3. **load**: map staging rows into core tables with SQL: source molecules,
   targets and their sequences, and activity or structure entries.

## Sources

| Source | Produces | Acquisition |
| --- | --- | --- |
| PDB / CCD | Structure entries | Public bulk download (mmCIF, CCD) |
| ChEMBL | Activity entries | PostgreSQL dump, restored into its own staging schema |
| BindingDB | Activity entries | TSV download |
| PDBbind | Activity and structure entries | **User-supplied file**: current releases require registration/licensing |

Entry scope follows D1 and D5 in [`../../../docs/decisions.md`](../../../docs/decisions.md):

- all activity entries are kept, with source metadata;
- structure entries use all protein chains, plus per-chain distances to each
  ligand;
- ligands on the [unwanted-ligand list](../resources/unwanted_ligands.csv)
  are skipped.

Each adapter documents its upstream release procedure, required inputs,
transformations, source-ID mapping, and licence. Licence terms differ (for
example, ChEMBL is CC BY-SA), which affects redistribution of derived tables;
check the current terms before publishing any output.

The current source modules are placeholders; no downloads or database writes
are implemented yet.
