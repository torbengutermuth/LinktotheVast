# Ingestion

This package will download and transform PDBBind, ChEMBL, PDB, and BindingDB
data into the shared PostgreSQL data model. Downloading and parsing belong in
source-specific adapters under `sources/`; common ingestion interfaces and
utilities belong alongside `base.py`.

Each adapter should document its upstream release/download procedure, required
inputs, transformations, and source-ID mapping. Preserve raw provenance and
original measurement values. The current source modules are placeholders; no
downloads or database writes are implemented yet.
