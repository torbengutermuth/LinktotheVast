# Molecule registry

This package will use RDKit to read molecules from the normalized `molecules`
table, standardize them, and assign registry identities. It will also record
relationships between partially identical molecules (for example, a shared
scaffold or parent/fragment relation) separately from exact identity.

Registry decisions should retain the input and standardized structures, the
relationship type, and the method/version used. `registry.py` is currently a
placeholder; standardization rules and relationship semantics still need to
be specified before implementing the registry.
