"""UniProt sequences of the accessions annotated to the public targets (D21).

:mod:`.download` fetches, from UniProt's REST API, the sequence of every accession in
``ids.public_target_accessions`` (ChEMBL, BindingDB, SIFTS), resolving secondary
accessions to their entry and deleted ones to their last UniParc sequence; :mod:`.load`
fills ``uniprot_staging``. The explorer compares structure chains and activity sequences
with them (mutations in UniProt numbering).
"""
