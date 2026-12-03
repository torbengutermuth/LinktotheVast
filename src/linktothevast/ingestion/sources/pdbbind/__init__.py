"""PDBbind as a second activity source (decision D17).

Only PDBbind's binding data are used; its structures are the PDB's, already in
``pdb_staging``. :mod:`.download` registers a hand-downloaded release (no
scripted download: PDBbind needs a login), :mod:`.index` parses the index
files, :mod:`.load` fills ``pdbbind_staging``, and :mod:`.entries` adds the
activities to ``build activity``.
"""
