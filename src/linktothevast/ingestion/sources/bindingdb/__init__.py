"""BindingDB as a third activity source (decision D18).

:mod:`.download` fetches a monthly release (``BindingDB_All_<YYYYMM>_tsv.zip``,
MD5-checked), :mod:`.tsv` parses its rows (pure), :mod:`.load` fills
``bindingdb_staging``, and :mod:`.entries` adds the activities to
``build activity``. BindingDB's rows imported from ChEMBL are loaded but left
out of the build: they are ChEMBL's own activities.
"""
