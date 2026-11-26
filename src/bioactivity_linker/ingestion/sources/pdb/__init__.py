"""PDB acquisition: Chemical Component Dictionary, SEQRES sequences, and ligand placements.

No coordinate files are downloaded. See :mod:`.download` for fetching and
:mod:`.load` for building the queryable tables.
"""

from bioactivity_linker.ingestion.sources.pdb.download import PARTS, PdbDownloadResult, download_pdb
from bioactivity_linker.ingestion.sources.pdb.load import load_pdb

__all__ = ["PARTS", "PdbDownloadResult", "download_pdb", "load_pdb"]
