"""Reference keys for parts that are excluded from linking (decision D12).

- **Counter-ions and solvents:** the salt and solvent lists that ship with
  ``chembl_structure_pipeline`` (``data/salts.smi``, ``data/solvents.smi``),
  the same lists ChEMBL's ``get_parent`` strips. They are matched on the
  InChIKey's first block (connectivity), so stereo and protonation variants
  (L-/D-tartrate, mesylate/mesylic acid) match too.
- **Unwanted ligands:** the structures of the CCD codes with status
  ``exclude`` on the project's unwanted-ligand list (D5), matched on the full
  InChIKey.

Both are computed exactly like molecule parts (isotopes removed,
neutralized; :func:`~bioactivity_linker.molecules.representations.describe_part`),
so they compare with ``*_molecule_parts.inchikey``. When a part counts as a
counter-ion depends on the rest of the molecule and is decided in SQL during
the build (``ingestion/entries.py``).
"""

from __future__ import annotations

from collections.abc import Iterable
from functools import cache
from pathlib import Path

import chembl_structure_pipeline
from rdkit import Chem

from bioactivity_linker.molecules.representations import describe_part
from bioactivity_linker.molecules.standardize import StandardizationError, from_smiles

DATA_DIR = Path(chembl_structure_pipeline.__file__).parent / "data"
LIST_FILES = ("salts.smi", "solvents.smi")


def _entries(path: Path) -> Iterable[tuple[str, str]]:
    """``(name, SMILES)`` pairs; lines are ``name<TAB>SMILES``."""
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            name, _, smiles = line.rpartition("\t")
            yield (name.strip() or smiles.strip()), smiles.strip()


@cache
def counterion_keys() -> dict[str, str]:
    """InChIKey connectivity block → name, for every counter-ion and solvent."""
    keys: dict[str, str] = {}
    for file in LIST_FILES:
        for name, smiles in _entries(DATA_DIR / file):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                continue
            for fragment in Chem.GetMolFrags(mol, asMols=True):
                part = describe_part(fragment)
                if part.inchikey:
                    keys.setdefault(part.inchikey[:14], name)
    return keys


def unwanted_keys(structures: Iterable[tuple[str, str | None]]) -> dict[str, str]:
    """Full part InChIKey → CCD code, from ``(code, SMILES)`` of the excluded codes."""
    keys: dict[str, str] = {}
    for code, smiles in structures:
        try:
            parts = from_smiles(smiles or "").representations.parts
        except StandardizationError:
            continue
        for part in parts:
            if part.inchikey:
                keys.setdefault(part.inchikey, code)
    return keys
