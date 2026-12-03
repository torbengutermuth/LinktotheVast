"""Which Bemis–Murcko scaffolds get scaffold links (decision D2, revised 2026-12-03).

Pure: no database. A scaffold is linked if it has at least ``min_atoms``
heavy atoms, or if it is on the allow-list (``resources/scaffold_allow_list.toml``).
Single small rings are the reason: on the full data, benzene alone gave 84.5
of 93.3 million scaffold links, and a cutoff of 7 heavy atoms removes 93 % of
them while keeping all but 125 of the ~14,000 scaffolds that occur on both
sides. Sugars reduce to a bare ring below the cutoff, hence the allow-list.

``link molecules`` applies this to the scaffolds that occur on both sides (a
few ten thousand), so the rule can change without rebuilding ``core``.
"""

from __future__ import annotations

import tomllib
from collections.abc import Iterable
from dataclasses import dataclass, field
from importlib.resources import files
from pathlib import Path

from rdkit import Chem

#: Default minimum number of heavy atoms of a linked scaffold (decided 2026-12-03).
DEFAULT_MIN_SCAFFOLD_ATOMS = 7
#: Resource file with the scaffolds linked regardless of their size.
ALLOW_LIST = "scaffold_allow_list.toml"


def canonical_scaffold(smiles: str) -> str:
    """``smiles`` as the builds write scaffolds: canonical, without stereo."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Not a valid scaffold SMILES: {smiles!r}")
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def heavy_atoms(smiles: str) -> int | None:
    """Number of heavy atoms of a scaffold SMILES; None if RDKit cannot read it."""
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else mol.GetNumHeavyAtoms()


@dataclass(frozen=True)
class ScaffoldRule:
    """At least ``min_atoms`` heavy atoms, or on ``allowed`` (canonical SMILES)."""

    min_atoms: int = DEFAULT_MIN_SCAFFOLD_ATOMS
    allowed: frozenset[str] = field(default_factory=frozenset)

    @classmethod
    def load(cls, min_atoms: int = DEFAULT_MIN_SCAFFOLD_ATOMS, path: Path | None = None):
        """The rule with the allow-list from ``path``, by default the packaged one."""
        source = (
            path.read_text("utf-8")
            if path is not None
            else files("bioactivity_linker.resources").joinpath(ALLOW_LIST).read_text("utf-8")
        )
        allowed = tomllib.loads(source).get("scaffolds", [])
        return cls(min_atoms, frozenset(canonical_scaffold(s) for s in allowed))

    def links(self, smiles: str) -> bool:
        """Whether parts with this scaffold get scaffold links."""
        if smiles in self.allowed:
            return True
        atoms = heavy_atoms(smiles)
        return atoms is not None and atoms >= self.min_atoms

    def linked(self, scaffolds: Iterable[str]) -> list[str]:
        """The scaffolds of ``scaffolds`` that are linked, in their order."""
        return [s for s in scaffolds if self.links(s)]
