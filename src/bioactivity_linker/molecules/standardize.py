"""Standardize source molecules and compute their standard InChI.

Both sides go through the same steps, so their InChIs are comparable:

- ChEMBL molecules come as molfiles. They are standardized with
  ``chembl_structure_pipeline.standardizer.standardize_molblock`` (the
  ChEMBL pipeline's own entry point, which keeps the molfile's wedge bonds).
- CCD components come as stereo SMILES. RDKit turns them into a molfile with
  2D coordinates and wedges, which then takes the same path.

The standard InChI is generated from the standardized molfile
(``MolBlockToInchi``), as ChEMBL does for its ``standard_inchi``. On a sample
of ChEMBL 37 this reproduces ChEMBL's ``standard_inchi_key`` exactly.

Only standardization is applied, not ``get_parent``: salts, solvents, and
other mixtures are kept as recorded (decided 2026-12-01). Parent forms are a
later linking key (decision D2).

Everything here is pure: no database access, so it runs in worker processes
and in unit tests.
"""

from __future__ import annotations

from dataclasses import dataclass

from chembl_structure_pipeline import standardizer
from rdkit import Chem, RDLogger

#: Inputs understood by :func:`standardize_record`.
MOLFILE = "molfile"
SMILES = "smiles"


@dataclass(frozen=True)
class Standardized:
    inchi: str
    inchikey: str


class StandardizationError(ValueError):
    """The input could not be parsed, standardized, or turned into an InChI."""


def quiet_rdkit() -> None:
    """Silence RDKit's per-molecule warnings (also used as a pool initializer)."""
    RDLogger.DisableLog("rdApp.*")


def from_molblock(molblock: str) -> Standardized:
    """Standardize a molfile and return its standard InChI and InChIKey."""
    if not molblock or not molblock.strip():
        raise StandardizationError("empty molfile")
    try:
        standardized = standardizer.standardize_molblock(molblock)
    except Exception as exc:  # the pipeline raises plain RDKit errors
        raise StandardizationError(f"standardization failed: {exc}") from exc
    if not standardized:
        raise StandardizationError("molfile could not be parsed")
    inchi = Chem.MolBlockToInchi(standardized) or _inchi_without_dative_bonds(standardized)
    if not inchi:
        raise StandardizationError("no InChI could be generated")
    inchikey = Chem.InchiToInchiKey(inchi)
    if not inchikey:
        raise StandardizationError("no InChIKey could be generated")
    return Standardized(inchi, inchikey)


def _inchi_without_dative_bonds(molblock: str) -> str:
    """InChI of ``molblock`` after removing its dative (coordinative) bonds.

    The standardizer writes metal–ligand coordination (porphyrins, chlorophylls,
    cobalamin, ammine complexes) as dative bonds, which the InChI library's
    molfile reader rejects. Standard InChI disconnects metals anyway, so the
    bonds are removed rather than turned into single bonds (which would make
    NH3 ligands NH2-). On the CCD's metal complexes this reproduces the CCD's
    InChIKey for about two thirds and its skeleton for all; the rest differ in
    E/Z or H-count details next to the metal.
    """
    mol = Chem.MolFromMolBlock(molblock, sanitize=False)
    if mol is None:
        return ""
    dative = [
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for b in mol.GetBonds()
        if b.GetBondType() == Chem.BondType.DATIVE
    ]
    if not dative:
        return ""
    editable = Chem.RWMol(mol)
    for begin, end in dative:
        editable.RemoveBond(begin, end)
    editable.UpdatePropertyCache(strict=False)
    return Chem.MolBlockToInchi(Chem.MolToMolBlock(editable, kekulize=False))


def from_smiles(smiles: str) -> Standardized:
    """Standardize a SMILES string via a molfile; see the module docstring."""
    if not smiles or not smiles.strip():
        raise StandardizationError("empty SMILES")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        # Some CCD SMILES (metal complexes, unusual valences) fail sanitization;
        # the pipeline repairs valences itself, so try once more without it.
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            raise StandardizationError("SMILES could not be parsed")
        mol.UpdatePropertyCache(strict=False)
    try:
        molblock = Chem.MolToMolBlock(mol)
    except Exception as exc:
        raise StandardizationError(f"no molfile could be written: {exc}") from exc
    return from_molblock(molblock)


def standardize_record(
    record: tuple[str, str, str | None],
) -> tuple[str, str | None, str | None, str | None]:
    """``(source_id, kind, text)`` → ``(source_id, inchi, inchikey, error)``.

    For ``multiprocessing``: never raises, so one bad molecule cannot stop a
    pool. ``kind`` is :data:`MOLFILE` or :data:`SMILES`.
    """
    source_id, kind, value = record
    try:
        if kind == MOLFILE:
            result = from_molblock(value or "")
        elif kind == SMILES:
            result = from_smiles(value or "")
        else:
            raise StandardizationError(f"unknown input kind {kind!r}")
    except StandardizationError as exc:
        return source_id, None, None, str(exc)
    except Exception as exc:  # anything else from RDKit: record, don't crash
        return source_id, None, None, f"{type(exc).__name__}: {exc}"
    return source_id, result.inchi, result.inchikey, None
