"""Standardize source molecules: standard InChI plus further representations.

Both sides go through the same steps, so their InChIs are comparable:

- ChEMBL molecules come as molfiles. They are standardized with
  ``chembl_structure_pipeline.standardizer.standardize_molblock`` (the
  ChEMBL pipeline's own entry point, which keeps the molfile's wedge bonds).
- CCD components come as stereo SMILES. RDKit turns them into a molfile with
  2D coordinates and wedges, which then takes the same path.
- BindingDB ligands come as ChemAxon CXSMILES (D18). Their stereo is read
  as absolute, as for the CCD, also with ChemAxon's ``|r|`` flag ("all
  stereocentres relative"), which RDKit ignores anyway: in BindingDB the
  drawn configuration agrees with the CIP label of the ligand's name as often
  with the flag as without it (98 %), so the flag carries no information
  there (`docs/bindingdb-integration-report-2026-12-08.md` §6).

The molecule's standard InChI is generated from the standardized molfile
(``MolBlockToInchi``), as ChEMBL does for its ``standard_inchi``. On a sample
of ChEMBL 37 this reproduces ChEMBL's ``standard_inchi_key`` exactly. Only
standardization is applied, not ``get_parent``: the molecule keeps its salts,
solvents, and mixtures as recorded (decided 2026-12-01).

From the same standardized molfile come the further representations of
:mod:`linktothevast.molecules.representations` (decision D11): the
molecule's parts (fragments, isotope-free and neutralized, each with its own
InChI), canonical CXSMILES with enhanced stereo, and Bemis–Murcko scaffolds.

Everything here is pure: no database access, so it runs in worker processes
and in unit tests.
"""

from __future__ import annotations

from dataclasses import dataclass

from chembl_structure_pipeline import standardizer
from rdkit import Chem, RDLogger

from linktothevast.molecules.inchi import inchi_from_molblock, inchikey
from linktothevast.molecules.representations import Representations, representations

#: Inputs understood by :func:`standardize_record`.
MOLFILE = "molfile"
SMILES = "smiles"
#: ChemAxon CXSMILES (BindingDB): stereo absolute, ``|r|`` ignored (D18).
CXSMILES = "cxsmiles"


@dataclass(frozen=True)
class Standardized:
    inchi: str
    inchikey: str
    representations: Representations


class StandardizationError(ValueError):
    """The input could not be parsed, standardized, or turned into an InChI."""


def quiet_rdkit() -> None:
    """Silence RDKit's per-molecule warnings (also used as a pool initializer)."""
    RDLogger.DisableLog("rdApp.*")


def _standardize_molblock(molblock: str) -> tuple[str, str, str]:
    """``(standardized molfile, InChI, InChIKey)``."""
    if not molblock or not molblock.strip():
        raise StandardizationError("empty molfile")
    try:
        standardized = standardizer.standardize_molblock(molblock)
    except Exception as exc:  # the pipeline raises plain RDKit errors
        raise StandardizationError(f"standardization failed: {exc}") from exc
    if not standardized:
        raise StandardizationError("molfile could not be parsed")
    inchi = inchi_from_molblock(standardized)
    if not inchi:
        raise StandardizationError("no InChI could be generated")
    key = inchikey(inchi)
    if not key:
        raise StandardizationError("no InChIKey could be generated")
    return standardized, inchi, key


def from_molblock(molblock: str, *, absolute_stereo: bool = False) -> Standardized:
    """Standardize a molfile; InChI, InChIKey, and representations.

    The molfile's chiral flag decides absolute vs. racemic/relative stereo
    unless ``absolute_stereo`` is set.
    """
    standardized, inchi, key = _standardize_molblock(molblock)
    return Standardized(inchi, key, representations(standardized, absolute_stereo=absolute_stereo))


def _smiles_to_molblock(smiles: str) -> str:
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
        return Chem.MolToMolBlock(mol)
    except Exception as exc:
        raise StandardizationError(f"no molfile could be written: {exc}") from exc


def from_smiles(smiles: str, *, absolute_stereo: bool = True) -> Standardized:
    """Standardize a SMILES string via a molfile; by default its stereo counts as absolute
    (CCD). With ``absolute_stereo=False`` the molfile has chiral flag 0 (relative)."""
    return from_molblock(_smiles_to_molblock(smiles), absolute_stereo=absolute_stereo)


def from_cxsmiles(smiles: str) -> Standardized:
    """Standardize a ChemAxon CXSMILES (BindingDB): stereo absolute, ``|r|`` ignored (D18)."""
    return from_smiles(smiles, absolute_stereo=True)


def standardize_record(
    record: tuple[str, str, str | None],
) -> tuple[str, Standardized | None, str | None]:
    """``(source_id, kind, text)`` → ``(source_id, result, error)``.

    For ``multiprocessing``: never raises, so one bad molecule cannot stop a
    pool. ``kind`` is :data:`MOLFILE`, :data:`SMILES`, or :data:`CXSMILES`. A molecule whose
    representations fail still has its InChI (the failure is recorded in
    ``result.representations.error`` and the parts' ``error``).
    """
    source_id, kind, value = record
    try:
        if kind == MOLFILE:
            result = from_molblock(value or "")
        elif kind == SMILES:
            result = from_smiles(value or "")
        elif kind == CXSMILES:
            result = from_cxsmiles(value or "")
        else:
            raise StandardizationError(f"unknown input kind {kind!r}")
    except StandardizationError as exc:
        return source_id, None, str(exc)
    except Exception as exc:  # anything else from RDKit: record, don't crash
        return source_id, None, f"{type(exc).__name__}: {exc}"
    return source_id, result, None
