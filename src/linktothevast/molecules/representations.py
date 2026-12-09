"""Representations shared by the registration (decisions D11, D13, D19).

Pure helpers over RDKit molecules (no database access), used by
:mod:`linktothevast.molecules.registration`, which builds the ``core`` molecules
and parts since 2026-12-09 (D19). Until then a ChEMBL-pipeline path in this module
and ``molecules/standardize.py`` did, with stereo read from the molfile's chiral flag.

- **Canonical tautomer** (D13, RDKit ``TautomerEnumerator``): a structure drawn
  as another tautomer gets the same SMILES. RDKit's default would remove the
  stereo of centres next to carbonyl groups (every amino acid), so it runs with
  ``tautomerRemoveSp3Stereo`` and ``tautomerRemoveBondStereo`` off; stereo groups
  are kept. The enumeration limit is set per process (:func:`set_max_tautomers`).
- **Canonical CXSMILES with enhanced stereo** (D11): only the enhanced-stereo and
  radical fields, no coordinates.
- **Stereoisomers** (D13): all a part's stereo description allows, as canonical
  isomeric SMILES (RDKit ``EnumerateStereoisomers``): undefined centres and double
  bonds take both configurations, an AND/OR group both of its relative forms as a
  unit, and absolute centres stay fixed. Parts with more than
  :data:`MAX_STEREOISOMERS` isomers are not enumerated (``stereo_capped``).
- **Bemis–Murcko scaffold** (D2): ring systems and linkers, atom types and bond
  orders kept, as a canonical SMILES without stereo; acyclic parts have none.
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    GetStereoisomerCount,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

#: CXSMILES extensions written: stereo groups and radicals (no coordinates or labels).
CX_FIELDS = Chem.CXSmilesFields.CX_ENHANCEDSTEREO | Chem.CXSmilesFields.CX_RADICALS
CARBON = 6
#: Default limit of the tautomer enumeration behind canonicalization, used for
#: both RDKit's ``MaxTautomers`` and ``MaxTransforms`` (RDKit's defaults: 1,000
#: each). Large molecules (peptides) took up to 1.5 s with RDKit's defaults; at
#: 100 a ChEMBL sample is 4x faster and 3 in 1,500 molecules, all large, get
#: another (still deterministic) canonical tautomer. Configurable per build
#: (``--max-tautomers``, :func:`set_max_tautomers`).
DEFAULT_MAX_TAUTOMERS = 100
#: Parts with more possible stereoisomers are not enumerated (decided 2026-12-01).
MAX_STEREOISOMERS = 1024
STEREO_OPTIONS = StereoEnumerationOptions(onlyUnassigned=True, unique=True)


def _tautomer_enumerator() -> rdMolStandardize.TautomerEnumerator:
    params = rdMolStandardize.CleanupParameters()
    # RDKit's defaults remove stereo from every centre or double bond that some
    # tautomer could touch, e.g. the alpha carbon of every amino acid.
    params.tautomerRemoveSp3Stereo = False
    params.tautomerRemoveBondStereo = False
    params.tautomerReassignStereo = True
    enumerator = rdMolStandardize.TautomerEnumerator(params)
    enumerator.SetMaxTautomers(_max_tautomers)
    enumerator.SetMaxTransforms(_max_tautomers)
    return enumerator


_TAUTOMERS: rdMolStandardize.TautomerEnumerator | None = None
_max_tautomers = DEFAULT_MAX_TAUTOMERS


def set_max_tautomers(limit: int) -> None:
    """Set the tautomer enumeration limit of this process (tautomers and transforms).

    Worker processes must call it themselves (``ingestion.entries.standardize_all``).
    """
    global _TAUTOMERS, _max_tautomers
    if limit < 1:
        raise ValueError(f"max_tautomers must be at least 1, not {limit}")
    if limit != _max_tautomers:
        _max_tautomers = limit
        _TAUTOMERS = None


def max_tautomers() -> int:
    """The tautomer enumeration limit of this process."""
    return _max_tautomers


def canonical_tautomer(mol: Chem.Mol) -> Chem.Mol:
    """RDKit's canonical tautomer, keeping stereocentres and stereo groups.

    Falls back to ``mol`` itself if the enumeration fails.
    """
    global _TAUTOMERS
    if _TAUTOMERS is None:  # one per (worker) process
        _TAUTOMERS = _tautomer_enumerator()
    try:
        return _TAUTOMERS.Canonicalize(mol)
    except Exception:
        return mol


def enhanced_smiles(mol: Chem.Mol) -> str:
    """Canonical CXSMILES with canonicalized enhanced-stereo groups."""
    copy = Chem.Mol(mol)
    copy.RemoveAllConformers()
    Chem.CanonicalizeEnhancedStereo(copy)
    return Chem.MolToCXSmiles(copy, Chem.SmilesWriteParams(), CX_FIELDS)


def stereoisomers(mol: Chem.Mol) -> tuple[tuple[str, ...], bool]:
    """``(isomer SMILES, capped)``: every stereoisomer the stereo description allows."""
    if GetStereoisomerCount(mol, options=STEREO_OPTIONS) > MAX_STEREOISOMERS:
        return (), True
    isomers = {Chem.MolToSmiles(isomer) for isomer in EnumerateStereoisomers(mol, STEREO_OPTIONS)}
    return tuple(sorted(isomers)), False


def scaffold_smiles(mol: Chem.Mol) -> str | None:
    """Canonical SMILES of the Bemis–Murcko scaffold without stereo; None if acyclic."""
    copy = Chem.Mol(mol)
    Chem.FastFindRings(copy)  # unsanitized parts (metal complexes) lack ring info
    if copy.GetRingInfo().NumRings() == 0:
        return None
    scaffold = MurckoScaffold.GetScaffoldForMol(copy)
    if scaffold.GetNumAtoms() == 0:
        return None
    Chem.RemoveStereochemistry(scaffold)
    return Chem.MolToSmiles(scaffold, isomericSmiles=False) or None
