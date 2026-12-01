"""Further representations of a standardized molecule: parts, CXSMILES, scaffolds.

Decided 2026-12-01 (decision D11 in ``docs/decisions.md``):

- **Parts:** the molecule is split into its disconnected fragments (a salt, a
  hydrate, a co-crystal, a mixture). Each distinct fragment is one part, with
  how often it occurs (``n_copies``) and whether it is organic (contains
  carbon). Inorganic parts (Na+, Cl-, water, metals) are kept and flagged, so
  molecules without carbon have parts too. Each part has its isotopes removed
  (all isotope labels, e.g. deuterium) and is neutralized
  (``chembl_structure_pipeline`` ``uncharge_mol``, as in ChEMBL's parent), so
  the acetate of sodium acetate becomes acetic acid. Each part gets its own
  standard InChI.
- **Canonical CXSMILES with enhanced stereo**, for the molecule and each part.
  Standard InChI only knows absolute stereo, so the stereo groups come from
  the standardized molfile: a ChEMBL molfile with chiral flag 0 (racemic or
  relative configuration) puts its stereocentres into an AND group (``&1``),
  chiral flag 1 into the absolute group (``a``). CCD stereo comes from 3D
  coordinates and is absolute, so CCD molecules are treated like chiral flag
  1 (``absolute_stereo=True``) and both sides write the same CXSMILES for the
  same enantiomer. Only the enhanced-stereo and radical fields are written,
  no coordinates.
- **Bemis–Murcko scaffold** of each part (RDKit ``MurckoScaffold``: ring
  systems and linkers, atom types and bond orders kept, decision D2), as a
  canonical SMILES **without** stereo; parts without rings have none.

For molecule linking (decision D13), all SMILES are written from the
**canonical tautomer** (RDKit ``TautomerEnumerator``), so a structure drawn
as another tautomer gets the same SMILES. RDKit's default would remove the
stereo of centres next to carbonyl groups (every amino acid), so it runs with
``tautomerRemoveSp3Stereo`` and ``tautomerRemoveBondStereo`` off; stereo
groups are kept. Each part also gets

- its canonical SMILES **without any stereo** (``smiles_without_stereo``), and
- all **stereoisomers** its stereo description allows, as canonical isomeric
  SMILES (RDKit ``EnumerateStereoisomers``): undefined centres and double
  bonds take both configurations, an AND/OR group both of its relative forms
  as a unit, and absolute centres stay fixed. Parts with more than
  :data:`MAX_STEREOISOMERS` isomers are not enumerated (``stereo_capped``).

The InChIs do not depend on the tautomer: they are generated from the
standardized molfile, and standard InChI normalizes mobile hydrogens itself.

Pure functions over RDKit molecules: no database access.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

from chembl_structure_pipeline import standardizer
from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    GetStereoisomerCount,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

from bioactivity_linker.molecules.inchi import inchi_from_molblock, inchikey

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


@dataclass(frozen=True)
class Part:
    """One distinct fragment of a molecule, isotope-free and neutralized."""

    inchi: str | None
    inchikey: str | None
    smiles: str | None
    scaffold_smiles: str | None
    is_organic: bool
    n_copies: int
    n_heavy_atoms: int
    error: str | None = None
    #: Canonical SMILES of the canonical tautomer without any stereo.
    smiles_without_stereo: str | None = None
    #: Every stereoisomer as canonical isomeric SMILES (empty if capped).
    stereoisomers: tuple[str, ...] = ()
    #: More than MAX_STEREOISOMERS possible isomers, so none were enumerated.
    stereo_capped: bool = False


@dataclass(frozen=True)
class Representations:
    #: Canonical CXSMILES of the whole molecule's canonical tautomer, as standardized
    #: (salts and isotopes kept).
    smiles: str | None
    #: Disconnected fragments, counting repeated ones (2 for a hydrochloride).
    n_fragments: int
    #: Distinct fragments: organic ones first, larger first.
    parts: tuple[Part, ...]
    error: str | None = None

    @property
    def is_mixture(self) -> bool:
        return self.n_fragments > 1


def read_standardized(molblock: str, *, absolute_stereo: bool) -> Chem.Mol:
    """The standardized molfile as an RDKit molecule with enhanced-stereo groups.

    ``absolute_stereo`` ignores the molfile's chiral flag and treats all
    stereocentres as absolute (for CCD components; see the module docstring).
    """
    mol = Chem.MolFromMolBlock(molblock)
    if mol is None:
        mol = Chem.MolFromMolBlock(molblock, sanitize=False)
        if mol is None:
            raise ValueError("standardized molfile could not be read")
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
            catchErrors=True,
        )
    if absolute_stereo:
        mol.SetIntProp("_MolFileChiralFlag", 1)
    Chem.TranslateChiralFlagToStereoGroups(mol)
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


def clean_part(fragment: Chem.Mol) -> Chem.Mol:
    """Remove isotope labels and neutralize one fragment."""
    editable = Chem.RWMol(fragment)
    for atom in editable.GetAtoms():
        atom.SetIsotope(0)
    # Former deuterium/tritium atoms are now ordinary explicit hydrogens.
    mol = Chem.RemoveHs(editable.GetMol(), sanitize=False)
    mol = standardizer.uncharge_mol(mol)
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)
    # A centre made symmetric by the isotope removal (CHD -> CH2) loses its stereo.
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _molblock(mol: Chem.Mol) -> str:
    try:
        return Chem.MolToMolBlock(mol)
    except Exception:  # aromatic systems RDKit cannot kekulize
        return Chem.MolToMolBlock(mol, kekulize=False)


def describe_part(fragment: Chem.Mol, *, tautomers: dict[str, Chem.Mol] | None = None) -> Part:
    """All representations of one (raw) fragment; errors are recorded, not raised.

    ``tautomers`` maps CXSMILES to an already computed canonical tautomer, so a
    single-fragment molecule does not canonicalize the same structure twice.
    """
    is_organic = any(a.GetAtomicNum() == CARBON for a in fragment.GetAtoms())
    heavy = sum(1 for a in fragment.GetAtoms() if a.GetAtomicNum() > 1)
    try:
        mol = clean_part(fragment)
    except Exception as exc:
        return Part(None, None, None, None, is_organic, 1, heavy, f"cleaning failed: {exc}")
    inchi = inchi_from_molblock(_molblock(mol)) or None
    key = (inchikey(inchi) or None) if inchi else None
    tautomer = _tautomer_of(mol, tautomers)
    try:
        smiles = enhanced_smiles(tautomer)
    except Exception:
        smiles = None
    try:
        flat = Chem.MolToSmiles(tautomer, isomericSmiles=False) or None
    except Exception:
        flat = None
    try:
        isomers, capped = stereoisomers(tautomer)
    except Exception:
        isomers, capped = (), False
    try:
        scaffold = scaffold_smiles(tautomer)
    except Exception:
        scaffold = None
    error = None if key else "no InChI could be generated"
    return Part(inchi, key, smiles, scaffold, is_organic, 1, heavy, error, flat, isomers, capped)


def _tautomer_of(mol: Chem.Mol, cache: dict[str, Chem.Mol] | None) -> Chem.Mol:
    if cache is None:
        return canonical_tautomer(mol)
    try:
        key = enhanced_smiles(mol)
    except Exception:
        return canonical_tautomer(mol)
    if key not in cache:
        cache[key] = canonical_tautomer(mol)
    return cache[key]


def split_parts(
    mol: Chem.Mol, *, tautomers: dict[str, Chem.Mol] | None = None
) -> tuple[int, tuple[Part, ...]]:
    """``(number of fragments, distinct parts)``; identical fragments are counted once."""
    try:
        fragments = Chem.GetMolFrags(mol, asMols=True)
    except Exception:
        fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    distinct: dict[str, Part] = {}
    for fragment in fragments:
        part = describe_part(fragment, tautomers=tautomers)
        identity = part.inchikey or part.smiles or f"#{len(distinct)}"
        if identity in distinct:
            seen = distinct[identity]
            distinct[identity] = replace(seen, n_copies=seen.n_copies + 1)
        else:
            distinct[identity] = part
    ordered = sorted(
        distinct.values(), key=lambda p: (not p.is_organic, -p.n_heavy_atoms, p.inchikey or "")
    )
    return len(fragments), tuple(ordered)


def representations(molblock: str, *, absolute_stereo: bool) -> Representations:
    """CXSMILES, fragment count, and parts of a standardized molfile; never raises."""
    try:
        mol = read_standardized(molblock, absolute_stereo=absolute_stereo)
    except Exception as exc:
        return Representations(None, 0, (), f"{type(exc).__name__}: {exc}")
    tautomers: dict[str, Chem.Mol] = {}
    try:
        smiles = enhanced_smiles(_tautomer_of(mol, tautomers))
    except Exception:
        smiles = None
    try:
        n_fragments, parts = split_parts(mol, tautomers=tautomers)
    except Exception as exc:
        return Representations(smiles, 0, (), f"splitting failed: {exc}")
    return Representations(smiles, n_fragments, parts)
