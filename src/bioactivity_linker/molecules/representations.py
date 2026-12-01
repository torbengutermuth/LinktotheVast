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

Pure functions over RDKit molecules: no database access.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

from chembl_structure_pipeline import standardizer
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

from bioactivity_linker.molecules.inchi import inchi_from_molblock, inchikey

#: CXSMILES extensions written: stereo groups and radicals (no coordinates or labels).
CX_FIELDS = Chem.CXSmilesFields.CX_ENHANCEDSTEREO | Chem.CXSmilesFields.CX_RADICALS
CARBON = 6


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


@dataclass(frozen=True)
class Representations:
    #: Canonical CXSMILES of the whole molecule, as standardized (salts and isotopes kept).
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


def describe_part(fragment: Chem.Mol) -> Part:
    """All representations of one (raw) fragment; errors are recorded, not raised."""
    is_organic = any(a.GetAtomicNum() == CARBON for a in fragment.GetAtoms())
    heavy = sum(1 for a in fragment.GetAtoms() if a.GetAtomicNum() > 1)
    try:
        mol = clean_part(fragment)
    except Exception as exc:
        return Part(None, None, None, None, is_organic, 1, heavy, f"cleaning failed: {exc}")
    inchi = inchi_from_molblock(_molblock(mol)) or None
    key = (inchikey(inchi) or None) if inchi else None
    try:
        smiles = enhanced_smiles(mol)
    except Exception:
        smiles = None
    try:
        scaffold = scaffold_smiles(mol)
    except Exception:
        scaffold = None
    error = None if key else "no InChI could be generated"
    return Part(inchi, key, smiles, scaffold, is_organic, 1, heavy, error)


def split_parts(mol: Chem.Mol) -> tuple[int, tuple[Part, ...]]:
    """``(number of fragments, distinct parts)``; identical fragments are counted once."""
    try:
        fragments = Chem.GetMolFrags(mol, asMols=True)
    except Exception:
        fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    distinct: dict[str, Part] = {}
    for fragment in fragments:
        part = describe_part(fragment)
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
    try:
        smiles = enhanced_smiles(mol)
    except Exception:
        smiles = None
    try:
        n_fragments, parts = split_parts(mol)
    except Exception as exc:
        return Representations(smiles, 0, (), f"splitting failed: {exc}")
    return Representations(smiles, n_fragments, parts)
