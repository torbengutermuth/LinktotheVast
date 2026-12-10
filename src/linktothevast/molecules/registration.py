"""Register molecules by RDKit's registration hash, without the ChEMBL structure pipeline.

Decision D19 (2026-12-09, Proposed; run on the sample): the identity model of lwreg
(RDKit's ``RegistrationHash`` layers). The ``core`` builds register every source
molecule here (:func:`build_record`, ``ingestion/entries.py``), deduplicate molecules
by hash and link on it (``linking/molecule_links.py``); :mod:`linktothevast.registry`
writes the same registrations into lwreg's table layout as a cross-check. Pure
functions: no database, so they run in worker processes and in unit tests.

**Inputs and stereo.** Every source comes as SMILES: the CCD's and PDBbind's
stereo SMILES (:data:`SMILES`), BindingDB's ChemAxon CXSMILES (:data:`CXSMILES`),
and ChEMBL's ``canonical_smiles`` (:data:`CHEMBL_SMILES`), which carries the
same structure as its molfile. Drawn stereo is read as **absolute** on every
side. ChEMBL's molfile chiral flag is not used: its value follows the
depositor, not the chemistry (flag 0 on most curated single stereoisomers such
as morphine). Only ChEMBL's curated ``chirality = 0`` (dosed as a racemate)
puts the drawn centres into an AND group. Explicit stereo groups of a
CXSMILES are kept.

**Standardization** (instead of ``chembl_structure_pipeline``): RDKit
``RemoveHs`` (also hydrogens that define double-bond stereo, so an imine's
``[H]/N=`` loses its H and its C=N stereo), ``Normalize`` (RDKit's default
transforms) and the charge-balancing ``Uncharger``, so a salt keeps its charges
and a lone carboxylate is neutralized. No fragment step (lwreg's ``fragment``,
``charge`` and ``super`` options would keep only the largest fragment) and no
metal disconnection.

**What is registered**, each with its layers and full hash:

- the **whole molecule** (mixtures, salts and isotopes as recorded),
- each distinct **part** (fragment; isotopes removed, neutralized),
- each part's **Bemis–Murcko scaffold**, and the molecule's **entry scaffold**:
  the sorted, distinct part scaffolds joined with ``.``.

Molecules and parts are registered as their **canonical tautomer** (decision
D13, with the same stereo-keeping settings), so the ``canonical_smiles`` layer
is the canonical-tautomer CXSMILES and structures drawn as other tautomers get
the same hash. The tautomer hash (v2) is stored as a further layer.

**Unless the canonical tautomer loses defined stereo** (decided 2026-12-09,
``docs/cases.md`` case 17): where it moves a double bond that carried E/Z, or the
H of a defined centre, the drawn stereo would be gone and stereoisomers would
share a hash (Z/E benzylidene thiohydantoins, deuterated (R)/(S)-bupropion). Then
the **drawn form** (standardized, not tautomerized) is registered instead
(``drawn_form``), and its hash keeps the stereo. The stereo-free SMILES, the
tautomer hash, the stereoisomers and the scaffold still come from the canonical
tautomer (``canonical``), so such a part still meets its other tautomers in
``stereo_subset``. The InChI of
each molecule and part is generated from the standardized drawn form, as
before, so ChEMBL's ``standard_inchi_key`` still matches and the D12 exclusion
lists (keyed by InChIKey) apply unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

from rdkit import Chem, RDLogger
from rdkit.Chem import RegistrationHash
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.RegistrationHash import HashLayer

from linktothevast.molecules.inchi import inchi_from_molblock, inchikey
from linktothevast.molecules.representations import (
    CARBON,
    canonical_tautomer,
    enhanced_smiles,
    scaffold_smiles,
    stereoisomers,
)

#: Input kinds.
SMILES = "smiles"  # CCD and PDBbind: stereo SMILES, absolute
CXSMILES = "cxsmiles"  # BindingDB: ChemAxon CXSMILES, absolute, explicit groups kept
CHEMBL_SMILES = "chembl_smiles"  # ChEMBL canonical_smiles + curated chirality
#: ChEMBL ``canonical_smiles`` of a curated racemate (``chirality = 0``): drawn centres
#: in an AND group. The build chooses the kind (:func:`chembl_kind`), so its records
#: stay ``(source_id, kind, text)``.
CHEMBL_RACEMIC_SMILES = "chembl_racemic_smiles"
KINDS = (SMILES, CXSMILES, CHEMBL_SMILES, CHEMBL_RACEMIC_SMILES)

#: ChEMBL ``molecule_dictionary.chirality``: dosed as a racemic mixture.
CHEMBL_RACEMIC = 0

#: lwreg's ``standardization`` label for this chain (``registration_metadata``,
#: ``molblocks``); change it when the chain changes, so old registries are refused.
STANDARDIZATION = (
    "linktothevast:removeHs(bondStereo)|normalize|uncharge"
    "|canonical_tautomer(closest_stereo_form)|drawn_if_tautomer_loses_stereo"
)
#: lwreg's ``useTautomerHashv2``: v2 merges more real tautomers (case 16: 040, 55E).
TAUTOMER_HASH_V2 = True

#: The hash layers, in lwreg's column order (``hashes`` after ``fullhash``).
LAYERS = (
    HashLayer.FORMULA,
    HashLayer.CANONICAL_SMILES,
    HashLayer.NO_STEREO_SMILES,
    HashLayer.TAUTOMER_HASH,
    HashLayer.NO_STEREO_TAUTOMER_HASH,
    HashLayer.ESCAPE,
    HashLayer.SGROUP_DATA,
)


class RegistrationError(ValueError):
    """The input could not be parsed or standardized."""


def quiet_rdkit() -> None:
    """Silence RDKit's per-molecule warnings (also used as a pool initializer)."""
    RDLogger.DisableLog("rdApp.*")


def chembl_kind(chirality: int | None) -> str:
    """The input kind of a ChEMBL ``canonical_smiles`` with its curated ``chirality``."""
    return CHEMBL_RACEMIC_SMILES if chirality == CHEMBL_RACEMIC else CHEMBL_SMILES


@dataclass(frozen=True)
class Registered:
    """One registered structure: lwreg's hash row plus what we keep about it."""

    fullhash: str
    layers: tuple[str, ...]  # in LAYERS order
    molblock: str  # V3000 of the registered structure
    n_heavy_atoms: int
    is_organic: bool
    #: Canonical CXSMILES of the registered structure (= the canonical_smiles layer
    #: unless RDKit writes it differently; kept for display and comparisons).
    smiles: str | None = None

    @property
    def canonical_smiles(self) -> str:
        return self.layers[1]

    @property
    def no_stereo_smiles(self) -> str:
        return self.layers[2]

    @property
    def tautomer_hash(self) -> str:
        return self.layers[3]


@dataclass(frozen=True)
class Part:
    #: The identity: the canonical tautomer, or the drawn form if that loses stereo.
    structure: Registered
    n_copies: int
    #: Standard InChI(Key) of the cleaned drawn part (D12 lists are keyed by InChIKey).
    inchi: str | None
    inchikey: str | None
    stereoisomers: tuple[str, ...] = ()
    stereo_capped: bool = False
    scaffold: Registered | None = None
    #: The canonical tautomer's registration (``structure`` itself unless ``drawn_form``):
    #: stereo-free SMILES and tautomer hash for the stereo link types.
    canonical: Registered | None = None
    #: The canonical tautomer lost defined stereo, so the drawn form is registered.
    drawn_form: bool = False

    @property
    def skeleton(self) -> Registered:
        return self.canonical or self.structure


@dataclass(frozen=True)
class Registration:
    #: The identity: the canonical tautomer, or the drawn form if that loses stereo.
    molecule: Registered
    inchi: str | None
    inchikey: str | None
    n_fragments: int
    parts: tuple[Part, ...] = field(default_factory=tuple)
    #: Sorted, distinct part scaffolds joined with "." (None if no part has rings).
    scaffold: Registered | None = None
    #: The canonical tautomer lost defined stereo, so the drawn form is registered.
    drawn_form: bool = False


# --------------------------------------------------------------------------- reading


def _parse_smiles(value: str) -> Chem.Mol:
    if not value or not value.strip():
        raise RegistrationError("empty SMILES")
    mol = Chem.MolFromSmiles(value)
    if mol is None:
        # Some CCD SMILES (metal complexes, unusual valences) fail sanitization.
        params = Chem.SmilesParserParams()
        params.sanitize = False
        mol = Chem.MolFromSmiles(value, params)
        if mol is None:
            raise RegistrationError("SMILES could not be parsed")
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
            catchErrors=True,
        )
    return mol


def apply_stereo_rule(mol: Chem.Mol, *, racemic: bool) -> Chem.Mol:
    """Drawn centres outside an explicit stereo group become absolute, or an AND group
    (racemic) when ``racemic``; explicit groups (BindingDB's CXSMILES) stay."""
    mol.SetIntProp("_MolFileChiralFlag", 0 if racemic else 1)
    Chem.TranslateChiralFlagToStereoGroups(mol)
    return mol


def read_input(kind: str, value: str | None, *, chirality: int | None = None) -> Chem.Mol:
    """Parse one source structure and apply the stereo rule."""
    if kind not in KINDS:
        raise RegistrationError(f"unknown input kind {kind!r}")
    mol = _parse_smiles(value or "")
    racemic = kind == CHEMBL_RACEMIC_SMILES or (
        kind == CHEMBL_SMILES and chirality == CHEMBL_RACEMIC
    )
    return apply_stereo_rule(mol, racemic=racemic)


# --------------------------------------------------------------------------- standardization


def _remove_hs(mol: Chem.Mol) -> Chem.Mol:
    """Explicit hydrogens removed, also those that define double-bond stereo.

    RDKit's default keeps them, so a CCD imine drawn ``[H]/N=C(/N)`` kept its H and
    C=N stereo and never matched ``N=C(N)`` (``docs/cases.md`` case 13, ``todo.md``
    §2). Without the H such a bond has no stereo (amidines and guanidines
    interconvert); C=C stereo moves to the remaining neighbour and is kept.
    """
    params = Chem.RemoveHsParameters()
    params.removeDefiningBondStereo = True
    return Chem.RemoveHs(mol, params, sanitize=False)


def _quietly(step, mol: Chem.Mol) -> Chem.Mol:
    """Apply ``step``; keep ``mol`` if RDKit fails on an unusual structure."""
    try:
        result = step(mol)
    except Exception:
        return mol
    return result if result is not None else mol


def standardize(mol: Chem.Mol) -> Chem.Mol:
    """RemoveHs, Normalize, Uncharge (charge-balancing); fragments and metals kept."""
    mol = _quietly(_remove_hs, mol)
    mol = _quietly(rdMolStandardize.Normalize, mol)
    mol = _quietly(rdMolStandardize.Uncharger(canonicalOrder=True).uncharge, mol)
    mol.UpdatePropertyCache(strict=False)
    return mol


def clean_part(fragment: Chem.Mol) -> Chem.Mol:
    """Isotope labels removed and neutralized (RDKit's Uncharger, not ChEMBL's)."""
    editable = Chem.RWMol(fragment)
    for atom in editable.GetAtoms():
        atom.SetIsotope(0)
    mol = _quietly(_remove_hs, editable.GetMol())
    mol = _quietly(rdMolStandardize.Uncharger(canonicalOrder=True).uncharge, mol)
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)
    # A centre made symmetric by the isotope removal (CHD -> CH2) loses its stereo.
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


# --------------------------------------------------------------------------- hashing


def _molblock(mol: Chem.Mol) -> str:
    try:
        return Chem.MolToV3KMolBlock(mol)
    except Exception:  # aromatic systems RDKit cannot kekulize
        return Chem.MolToV3KMolBlock(mol, kekulize=False)


def _inchi(mol: Chem.Mol) -> tuple[str | None, str | None]:
    try:
        block = Chem.MolToMolBlock(mol)
    except Exception:
        block = Chem.MolToMolBlock(mol, kekulize=False)
    value = inchi_from_molblock(block) or None
    return value, (inchikey(value) or None) if value else None


def register(mol: Chem.Mol) -> Registered:
    """The registration layers and full hash of ``mol`` as it is (no further changes)."""
    copy = Chem.Mol(mol)
    copy.RemoveAllConformers()
    layers = RegistrationHash.GetMolLayers(copy, enable_tautomer_hash_v2=TAUTOMER_HASH_V2)
    try:
        smiles = enhanced_smiles(copy)
    except Exception:
        smiles = None
    return Registered(
        fullhash=RegistrationHash.GetMolHash(layers),
        layers=tuple(layers[layer] for layer in LAYERS),
        molblock=_molblock(copy),
        n_heavy_atoms=sum(1 for a in copy.GetAtoms() if a.GetAtomicNum() > 1),
        is_organic=any(a.GetAtomicNum() == CARBON for a in copy.GetAtoms()),
        smiles=smiles,
    )


def register_scaffold(smiles: str | None) -> Registered | None:
    """A scaffold SMILES (canonical, without stereo) as a registered structure."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        params = Chem.SmilesParserParams()
        params.sanitize = False
        mol = Chem.MolFromSmiles(smiles, params)
        if mol is None:
            return None
        mol.UpdatePropertyCache(strict=False)
    return register(mol)


def entry_scaffold_smiles(part_scaffolds: list[str | None]) -> str | None:
    """The entry scaffold: the distinct part scaffolds, sorted and joined with ``.``."""
    distinct = sorted({s for s in part_scaffolds if s})
    return ".".join(distinct) or None


# --------------------------------------------------------------------------- molecules


def _tautomer(mol: Chem.Mol, cache: dict[str, Chem.Mol]) -> Chem.Mol:
    try:
        key = Chem.MolToCXSmiles(mol)
    except Exception:
        return canonical_tautomer(mol)
    if key not in cache:
        cache[key] = canonical_tautomer(mol)
    return cache[key]


def _n_defined_stereo(mol: Chem.Mol) -> int:
    """Defined stereo elements: centres and double bonds with a given configuration."""
    try:
        return sum(
            1
            for info in Chem.FindPotentialStereo(Chem.Mol(mol))
            if info.specified == Chem.StereoSpecified.Specified
        )
    except Exception:  # unusual structures: assume nothing to lose
        return 0


def tautomer_loses_stereo(drawn: Chem.Mol, tautomer: Chem.Mol) -> bool:
    """Whether the canonical tautomer has fewer defined stereo elements than the drawn form."""
    if tautomer is drawn:
        return False
    return _n_defined_stereo(tautomer) < _n_defined_stereo(drawn)


def _identity(drawn: Chem.Mol, tautomer: Chem.Mol) -> tuple[Registered, Registered, bool]:
    """``(identity, canonical tautomer, drawn form used)`` of one structure."""
    canonical = register(tautomer)
    if tautomer_loses_stereo(drawn, tautomer):
        return register(drawn), canonical, True
    return canonical, canonical, False


def _describe_part(fragment: Chem.Mol, cache: dict[str, Chem.Mol]) -> Part:
    cleaned = clean_part(fragment)
    inchi, key = _inchi(cleaned)
    tautomer = _tautomer(cleaned, cache)
    structure, canonical, drawn = _identity(cleaned, tautomer)
    try:
        isomers, capped = stereoisomers(tautomer)
    except Exception:
        isomers, capped = (), False
    try:
        scaffold = register_scaffold(scaffold_smiles(tautomer))
    except Exception:
        scaffold = None
    return Part(structure, 1, inchi, key, isomers, capped, scaffold, canonical, drawn)


def register_molecule(mol: Chem.Mol) -> Registration:
    """Register a parsed source molecule (stereo rule applied): whole, parts, scaffolds."""
    standardized = standardize(mol)
    cache: dict[str, Chem.Mol] = {}
    inchi, key = _inchi(standardized)
    whole, _, whole_drawn = _identity(standardized, _tautomer(standardized, cache))
    try:
        fragments = Chem.GetMolFrags(standardized, asMols=True)
    except Exception:
        fragments = Chem.GetMolFrags(standardized, asMols=True, sanitizeFrags=False)
    distinct: dict[str, Part] = {}
    for fragment in fragments:
        part = _describe_part(fragment, cache)
        seen = distinct.get(part.structure.fullhash)
        if seen is None:
            distinct[part.structure.fullhash] = part
        else:
            distinct[part.structure.fullhash] = replace(seen, n_copies=seen.n_copies + 1)
    parts = tuple(
        sorted(
            distinct.values(),
            key=lambda p: (
                not p.structure.is_organic,
                -p.structure.n_heavy_atoms,
                p.structure.fullhash,
            ),
        )
    )
    scaffold = register_scaffold(
        entry_scaffold_smiles([p.scaffold.canonical_smiles if p.scaffold else None for p in parts])
    )
    return Registration(whole, inchi, key, len(fragments), parts, scaffold, whole_drawn)


def register_record(
    record: tuple[str, str, str | None, int | None],
) -> tuple[str, Registration | None, str | None]:
    """``(source_id, kind, text, chirality)`` → ``(source_id, registration, error)``.

    For ``multiprocessing``: never raises, so one bad molecule cannot stop a pool.
    """
    source_id, kind, value, chirality = record
    try:
        return source_id, register_molecule(read_input(kind, value, chirality=chirality)), None
    except RegistrationError as exc:
        return source_id, None, str(exc)
    except Exception as exc:  # anything else from RDKit: record, don't crash
        return source_id, None, f"{type(exc).__name__}: {exc}"


def build_record(
    record: tuple[str, str, str | None],
) -> tuple[str, Registration | None, str | None]:
    """``(source_id, kind, text)`` → ``(source_id, registration, error)``, for the core builds.

    A molecule counts as registered only with a standard InChI(Key): the core tables
    keep it (``same_inchi``, the D12 lists, searches). Never raises.
    """
    source_id, kind, value = record
    source_id, result, error = register_record((source_id, kind, value, None))
    if result is not None and not result.inchikey:
        return source_id, None, "no InChI could be generated"
    return source_id, result, error
