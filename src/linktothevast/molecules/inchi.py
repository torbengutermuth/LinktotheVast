"""Standard InChI generation, shared by molecules and their parts."""

from __future__ import annotations

from rdkit import Chem


def inchi_from_molblock(molblock: str) -> str:
    """Standard InChI of a molfile, or ``""`` if none can be generated.

    The InChI library reads the molfile itself (``MolBlockToInchi``), as ChEMBL
    does for its ``standard_inchi``. If it rejects the molfile because of
    dative bonds, they are removed and the InChI is generated again
    (:func:`inchi_without_dative_bonds`).
    """
    return Chem.MolBlockToInchi(molblock) or inchi_without_dative_bonds(molblock)


def inchi_without_dative_bonds(molblock: str) -> str:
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


def inchikey(inchi: str) -> str:
    return Chem.InchiToInchiKey(inchi) or ""
