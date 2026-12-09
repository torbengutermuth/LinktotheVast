"""Where two drawn molecules differ: the atoms and bonds the Molecule links page highlights.

The two molecules of a link are aligned by their maximum common substructure (RDKit's
rdFMCS: same elements, same bond orders with aromatic only matching aromatic, rings only
to rings and only whole rings), so a scaffold link shows its different substituents and
a tautomer pair the bonds that moved. The MCS is connected, so a mixture would otherwise
be reduced to one fragment: fragments that occur identically in both (a shared
counter-ion) are paired first, the others pairwise by the largest MCS.

Atoms the MCS matches still differ when their isotope, formal charge, hydrogen count
(a neighbour outside the match counts as a hydrogen, so the atom a substituent replaces
an H on isn't marked), CIP label (R/S, from RDKit's new CIP labeller, as drawn) or
stereo group type (absolute, AND, OR) differ, and matched bonds when their E/Z label
differs. So a deuterated drug shows its deuterium atoms and their bonds, a racemate
against an enantiomer its stereocentres, and a salt its counter-ion.

Pure RDKit, no Streamlit: tested in ``tests/test_differences.py``.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler, rdFMCS

#: Seconds per fragment pair; a cancelled search keeps the largest match found so far.
MCS_TIMEOUT = 2
#: At most this many fragment pairs are compared (mixtures of many fragments).
MAX_PAIRS = 16


@dataclass(frozen=True)
class Highlight:
    """Atom and bond indices of one molecule, as parsed from its SMILES."""

    atoms: tuple[int, ...] = ()
    bonds: tuple[int, ...] = ()


@dataclass
class Differences:
    first: Highlight = field(default_factory=Highlight)
    second: Highlight = field(default_factory=Highlight)
    #: False when an MCS search timed out or too many fragments were left unpaired.
    complete: bool = True


def _with_rings(mol: Chem.Mol) -> Chem.Mol:
    """Ring info, which FMCS and substructure matching need (in place)."""
    try:
        with rdBase.BlockLogs():  # RDKit logs the violated precondition before raising
            mol.GetRingInfo().NumRings()
    except RuntimeError:  # unsanitized molecule or fragment: no ring info yet
        Chem.FastFindRings(mol)
    return mol


def _labelled(mol: Chem.Mol) -> Chem.Mol:
    mol = _with_rings(Chem.Mol(mol))
    try:
        rdCIPLabeler.AssignCIPLabels(mol)
    except Exception:  # noqa: BLE001 - without labels, stereo just isn't compared
        pass
    return mol


def _group_types(mol: Chem.Mol) -> dict[int, str]:
    return {
        atom.GetIdx(): str(group.GetGroupType())
        for group in mol.GetStereoGroups()
        for atom in group.GetAtoms()
    }


def _label(item) -> str:
    return item.GetProp("_CIPCode") if item.HasProp("_CIPCode") else ""


def _atom_key(atom: Chem.Atom, groups: dict[int, str], matched: set[int]) -> tuple:
    label = _label(atom)
    try:
        hydrogens = atom.GetTotalNumHs()
    except Exception:  # noqa: BLE001 - unsanitized molecule (metal complexes)
        hydrogens = atom.GetNumExplicitHs()
    # A neighbour outside the match counts like a hydrogen: where a substituent (or a
    # deuterium atom) replaces an H, only the substituent is highlighted, not the atom
    # that carries it.
    hydrogens += sum(1 for n in atom.GetNeighbors() if n.GetIdx() not in matched)
    # A labelled centre outside any stereo group is absolute.
    group = groups.get(atom.GetIdx(), "ABS") if label else ""
    return (atom.GetIsotope(), atom.GetFormalCharge(), hydrogens, label, group)


def _fragment_key(mol: Chem.Mol, atoms: tuple[int, ...], groups: dict[int, str]) -> tuple:
    smiles = Chem.MolFragmentToSmiles(mol, atomsToUse=list(atoms), isomericSmiles=True)
    return smiles, tuple(sorted(groups.get(i, "") for i in atoms))


def _mcs(a: Chem.Mol, b: Chem.Mol):
    """(pairs of matched atoms in a and b, pairs of matched bonds, cancelled)."""
    result = rdFMCS.FindMCS(
        [a, b],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrderExact,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=MCS_TIMEOUT,
    )
    if not result.numAtoms:
        return [], [], result.canceled
    query = Chem.MolFromSmarts(result.smartsString)
    match_a, match_b = a.GetSubstructMatch(query), b.GetSubstructMatch(query)
    if not match_a or not match_b:
        return [], [], result.canceled
    atoms = list(zip(match_a, match_b, strict=True))
    bonds = []
    for bond in query.GetBonds():
        u, v = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        bond_a = a.GetBondBetweenAtoms(match_a[u], match_a[v])
        bond_b = b.GetBondBetweenAtoms(match_b[u], match_b[v])
        if bond_a is not None and bond_b is not None:
            bonds.append((bond_a.GetIdx(), bond_b.GetIdx()))
    return atoms, bonds, result.canceled


def differences(first: Chem.Mol, second: Chem.Mol) -> Differences:
    """The atoms and bonds of each molecule that have no identical counterpart in the other."""
    a, b = _labelled(first), _labelled(second)
    groups_a, groups_b = _group_types(a), _group_types(b)
    frag_mols_a, frag_mols_b = [], []
    frags_a = Chem.GetMolFrags(a, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=frag_mols_a)
    frags_b = Chem.GetMolFrags(b, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=frag_mols_b)
    # (fragment molecule, its atom indices in the whole molecule)
    frags_a = [_with_rings(frag) for frag in frags_a]
    frags_b = [_with_rings(frag) for frag in frags_b]
    left = list(zip(frags_a, frag_mols_a, strict=True))
    by_key = defaultdict(list)
    for frag, atoms in zip(frags_b, frag_mols_b, strict=True):
        by_key[_fragment_key(b, atoms, groups_b)].append((frag, atoms))
    rest_a = []
    for frag, atoms in left:
        same = by_key.get(_fragment_key(a, atoms, groups_a))
        if same:
            same.pop()
        else:
            rest_a.append((frag, atoms))
    rest_b = [item for items in by_key.values() for item in items]

    def unmatched(mol, rest):
        atoms = {i for _, frag_atoms in rest for i in frag_atoms}
        bonds = {bond.GetIdx() for bond in mol.GetBonds() if bond.GetBeginAtomIdx() in atoms}
        return atoms, bonds

    atoms_a, bonds_a = unmatched(a, rest_a)
    atoms_b, bonds_b = unmatched(b, rest_b)
    complete = True
    pairs = 0
    for frag_a, map_a in sorted(rest_a, key=lambda item: -item[0].GetNumAtoms()):
        best = None
        for candidate in rest_b:
            if pairs >= MAX_PAIRS:
                complete = False
                break
            pairs += 1
            atoms, bonds, cancelled = _mcs(frag_a, candidate[0])
            complete &= not cancelled
            if atoms and (best is None or len(atoms) > len(best[1])):
                best = (candidate, atoms, bonds)
        if best is None:
            continue
        (frag_b, map_b), atoms, bonds = best
        rest_b.remove(best[0])
        matched_a = {map_a[i] for i, _ in atoms}
        matched_b = {map_b[j] for _, j in atoms}
        for i, j in atoms:
            ia, ib = map_a[i], map_b[j]
            if _atom_key(a.GetAtomWithIdx(ia), groups_a, matched_a) == _atom_key(
                b.GetAtomWithIdx(ib), groups_b, matched_b
            ):
                atoms_a.discard(ia)
                atoms_b.discard(ib)
        for i, j in bonds:
            bond_a = frag_a.GetBondWithIdx(i)
            bond_b = frag_b.GetBondWithIdx(j)
            whole_a = a.GetBondBetweenAtoms(
                map_a[bond_a.GetBeginAtomIdx()], map_a[bond_a.GetEndAtomIdx()]
            )
            whole_b = b.GetBondBetweenAtoms(
                map_b[bond_b.GetBeginAtomIdx()], map_b[bond_b.GetEndAtomIdx()]
            )
            if _label(whole_a) == _label(whole_b):
                bonds_a.discard(whole_a.GetIdx())
                bonds_b.discard(whole_b.GetIdx())
    return Differences(
        Highlight(tuple(sorted(atoms_a)), tuple(sorted(bonds_a))),
        Highlight(tuple(sorted(atoms_b)), tuple(sorted(bonds_b))),
        complete,
    )
