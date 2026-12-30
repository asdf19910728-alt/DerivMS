"""Reducing-end hypothesis, preserving heavy-atom indices."""
from rdkit import Chem

from derivms.reactions.acetyl_scope import linked_sugars


def n_acetylhexosamine(mol):
    # Only a neutral monoester on the exocyclic C6 is permitted.
    end = "[OX2][PX4](=[OX1])([OH])[OH]" if any(a.GetAtomicNum() == 15 for a in mol.GetAtoms()) else "[OH]"
    pattern = Chem.MolFromSmarts(
        f"[CH3]C(=O)[NH][CH]1[CH]([OH])O[CH]([CH2]{end})[CH]([OH])[CH]1[OH]")
    return mol.GetNumAtoms() == pattern.GetNumAtoms() and mol.HasSubstructMatch(pattern)


def open_reducing_end(mol, *, methoxy=False):
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) == 2 and methoxy:
        alcohols = mol.GetSubstructMatches(Chem.MolFromSmarts("[OH]-[CX4]"))
        if not 7 <= len(alcohols) <= 8 or not linked_sugars(mol, len(alcohols)):
            return None
        if len({c for _, c in alcohols}) != len(alcohols):
            return None
    elif len(rings) != 1 or len(rings[0]) not in (5, 6):
        return None
    if (any(a.GetAtomicNum() not in {6, 8, 15} for a in mol.GetAtoms())
            and not (methoxy and n_acetylhexosamine(mol))):
        return None
    ends = [end for ring in rings for end in _free_ends(mol, ring)]
    if len(ends) != 1:
        return None
    c, oh, ether = ends[0]
    if sum(n.GetAtomicNum() == 8 for n in c.GetNeighbors()) != 2:
        return None
    idx = c.GetIdx()
    opened = Chem.RWMol(mol)
    opened.RemoveBond(idx, ether.GetIdx())
    opened.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    opened.GetBondBetweenAtoms(idx, oh.GetIdx()).SetBondType(Chem.BondType.DOUBLE)
    for i in (ether.GetIdx(), oh.GetIdx()):
        atom = opened.GetAtomWithIdx(i)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    Chem.SanitizeMol(opened)
    Chem.AssignStereochemistry(opened, cleanIt=True, force=True)
    return opened.GetMol(), idx, oh.GetIdx()



def _free_ends(mol, indices):
    ring = [mol.GetAtomWithIdx(i) for i in indices]
    if (sorted(a.GetAtomicNum() for a in ring) != [6] * (len(ring) - 1) + [8]
            or any(a.GetHybridization() != Chem.HybridizationType.SP3 for a in ring)):
        return []
    ether = next(a for a in ring if a.GetAtomicNum() == 8)
    hydroxyls = [(a, o) for a in ring for o in a.GetNeighbors()
                 if o.GetAtomicNum() == 8 and o.GetTotalNumHs() == 1]
    if len({a.GetIdx() for a, _ in hydroxyls}) < 2:
        return []
    return [(a, o, ether) for a, o in hydroxyls if mol.GetBondBetweenAtoms(a.GetIdx(), ether.GetIdx())]
