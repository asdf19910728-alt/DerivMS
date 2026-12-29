"""Structural limits for extended O-acetylation (ADR-0030)."""
from rdkit import Chem


def flavone_oxygens(mol):
    # Only the exocyclic oxygen of the chromenone scaffold is a spectator.
    core = Chem.MolFromSmarts("O=c1cc(-c2ccccc2)oc2ccccc12")
    return {match[0] for match in mol.GetSubstructMatches(core)}


def linked_sugars(mol, alcohols):
    """Two saturated, disjoint sugar rings connected by an anomeric O bridge."""
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) != 2 or set(rings[0]).intersection(rings[1]):
        return False
    atoms = list(mol.GetAtoms())
    if any(a.GetAtomicNum() not in (6, 8) or a.GetHybridization() != Chem.HybridizationType.SP3
           for a in atoms):
        return False
    if not 10 <= sum(a.GetAtomicNum() == 6 for a in atoms) <= 12:
        return False
    if sum(a.GetAtomicNum() == 8 for a in atoms) != alcohols + 3:
        return False
    for ring in rings:
        if len(ring) not in (5, 6) or sum(atoms[i].GetAtomicNum() == 8 for i in ring) != 1:
            return False
        if sum(any(n.GetTotalNumHs() == 1 and n.GetAtomicNum() == 8 for n in atoms[i].GetNeighbors())
               for i in ring) < 2:
            return False
    for o in atoms:
        if o.IsInRing() or o.GetAtomicNum() != 8 or o.GetDegree() != 2:
            continue
        left, right = o.GetNeighbors()
        for a, b in ((left, right), (right, left)):
            if not any(n.IsInRing() and n.GetAtomicNum() == 8 for n in a.GetNeighbors()):
                continue
            for first, second in (rings, rings[::-1]):
                if a.GetIdx() in first and (b.GetIdx() in second or any(
                        n.GetIdx() in second for n in b.GetNeighbors())):
                    return True
    return False
