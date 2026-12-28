"""Single-ring reducing-end hypothesis. Never reorder the input atoms."""
from rdkit import Chem


def open_reducing_end(mol):
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) != 1 or len(rings[0]) not in (5, 6):
        return None
    ring = [mol.GetAtomWithIdx(i) for i in rings[0]]
    if (sorted(a.GetAtomicNum() for a in ring) != [6] * (len(ring) - 1) + [8]
            or any(a.GetHybridization() != Chem.HybridizationType.SP3 for a in ring)
            or any(a.GetAtomicNum() not in {6, 8, 15} for a in mol.GetAtoms())):
        return None
    ether = next(a for a in ring if a.GetAtomicNum() == 8)
    hydroxyls = [(a, o) for a in ring for o in a.GetNeighbors()
                 if o.GetAtomicNum() == 8 and o.GetTotalNumHs() == 1]
    if len({a.GetIdx() for a, _ in hydroxyls}) < 2:
        return None
    ends = [(a, o) for a, o in hydroxyls if mol.GetBondBetweenAtoms(a.GetIdx(), ether.GetIdx())]
    if len(ends) != 1:
        return None
    c, oh = ends[0]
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
