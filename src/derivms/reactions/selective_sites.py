"""Site predicates for the C-level labels in ADR-0031."""
from rdkit import Chem

from derivms.reactions.group_inference import OutsideScope


def betaine_oxygen(mol):
    ammonium = mol.GetSubstructMatches(Chem.MolFromSmarts("[N+;X4]([CX4])([CX4])([CX4])[CX4]"))
    acid = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4]-[CX3](=O)[O-;X1]"))
    if len(ammonium) != 1 or len(acid) != 1:
        raise OutsideScope("正丁醇限一个饱和季铵和一个羧酸根组成的分子内盐。")
    allowed = set(acid[0]) | {ammonium[0][0]}
    for a in mol.GetAtoms():
        if a.GetIdx() in allowed:
            continue
        if not a.GetFormalCharge() and (a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3
                or a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1 and a.GetNeighbors()[0].GetAtomicNum() == 6):
            continue
        raise OutsideScope("季铵羧酸内盐仅支持饱和烃骨架与共存醇羟基。")
    return acid[0][-1]


def adenine_pair(mol):
    """Find N6 and N1 on an N9 glycoside, retaining sugar and phosphate graph."""
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        raise OutsideScope("氯乙醛仅处理未解离的腺苷类单片段。")
    for count in range(4):
        tail = "[O]-[P](=[O])([OH])-" * count + "[OH]"
        for second in ("[CH]1[OH]", "[CH2]1"):
            pattern = Chem.MolFromSmarts(
                "[NH2]-c1ncnc2c1ncn2-[CH]1O[CH]([CH2]"+tail+")[CH]([OH])"+second)
            if mol.GetNumAtoms() != pattern.GetNumAtoms() or mol.GetNumBonds() != pattern.GetNumBonds():
                continue
            match = mol.GetSubstructMatch(pattern)
            if match:
                return match[0], match[2]
    raise OutsideScope("氯乙醛限腺苷或 2′-脱氧腺苷类，含零至三个线性 5′ 磷酸。")


def etheno_bridge(mol, n6, n1):
    edited = Chem.RWMol(mol)
    nitrogen = edited.GetAtomWithIdx(n6)
    nitrogen.SetNumExplicitHs(0)
    nitrogen.SetNoImplicit(True)
    carbon = nitrogen.GetNeighbors()[0].GetIdx()
    edited.GetBondBetweenAtoms(n6, carbon).SetBondType(Chem.BondType.AROMATIC)
    edited.GetBondBetweenAtoms(n6, carbon).SetIsAromatic(True)
    first = edited.AddAtom(Chem.Atom(6))
    second = edited.AddAtom(Chem.Atom(6))
    for idx in (n6, first, second):
        edited.GetAtomWithIdx(idx).SetIsAromatic(True)
    for a, b in ((n6, first), (first, second), (second, n1)):
        edited.AddBond(a, b, Chem.BondType.AROMATIC)
    Chem.SanitizeMol(edited)
    Chem.AssignStereochemistry(edited, cleanIt=True, force=True)
    return edited.GetMol()
