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


def terminal_amides(mol):
    """Only one amide carbonyl. Symmetric urea has two equivalent N choices."""
    if any(a.GetFormalCharge() or a.GetAtomicNum() not in (6, 7, 8, 9, 17, 35, 53)
           for a in mol.GetAtoms()):
        raise OutsideScope("伯酰胺或脲仅支持中性有机骨架。")
    hits = mol.GetSubstructMatches(Chem.MolFromSmarts("[NH2;D1]-[CX3](=[OX1])"))
    if not hits or len({hit[1] for hit in hits}) != 1:
        raise OutsideScope("需要一个带游离 NH2 的羧酰胺或脲羰基。")
    center = mol.GetAtomWithIdx(hits[0][1])
    nitrogens = {a.GetIdx() for a in center.GetNeighbors() if a.GetAtomicNum() == 7}
    if len(nitrogens) == 1 and not any(a.GetAtomicNum() == 6 for a in center.GetNeighbors()):
        raise OutsideScope("暂不处理氨基甲酸酯、甲酰胺或酰肼。")
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 8 and atom.GetIdx() != hits[0][2]:
            raise OutsideScope("不处理共存含氧基团。")
        if atom.GetAtomicNum() == 7 and atom.GetIdx() not in nitrogens:
            if not atom.GetIsAromatic() or atom.GetTotalNumHs():
                raise OutsideScope("不处理共存游离胺或其他活性氮。")
        if atom.GetAtomicNum() != 6 and any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
            raise OutsideScope("不处理相邻杂原子。")
    return [hit[0] for hit in hits], "urea_n" if len(nitrogens) == 2 else "amide_n"
