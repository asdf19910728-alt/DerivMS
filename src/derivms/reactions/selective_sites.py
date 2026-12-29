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
