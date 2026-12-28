"""Bounded functional-group scope on the original heavy-atom order (ADR-0024)."""
from dataclasses import dataclass

from rdkit import Chem

from derivms.reactions.group_inference import OutsideScope, prepare_amino_acid


@dataclass(frozen=True, order=True)
class Site:
    index: int
    kind: str
    oxygen: int = -1


def identify(original, benzoyl: bool):
    mol = prepare_amino_acid(original)
    # Explicit bracket hydrogens must not follow a mapped nucleophile into a product.
    mol = Chem.Mol(mol)
    acids, oxo, amines, phenols = [], [], [], []
    accounted = set()
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() or atom.GetAtomicNum() not in {6, 7, 8, 16, 9, 17, 35, 53}:
            raise OutsideScope("仅支持中性有机物或一个分子内铵与羧酸根配对。")
        if atom.GetAtomicNum() != 6 and any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
            raise OutsideScope("不支持杂原子相连的官能团。")
    for carbon, oxygen in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[OX1]")):
        c = mol.GetAtomWithIdx(carbon)
        carbons = sum(n.GetAtomicNum() == 6 for n in c.GetNeighbors())
        oh = [n.GetIdx() for n in c.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetTotalNumHs() == 1]
        accounted.add(oxygen)
        if carbons == 1 and len(oh) == 1:
            acids.append(Site(carbon, "carboxyl", oh[0]))
            accounted.add(oh[0])
        elif (carbons, c.GetTotalNumHs()) in {(1, 1), (2, 0)}:
            oxo.append(Site(carbon, "aldehyde" if carbons == 1 else "ketone", oxygen))
        else:
            raise OutsideScope("不支持酯、酰胺或缺少碳骨架的羰基。")
    alcohols = sulfurs = 0
    for atom in mol.GetAtoms():
        i, z = atom.GetIdx(), atom.GetAtomicNum()
        if i in accounted or z not in (7, 8, 16):
            continue
        saturated = all(n.GetHybridization() == Chem.HybridizationType.SP3 for n in atom.GetNeighbors())
        if z == 16:
            if not saturated or atom.GetDegree() != 2 or atom.GetTotalValence() != 2:
                raise OutsideScope("含硫基团仅支持二烷基硫醚。")
            sulfurs += 1
            continue
        if z == 7:
            if (not saturated or atom.GetDegree() not in (1, 2) or atom.GetTotalValence() != 3
                    or atom.GetIsAromatic()):
                raise OutsideScope("氮仅支持饱和碳相连的游离伯仲胺。")
            amines.append(Site(i, "primary_amine" if atom.GetDegree() == 1 else "secondary_amine"))
        elif atom.GetTotalNumHs() == 1:
            if atom.GetNeighbors()[0].GetIsAromatic():
                phenols.append(Site(i, "phenol"))
            elif saturated:
                alcohols += 1
            else:
                raise OutsideScope("不支持烯醇。")
        elif atom.GetDegree() != 2:
            raise OutsideScope("存在未核验的氧环境。")
        if atom.GetNumExplicitHs():
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
    Chem.SanitizeMol(mol)
    if len(acids) > 3 or sulfurs > 1 or alcohols + len(phenols) > 3:
        raise OutsideScope("超出羧基、硫醚或羟基数量限制。")
    if benzoyl:
        if oxo:
            raise OutsideScope("含醛酮时暂不预测苯甲酰化。")
        sites = amines + phenols
        if not sites:
            raise OutsideScope("苯甲酰氯需要游离伯仲胺或酚羟基。")
    else:
        if not acids or len(oxo) > 1 or len(amines) > 1 or (amines and oxo):
            raise OutsideScope("需要羧基，最多共存一个醛酮或一个游离伯仲胺。")
        sites = acids + oxo
    if len(sites) > 3:
        raise OutsideScope("本版每个底物最多枚举三个可反应位点，未截取部分产物。")
    return mol, sorted(sites)
