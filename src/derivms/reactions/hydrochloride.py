"""Opt-in formal free-base balance for a single amine hydrochloride (ADR-0029)."""
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt

from derivms.reactions.group_inference import OutsideScope


SUPPORTED = frozenset({"aqc", "dansyl_no", "fmoc", "acetic_anhydride"})


@dataclass(frozen=True)
class FreeBase:
    mol: Chem.Mol
    indices: tuple[int, ...]
    equivalents: int
    salt_mass: float

    def annotate(self, rows):
        for row in rows:
            row["site_indices"] = [self.indices[i] for i in row["site_indices"]]
            row["site_alternatives"] = [[self.indices[i] for i in group] for group in row["site_alternatives"]]
            row["free_base_smiles"] = Chem.MolToSmiles(self.mol)
            row["hcl_equivalents"] = self.equivalents
            row["free_base_mass_delta"] = row["mass_delta"]
            row["mass_delta"] = row["exact_mass"] - self.salt_mass
            row["byproducts"].extend(["Cl"] * self.equivalents)
            row["evidence_note"] = (f"盐酸盐按游离胺推断，{self.equivalents} 当量 HCl 只作形式平衡。"
                                    + row["evidence_note"])
            row["status"] = "盐酸盐按游离胺推断，非实测"


def prepare_hydrochloride(mol, composition):
    """Caller has excluded net charge, radicals and isotopes."""
    parts = Chem.GetMolFrags(mol)
    chlorides = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 17
                 and a.GetFormalCharge() == -1 and not a.GetDegree() and not a.GetTotalNumHs()}
    other = [part for part in parts if part[0] not in chlorides]
    if len(other) != 1 or not 1 <= len(chlorides) <= 4:
        raise OutsideScope("仅支持一个有机片段与一至四个氯离子的胺盐酸盐。")
    edited = Chem.RWMol(mol)
    count = 0
    for i in other[0]:
        a = edited.GetAtomWithIdx(i)
        if a.GetFormalCharge() == 0:
            continue
        if (a.GetAtomicNum() != 7 or a.GetFormalCharge() != 1 or a.GetDegree() not in (1, 2)
                or a.GetTotalNumHs() != 4 - a.GetDegree()
                or any(n.GetAtomicNum() != 6 or n.GetHybridization() != Chem.HybridizationType.SP3
                       for n in a.GetNeighbors())):
            raise OutsideScope("仅支持与饱和碳相连的伯仲铵，不能转换永久电荷或其他带电位点。")
        a.SetFormalCharge(0)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(False)
        count += 1
    if count != len(chlorides):
        raise OutsideScope("铵与氯离子当量不符。")
    for i in sorted(chlorides, reverse=True):
        edited.RemoveAtom(i)
    base = edited.GetMol()
    Chem.SanitizeMol(base)
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)
    hcl = Chem.MolFromSmiles("Cl")
    mass = CalcExactMolWt(mol)
    if (composition([mol]) != composition([base] + [hcl] * count)
            or abs(mass - CalcExactMolWt(base) - count * CalcExactMolWt(hcl)) > 1e-6):
        raise ValueError("盐酸盐形式平衡校验失败。")
    return FreeBase(base, tuple(sorted(other[0])), count, mass)
