"""Independent scope and graph checks for ADR-0022. No lookup by compound name."""
from dataclasses import dataclass

from rdkit import Chem

from derivms.chemistry.structure_parser import parse_smiles
from derivms.reactions.reaction_registry import ReactionRule


class OutsideScope(ValueError):
    """Chemically valid input outside the supported single-site inference domain."""


@dataclass(frozen=True)
class Candidate:
    group: str
    site: int
    expected: str

    def metadata(self) -> dict:
        return {
            "status": "官能团推断，非实测",
            "evidence_level": "C",
            "inferred_group": self.group,
            "conditions": {"scope": "仅推断单步净反应，未验证底物适用条件"},
            "reported_mrm": "无该底物的已核验通道",
            "limitations": [
                "C 级候选。文献仅支持此类反应，未逐底物核验。",
                "保留已指定的底物构型，不推断新生 E/Z、反应选择性、转化率或离子响应。",
            ],
        }


def _expected(mol, oxygen: int, tail: str) -> str:
    # Edit the input graph independently of reaction SMARTS. Retaining the
    # bond order gives C(=O)-NH-NH-Ar for acids and C=N-O-CH2-Ar for oximes.
    fragment = parse_smiles(tail)
    edited = Chem.RWMol(Chem.CombineMols(mol, fragment))
    edited.ReplaceAtom(oxygen, Chem.Atom(7))
    edited.AddBond(oxygen, mol.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(edited)
    Chem.AssignStereochemistry(edited, cleanIt=True, force=True)
    return Chem.MolToSmiles(edited, isomericSmiles=True)


def infer(mol, rule: ReactionRule) -> Candidate:
    rule.check_scope()
    carbonyls = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[OX1]"))
    if len(carbonyls) > 1:
        raise OutsideScope("存在多个羰基或竞争位点，暂不推断多位点产物。")
    if not carbonyls:
        raise OutsideScope("未识别到该试剂所需的羰基结构。")
    if any(a.GetFormalCharge() or a.GetAtomicNum() not in {6, 8, 9, 17, 35, 53}
           for a in mol.GetAtoms()):
        raise OutsideScope("含局部电荷或范围外元素，仅推断中性 C/H/O 和碳连卤素骨架。")
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 and any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
            raise OutsideScope("不推断过氧键或非碳连卤素。")
    site, carbonyl_o = carbonyls[0]
    carbon = mol.GetAtomWithIdx(site)
    neighbors = carbon.GetNeighbors()
    carbon_count = sum(a.GetAtomicNum() == 6 for a in neighbors)
    oh = [a.GetIdx() for a in neighbors if a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1]
    hydroxyls = sum(a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1 for a in mol.GetAtoms())
    if hydroxyls - len(oh) > 1:
        raise OutsideScope("存在多个附加羟基，超出当前推断范围。")
    if rule.generalization == "monoacid_v1":
        if carbon_count != 1 or len(oh) != 1:
            raise OutsideScope("需要连接碳骨架的游离羧基，不能把酯、醛或酮当作羧酸。")
        return Candidate("carboxyl", site, _expected(mol, oh[0], "Nc1cccc([N+](=O)[O-])c1"))
    if rule.generalization == "monocarbonyl_v1":
        if (carbon_count, carbon.GetTotalNumHs()) not in {(1, 1), (2, 0)}:
            raise OutsideScope("PFBHA 需要醛基或酮基，羧酸和酯不适用。")
        group = "aldehyde" if carbon_count == 1 else "ketone"
        return Candidate(group, site, _expected(mol, carbonyl_o, "OCc1c(F)c(F)c(F)c(F)c1F"))
    raise ValueError("未配置可用的官能团范围。")
