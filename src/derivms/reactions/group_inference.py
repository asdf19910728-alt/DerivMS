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
    amino: bool = False

    def metadata(self) -> dict:
        evidence = {}
        if self.amino:
            doi = "10.1016/j.chroma.2026.467105"
            evidence = {"doi": [doi], "source_urls": [f"https://doi.org/{doi}"]}
        return {
            **evidence,
            "status": "官能团推断，非实测",
            "evidence_level": "C",
            "inferred_group": self.group,
            "conditions": {"scope": "仅推断单步净反应，未验证底物适用条件"},
            "reported_mrm": "无该底物的已核验通道",
            "limitations": [
                *(["仅推断羧基酰肼化，保留氨基。两性离子按中性形式计算，未排除胺参与的副反应。"]
                  if self.amino else []),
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


def prepare_amino_acid(mol, *, tertiary=False, guanidinium=False):
    """Transfer one proton only for an intramolecular ammonium/carboxylate pair."""
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if not charged:
        # A bracketed [OH] has the same connectivity as an implicit acid OH.
        for _, _, idx in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OH]")):
            if mol.GetAtomWithIdx(idx).GetNumExplicitHs():
                mol = Chem.Mol(mol)
                oxygen = mol.GetAtomWithIdx(idx)
                oxygen.SetNumExplicitHs(0)
                oxygen.SetNoImplicit(False)
                Chem.SanitizeMol(mol)
        return mol
    donors = ["[N+;X4;H2,H3]"]
    if tertiary:
        donors.append("[N+;X4;H1]([C;X4])([C;X4])[C;X4]")
    if guanidinium:
        donors.append("[NH2+;D1]=[CX3]([NX3])[NX3]")
    if (len(charged) != 2 or len(Chem.GetMolFrags(mol)) != 1
            or not mol.HasSubstructMatch(Chem.MolFromSmarts("[C;X3](=O)[O-;X1]"))
            or not any(mol.HasSubstructMatch(Chem.MolFromSmarts(s)) for s in donors)):
        raise OutsideScope("仅支持同一分子内一个适用的含氮阳离子与一个羧酸根配对；不转换永久电荷。")
    neutral = Chem.Mol(mol)
    for atom in charged:
        target = neutral.GetAtomWithIdx(atom.GetIdx())
        # Implicit H avoids carrying a mapped OH proton to the EDC urea oxygen.
        target.SetNumExplicitHs(0)
        target.SetFormalCharge(0)
        target.SetNoImplicit(False)
    Chem.SanitizeMol(neutral)
    for atom in charged:
        if neutral.GetAtomWithIdx(atom.GetIdx()).GetTotalNumHs() != atom.GetTotalNumHs() - atom.GetFormalCharge():
            raise OutsideScope("铵与羧酸根之间的质子转移校验失败。")
    return neutral


def _check_amino(mol) -> None:
    atoms = list(mol.GetAtoms())
    if (any(a.GetFormalCharge() or a.GetAtomicNum() not in {6, 7, 8, 16} for a in atoms)
            or sum(a.GetAtomicNum() == 8 for a in atoms) != 2):
        raise OutsideScope("氨基酸限单羧基，附加羟基等其他官能团待核验。")
    nitrogens = [a for a in atoms if a.GetAtomicNum() == 7]
    sulfurs = [a for a in atoms if a.GetAtomicNum() == 16]
    if len(nitrogens) != 1 or len(sulfurs) > 1:
        raise OutsideScope("仅支持一个游离伯胺或仲胺，可带一个硫醚。")
    for atom in nitrogens + sulfurs:
        if (atom.GetIsAromatic() or atom.GetTotalValence() != (3 if atom.GetAtomicNum() == 7 else 2)
                or atom.GetDegree() not in ((1, 2) if atom.GetAtomicNum() == 7 else (2,))
                or any(n.GetAtomicNum() != 6 or n.GetHybridization() != Chem.HybridizationType.SP3
                       for n in atom.GetNeighbors())):
            raise OutsideScope("仅支持与饱和碳相连的伯胺、仲胺和二烷基硫醚。")


def infer(mol, rule: ReactionRule) -> Candidate:
    rule.check_scope()
    carbonyls = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[OX1]"))
    if len(carbonyls) > 1:
        raise OutsideScope("存在多个羰基或竞争位点，暂不推断多位点产物。")
    if not carbonyls:
        raise OutsideScope("未识别到该试剂所需的羰基结构。")
    amino = rule.generalization == "monoacid_v2" and any(a.GetAtomicNum() == 7 for a in mol.GetAtoms())
    if amino:
        _check_amino(mol)
    elif any(a.GetFormalCharge() or a.GetAtomicNum() not in {6, 8, 9, 17, 35, 53}
           for a in mol.GetAtoms()):
        if rule.generalization == "monoacid_v2":
            raise OutsideScope("超出单羧酸范围。含氮底物仅支持简单伯胺或仲胺氨基酸。")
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
    if rule.generalization in {"monoacid_v1", "monoacid_v2"}:
        if carbon_count != 1 or len(oh) != 1:
            raise OutsideScope("需要连接碳骨架的游离羧基，不能把酯、醛或酮当作羧酸。")
        return Candidate("carboxyl", site, _expected(mol, oh[0], "Nc1cccc([N+](=O)[O-])c1"), amino)
    if rule.generalization == "monocarbonyl_v1":
        if (carbon_count, carbon.GetTotalNumHs()) not in {(1, 1), (2, 0)}:
            raise OutsideScope("PFBHA 需要醛基或酮基，羧酸和酯不适用。")
        group = "aldehyde" if carbon_count == 1 else "ketone"
        return Candidate(group, site, _expected(mol, carbonyl_o, "OCc1c(F)c(F)c(F)c(F)c1F"))
    raise ValueError("未配置可用的官能团范围。")
