"""Bounded functional-group scope on the original heavy-atom order (ADR-0024)."""
from dataclasses import dataclass

from rdkit import Chem

from derivms.reactions import selective_sites
from derivms.reactions.acetyl_scope import flavone_oxygens, linked_sugars
from derivms.reactions.group_inference import OutsideScope, prepare_amino_acid


@dataclass(frozen=True, order=True)
class Site:
    index: int
    kind: str
    oxygen: int = -1
    partner: int = -1


def nucleoside_base(mol):
    """Only the aromatic system bonded to a ribose-like N-glycoside."""
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts(
        "[n;r5,r6]-[CH;R1]1[O;R1][CH;R1]([CH2][OH])[CH;R1]([OH])[CH;R1]1[OH]"))
    if len(matches) != 1:
        return set()
    base = set()
    queue = [matches[0][0]]
    while queue:
        idx = queue.pop()
        if idx not in base:
            base.add(idx)
            queue.extend(b.GetOtherAtomIdx(idx) for b in mol.GetAtomWithIdx(idx).GetBonds()
                         if b.GetIsAromatic())
    extra = set(range(mol.GetNumAtoms())) - base - set(matches[0])
    if any(mol.GetAtomWithIdx(i).GetDegree() != 1
           or mol.GetAtomWithIdx(i).GetAtomicNum() not in (7, 8) for i in extra):
        return set()
    return base


def _alditol_or_cyclitol(mol, count):
    """One OH per carbon, no other atoms or branches."""
    if not 4 <= count <= 6 or mol.GetNumAtoms() != 2 * count:
        return False
    chain = "[CH2]([OH])" + "[CH]([OH])" * (count - 2) + "[CH2][OH]"
    ring = "[CH]1([OH])" + "[CH]([OH])" * 4 + "[CH]1[OH]"
    return mol.HasSubstructMatch(Chem.MolFromSmarts(chain)) or (
        count == 6 and mol.HasSubstructMatch(Chem.MolFromSmarts(ring)))


def identify(original, profile: str):
    # Permitted counterions must already have been isolated by ReactionEngine.
    if len(Chem.GetMolFrags(original)) != 1:
        raise OutsideScope("位点识别只接受单片段，不能合并不相连的反应基团。")
    if original.HasSubstructMatch(Chem.MolFromSmarts("[$([N+;X4]([#6])([#6])[#6]),$([n+;X3])]-[O-]")):
        raise OutsideScope("含胺或芳杂环 N-氧化物，保留局部电荷，暂不推断还原或竞争标记。")
    if profile == "chloroacetaldehyde_v1":
        n6, n1 = selective_sites.adenine_pair(original)
        return original, [Site(n6, "adenine_bridge", partner=n1)]
    if profile == "acetyl_v1" and Chem.GetFormalCharge(original) == 1:
        if selective_sites.quaternary_alcohol(original) is None:
            raise OutsideScope("仅处理限定季铵伯醇。")
        alcohol = Chem.Mol(original)
        oxygen = next(a for a in alcohol.GetAtoms() if a.GetAtomicNum() == 8)
        oxygen.SetNumExplicitHs(0)
        oxygen.SetNoImplicit(False)
        Chem.SanitizeMol(alcohol)
        return alcohol, [Site(oxygen.GetIdx(), "alcohol")]
    if profile == "xanthydrol_v1":
        indices, kind = selective_sites.terminal_amides(original)
        prepared = Chem.Mol(original)
        for idx in indices:
            prepared.GetAtomWithIdx(idx).SetNumExplicitHs(0)
            prepared.GetAtomWithIdx(idx).SetNoImplicit(False)
        Chem.SanitizeMol(prepared)
        return prepared, [Site(i, kind) for i in sorted(indices)]
    if profile == "butanol_v1":
        return original, [Site(selective_sites.betaine_oxygen(original), "carboxylate")]
    benzoyl = profile == "benzoyl_v1"
    iam = profile == "iodoacetamide_v1"
    thiols = []
    unified = profile == "unified_v1"
    methoxy = profile == "methoxy_v1"
    dnph = profile in {"dnph_v1", "methoxy_v1"}
    dansyl = profile == "dansyl_v1"
    extended = profile in {"aqc_v1", "dansyl_no_v1", "fmoc_v1", "acetyl_v1"}
    if unified and original.HasSubstructMatch(Chem.MolFromSmarts("[#15]-O-[#15]")):
        raise OutsideScope("含磷酸酐 P-O-P，3NPH 反应位置和水解尚未核验，不能按磷酸单酯预测。")
    mol = prepare_amino_acid(original, tertiary=extended or unified, guanidinium=extended)
    # Explicit bracket hydrogens must not follow a mapped nucleophile into a product.
    mol = Chem.Mol(mol)
    amine_scope = extended
    acids, oxo, amines, phenols = [], [], [], []
    accounted = set()
    guanidines = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[NX2])([NX3])[NX3]"))
    if amine_scope or (unified and len(guanidines) == 1):
        # These nitrogen atoms are not free amine sites. The separate
        # heteroatom/charge guard below still applies to the entire molecule.
        for match in guanidines:
            accounted.update(match[1:])
    phosphates = []
    if unified or profile == "methoxy_v1":
        # Figure 1C, Meng et al. One replacement per phosphorus. The two
        # non-ester OH groups are equivalent in this neutral representation.
        pattern = Chem.MolFromSmarts("[PX4](=[OX1])([OH1])([OH1])[OX2][#6]")
        for center, ox, first, second, bridge, _ in mol.GetSubstructMatches(pattern):
            phosphates.append(Site(center, "phosphate_monoester", first))
            accounted.update([center, ox, first, second, bridge])
            for idx in (first, second):
                oxygen = mol.GetAtomWithIdx(idx)
                oxygen.SetNumExplicitHs(0)
                oxygen.SetNoImplicit(False)
        Chem.SanitizeMol(mol)
    base = nucleoside_base(mol) if profile == "acetyl_v1" else set()
    if (phosphates and unified) or base:
        # Exocyclic amino and lactam groups are not free amines or ketones.
        for pattern in ("[c;r6]~[NH2]", "[c;r6]=[OX1]"):
            for carbon, terminal in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)):
                if base and carbon not in base:
                    continue
                if any(n.GetAtomicNum() == 7 and n.GetIsAromatic()
                       for n in mol.GetAtomWithIdx(carbon).GetNeighbors()):
                    accounted.add(terminal)
    if profile == "acetyl_v1":
        accounted.update(flavone_oxygens(mol))
    for atom in mol.GetAtoms():
        if atom.GetIdx() in accounted and not atom.GetFormalCharge():
            continue
        if atom.GetAtomicNum() == 15:
            if unified or methoxy:
                raise OutsideScope("该试剂的含磷底物仅限中性磷酸单酯，不处理二酯、磷酸酐或游离磷酸。")
            raise OutsideScope("该试剂暂不处理含磷底物。")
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
        elif unified and carbons == 1 and any(
                n.GetAtomicNum() == 8 and n.GetDegree() == 2 and not n.IsInRing()
                and n.GetIdx() not in accounted and any(
                    a.GetHybridization() == Chem.HybridizationType.SP3 and a.GetAtomicNum() == 6
                    for a in n.GetNeighbors()) for n in c.GetNeighbors()):
            # Coexisting ester, not a free acid or ketone.
            continue
        elif amine_scope and sum(n.GetAtomicNum() == 7 for n in c.GetNeighbors()) == 2:
            accounted.update(n.GetIdx() for n in c.GetNeighbors() if n.GetAtomicNum() == 7)
        elif (unified or amine_scope or iam or methoxy or benzoyl) and carbons == 1 and any(n.GetAtomicNum() == 7 for n in c.GetNeighbors()):
            # A carboxamide is neither an oxo target nor a free amine.
            ns = [n for n in c.GetNeighbors() if n.GetAtomicNum() == 7]
            if any(n.GetIsAromatic() or n.GetTotalValence() != 3 for n in ns):
                raise OutsideScope("不支持该酰胺结构。")
            accounted.update(n.GetIdx() for n in ns)
        elif (dnph or unified) and c.GetTotalNumHs() == 2:
            oxo.append(Site(carbon, "aldehyde", oxygen))
        elif (carbons, c.GetTotalNumHs()) in {(1, 1), (2, 0)}:
            oxo.append(Site(carbon, "aldehyde" if carbons == 1 else "ketone", oxygen))
        else:
            raise OutsideScope("存在该试剂尚未覆盖的羰基环境，如酯或不符合范围的酰胺。")
    alcohols = sulfurs = 0
    alcohol_sites = []
    acetyl = profile == "acetyl_v1"
    for atom in mol.GetAtoms():
        i, z = atom.GetIdx(), atom.GetAtomicNum()
        if i in accounted or z not in (7, 8, 16):
            continue
        saturated = all(n.GetHybridization() == Chem.HybridizationType.SP3 for n in atom.GetNeighbors())
        if z == 16:
            if iam and saturated and atom.GetDegree() == 1 and atom.GetTotalNumHs() == 1:
                thiols.append(Site(i, "thiol"))
                atom.SetNumExplicitHs(0)
                atom.SetNoImplicit(False)
                continue
            if unified and saturated and atom.GetDegree() == 1 and atom.GetTotalNumHs() == 1:
                sulfurs += 1
                continue
            if not saturated or atom.GetDegree() != 2 or atom.GetTotalValence() != 2:
                raise OutsideScope("该试剂暂不支持此含硫基团。")
            sulfurs += 1
            continue
        if z == 7:
            if (amine_scope or (unified and acids)) and saturated and atom.GetDegree() == 3 and atom.GetTotalValence() == 3:
                continue
            if methoxy and atom.GetIsAromatic() and atom.GetDegree() == 2 and not atom.GetTotalNumHs():
                continue
            if (unified or amine_scope or benzoyl) and atom.GetIsAromatic():
                continue
            if ((acetyl or profile == "benzoyl_v1") and atom.GetDegree() == 1 and atom.GetTotalNumHs() == 2
                    and atom.GetNeighbors()[0].GetIsAromatic()
                    and any(all(mol.GetAtomWithIdx(j).GetAtomicNum() == 6 and mol.GetAtomWithIdx(j).GetIsAromatic()
                                for j in ring)
                            and len(ring) == 6 and atom.GetNeighbors()[0].GetIdx() in ring
                            for ring in mol.GetRingInfo().AtomRings())):
                amines.append(Site(i, "aromatic_amine"))
            elif (not saturated or atom.GetDegree() not in (1, 2) or atom.GetTotalValence() != 3
                    or atom.GetIsAromatic()):
                raise OutsideScope("氮仅支持饱和碳相连的游离伯仲胺。")
            else:
                amines.append(Site(i, "primary_amine" if atom.GetDegree() == 1 else "secondary_amine"))
        elif atom.GetTotalNumHs() == 1:
            if atom.GetNeighbors()[0].GetIsAromatic():
                phenols.append(Site(i, "phenol"))
            elif saturated:
                alcohols += 1
                alcohol_sites.append(Site(i, "alcohol"))
            else:
                raise OutsideScope("不支持烯醇。")
        elif atom.GetDegree() != 2:
            raise OutsideScope("存在未核验的氧环境。")
        if atom.GetNumExplicitHs():
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
    Chem.SanitizeMol(mol)
    if benzoyl and _alditol_or_cyclitol(mol, alcohols):
        return mol, sorted(alcohol_sites)
    full_sugar = acetyl and 7 <= alcohols <= 8 and linked_sugars(mol, alcohols)
    limit = 8 if profile == "methoxy_v1" or full_sugar else 6 if unified or acetyl else 3
    if len(acids) > 3 or sulfurs > 1 or alcohols + len(phenols) > limit:
        raise OutsideScope("超出羧基、硫醚或羟基数量限制。")
    if unified or profile == "methoxy_v1":
        from derivms.reactions.reducing_sugar import open_reducing_end
        opening = open_reducing_end(mol, methoxy=profile == "methoxy_v1")
        if opening:
            _, center, oxygen = opening
            kind = "aldehyde" if mol.GetAtomWithIdx(center).GetTotalNumHs() else "ketone"
            oxo.append(Site(center, kind, oxygen))
    if unified:
        if guanidines and (not acids or amines or oxo or phosphates):
            raise OutsideScope("含胍基时 3NPH 只支持无其他游离胺、醛酮及磷酸的羧酸。")
        if len(amines) > 2 or (amines and oxo):
            raise OutsideScope("暂不推断多于两个胺或同时含游离胺与醛酮的底物。")
        sites = acids + oxo + phosphates
        if not sites:
            raise OutsideScope("3NPH 需要游离羧基、醛酮或中性磷酸单酯。")
    elif iam:
        if not thiols or oxo:
            raise OutsideScope("IAM 需要饱和碳上的游离巯基，硫醚不作靶点，暂不处理共存醛酮。")
        sites = thiols
    elif dnph:
        if not oxo or amines:
            raise OutsideScope("该试剂需要醛酮，暂不处理共存游离胺。")
        sites = oxo
    elif acetyl:
        if base and (amines or phenols or len(alcohol_sites) != 3):
            raise OutsideScope("核苷仅枚举三个核糖羟基。")
        sites = amines + phenols + alcohol_sites
        if not sites or oxo:
            raise OutsideScope("乙酸酐需要游离醇、酚或适用的胺，暂不处理共存醛酮。")
    elif profile == "aqc_v1":
        if not amines or oxo:
            raise OutsideScope("AQC 需要游离脂肪伯仲胺，暂不处理共存醛酮。")
        sites = amines
    elif profile == "fmoc_v1":
        if not amines or (oxo and (len(amines) != 1 or len(oxo) != 1 or oxo[0].kind != "ketone")):
            raise OutsideScope("FMOC-Cl 需要脂肪伯仲胺。共存醛酮时仅支持一个游离胺和一个酮。")
        sites = amines
    elif dansyl:
        if not phenols or amines or oxo or acids:
            raise OutsideScope("本版丹磺酰氯限酚羟基，不处理共存胺、醛酮或羧基。")
        sites = phenols
    elif profile in {"benzoyl_v1", "dansyl_no_v1"}:
        if oxo:
            raise OutsideScope("含醛酮时暂不预测该试剂。")
        sites = amines + phenols
        if not sites:
            raise OutsideScope("该试剂需要游离伯仲胺或酚羟基。")
    elif profile == "acid_sites_v1":
        if not acids or len(oxo) > 1 or len(amines) > 1 or (amines and oxo):
            raise OutsideScope("需要羧基，最多共存一个醛酮或一个游离伯仲胺。")
        sites = acids + oxo
    else:
        raise OutsideScope("未登记反应范围。")
    if acetyl and len(sites) > 6 and not full_sugar:
        raise OutsideScope("乙酸酐单步最多六个位点，未截取部分产物。")
    if not acetyl and len(sites) > 3:
        raise OutsideScope("本版每个底物最多枚举三个可反应位点，未截取部分产物。")
    return mol, sorted(sites)
