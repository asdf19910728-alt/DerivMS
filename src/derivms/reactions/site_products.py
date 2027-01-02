"""One-pot substitution subsets. A graph edit and mapped reaction must agree at each site."""
from itertools import combinations

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from derivms.chemistry.adduct_calculator import calculate_adducts
from derivms.chemistry.exact_mass import calculate_mass
from derivms.chemistry.structure_parser import parse_smiles
from derivms.chemistry.structure_validator import inspect_structure
from derivms.reactions.selective_sites import etheno_bridge
from derivms.reactions.acetyl_scope import flavone_oxygens
from derivms.reactions.group_inference import OutsideScope
from derivms.reactions.reducing_sugar import n_acetylhexosamine, open_reducing_end
from derivms.reactions.site_scope import Site, identify, nucleoside_base


def _edit(mol, site: Site, profile):
    # Retain all existing indices, including the replaced oxygen. Newly added atoms
    # can never become candidate sites in this step.
    if profile == "chloroacetaldehyde_v1":
        return etheno_bridge(mol, site.index, site.partner)
    attach = site.oxygen < 0
    fragments = {
        "aqc_v1": "C(=O)Nc1ccc2ncccc2c1",
        "iodoacetamide_v1": "CC(N)=O",
        "xanthydrol_v1": "C1c2ccccc2Oc2ccccc21",
        "butanol_v1": "CCCC",
        "acetyl_v1": "C(=O)C",
        "unified_v1": "Nc1cccc([N+](=O)[O-])c1",
        "acid_sites_v1": "Nc1cccc([N+](=O)[O-])c1",
        "fmoc_v1": "C(=O)OCC1c2ccccc2-c2ccccc21",
        "methoxy_v1": "OC",
        "benzoyl_v1": "C(=O)c1ccccc1",
        "dansyl_no_v1": "S(=O)(=O)c1cccc2c(N(C)C)cccc12",
        "dansyl_v1": "S(=O)(=O)c1cccc2c(N(C)C)cccc12",
        "dnph_v1": "Nc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1",
    }
    if profile not in fragments:
        raise ValueError("未登记位点编辑片段。")
    tail = parse_smiles(fragments[profile])
    edited = Chem.RWMol(Chem.CombineMols(mol, tail))
    if profile == "butanol_v1":
        edited.ReplaceAtom(site.index, Chem.Atom(8))
    if not attach:
        edited.ReplaceAtom(site.oxygen, Chem.Atom(7))
    edited.AddBond(site.index if attach else site.oxygen, mol.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(edited)
    Chem.AssignStereochemistry(edited, cleanIt=True, force=True)
    return edited.GetMol()


def _verify(mol, site, template, expected):
    reaction = rdChemReactions.ReactionFromSmarts(template.reaction_smarts)
    if reaction is None or reaction.Validate()[1]:
        raise ValueError("多位点映射模板无效。")
    copy = Chem.Mol(mol)
    matches = mol.GetSubstructMatches(reaction.GetReactantTemplate(0), uniquify=False, maxMatches=1001)
    if len(matches) > 1000:
        raise ValueError("位点映射数量超限，未返回部分结果。")
    centers = {m[0] for m in matches}
    if site.index not in centers:
        raise ValueError("模板未命中指定原子。")
    for idx in centers - {site.index}:
        copy.GetAtomWithIdx(idx).SetBoolProp("_protected", True)
    if site.kind == "phosphate_monoester":
        # Only the designated one of the two equivalent P–OH atoms leaves.
        for atom in copy.GetAtomWithIdx(site.index).GetNeighbors():
            if atom.GetTotalNumHs() == 1 and atom.GetIdx() != site.oxygen:
                atom.SetBoolProp("_protected", True)
    inputs = [copy, *map(parse_smiles, template.reagent_smiles)]
    # RDKit caps raw template matches before filtering protected atoms.
    # Include spectator matches, but still reject >2 actual outcomes below.
    outcomes = reaction.RunReactants(tuple(inputs), maxProducts=max(3, len(matches)))
    if not outcomes or len(outcomes) > 2:
        raise ValueError("指定位置映射数量异常。")
    byproducts = sorted(Chem.MolToSmiles(parse_smiles(s)) for s in template.byproduct_smiles)
    for products in outcomes:
        for product in products:
            Chem.SanitizeMol(product)
            Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        center = products[0].GetAtomWithIdx(0)
        if (not center.HasProp("react_atom_idx") or center.GetIntProp("react_atom_idx") != site.index
                or not center.HasProp("react_idx") or center.GetIntProp("react_idx") != 0
                or Chem.MolToSmiles(products[0]) != Chem.MolToSmiles(expected)
                or sorted(Chem.MolToSmiles(m) for m in products[1:]) != byproducts):
            raise ValueError("映射位点、产物或副产物与独立图编辑不一致。")
    return inputs[1:], list(map(parse_smiles, byproducts))


def _category_evidence(mol, rule, sites, subset):
    if rule.generalization == "benzoyl_v1" and subset[0].kind == "alcohol":
        source = "10.1016/j.jchromb.2007.04.044"
        if source not in rule.doi:
            raise ValueError("缺少糖醇苯甲酰化来源。")
        return {"priority": "未排序候选", "evidence_doi": source,
                "evidence_note": "限定糖醇仅给全 O-苯甲酰化假设，文献支持类别，未确认取代数或产率。"}
    if rule.generalization == "benzoyl_v1" and any(s.kind == "aromatic_amine" for s in subset):
        source = "10.1246/nikkashi.1979.631"
        if source not in rule.doi:
            raise ValueError("缺少芳香伯胺苯甲酰化来源。")
        return {"priority": "未排序候选", "evidence_doi": source,
                "evidence_note": "芳香伯胺每个氮仅标记一次，未排除进一步酰化或水解。"}
    if rule.generalization == "acetyl_v1":
        note = "无水乙酰化假设，未实测。"
        if any(s.kind == "alcohol" for s in subset):
            note += "含醇羟基标记，不适用于文献中的碱性水相条件。"
        source = rule.doi[0]
        if len(sites) > 6:
            source = "10.1007/s10529-010-0468-5"
            note += "双糖只给全 O-乙酰化假设，不枚举部分标记。依据为酶辅助合成，未验证检测条件。"
        if flavone_oxygens(mol):
            source = "10.3390/molecules15074722"
            note += "黄酮类按槲皮素外推，3 位烯醇羟基按芳香羟基处理，部分标记异构体及选择性未逐一验证。"
        if source not in rule.doi:
            raise ValueError("缺少对应乙酰化来源。")
        if nucleoside_base(mol):
            note += "核苷仅枚举糖羟基，未排除碱基 N-酰化竞争。"
        return {"priority": "未排序候选", "evidence_note": note, "evidence_doi": source}
    info = {"priority": "未排序候选", "evidence_note": "仅有反应类别依据，未验证该结构的相对丰度。",
            "evidence_doi": rule.doi[0]}
    if rule.generalization == "unified_v1":
        info["evidence_note"] = "Meng 等图 1，按官能团外推，未验证该底物的产物比例。"
        if (len(sites) in {2, 3} and all(s.kind == "carboxyl" for s in sites)
                and all(a.GetAtomicNum() in {6, 8} and not a.GetIsAromatic() for a in mol.GetAtoms())):
            info.update(priority="文献条件优先候选" if len(subset) == len(sites) else "部分标记候选",
                        evidence_note="该研究条件下二、三羧酸以完全标记为主。仅作类别提示，不代表本底物实测比例。")
    if rule.generalization == "fmoc_v1" and mol.HasSubstructMatch(Chem.MolFromSmarts("[#6][CX3](=O)[#6]")):
        info["evidence_note"] = "胺酮按胺类别外推，仅标记游离胺，未排除缩合或其他竞争反应。"
    if rule.generalization == "benzoyl_v1":
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[n]")) and any(
                s.kind in {"primary_amine", "secondary_amine"} for s in subset):
            source = "10.1016/j.talanta.2009.02.001"
            if source not in rule.doi:
                raise ValueError("缺少含杂环氮生物胺苯甲酰化来源。")
            info.update(evidence_doi=source, evidence_note="按组胺及色胺类别外推，环氮不作靶点，未排除竞争标记。")
        if mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)N")):
            info["evidence_note"] += "酰胺氮不作游离胺标记。"
    if rule.generalization == "methoxy_v1" and any(a.GetAtomicNum() == 7 for a in mol.GetAtoms()):
        info["evidence_note"] = "仅推断醛酮肟化，酰胺与吡啶型环氮不作靶点，未核验选择性。"
        if n_acetylhexosamine(mol):
            source = "10.1021/acs.analchem.9b04582"
            if source not in rule.doi:
                raise ValueError("缺少 N-乙酰己糖胺甲氧肟化来源。")
            info.update(evidence_doi=source, evidence_note="N-乙酰己糖胺仅计算甲氧肟化，不含硅烷化，不推断异构体分离。")
    if rule.generalization == "methoxy_v1" and any(a.GetAtomicNum() == 15 for a in mol.GetAtoms()):
        info["evidence_note"] += "含磷底物为类别外推，保留磷酸单酯，不推断水解。"
    if rule.generalization == "iodoacetamide_v1":
        info["evidence_note"] = "IAM 仅标记游离巯基，未排除硫醚或胺等竞争。多位点为外推，不含后续 IPCF。"
    return info


def _evidence(mol, rule, sites, subset, smiles):
    info = _category_evidence(mol, rule, sites, subset)
    if (rule.generalization in {"benzoyl_v1", "dansyl_no_v1"}
            and not any(s.kind == "alcohol" for s in sites)
            and mol.HasSubstructMatch(Chem.MolFromSmarts("[CX4]-[OH]"))):
        info["evidence_note"] += "共存脂肪醇羟基未枚举，不排除竞争标记。"
    for ref in rule.substrates:
        if ("literature_mz" in ref and Chem.MolToSmiles(mol) == Chem.MolToSmiles(parse_smiles(ref["smiles"]))
                and smiles == Chem.MolToSmiles(parse_smiles(ref["product_reference"]))):
            if rule.generalization == "dansyl_no_v1":
                info["evidence_doi"] = "10.1021/acs.analchem.2c03461"
                if info["evidence_doi"] not in rule.doi:
                    raise ValueError("缺少双酚 A 对照文献。")
            note = ref["locator"]
            if rule.generalization in {"acetyl_v1", "benzoyl_v1"}:
                note += "。" + info["evidence_note"]
            info.update(priority="文献对照候选", evidence_note=note,
                        literature_ion=ref["ion"], literature_mz=ref["literature_mz"])
    return info


def enumerate_sites(original, rule, request, adducts, composition):
    rule.check_scope()
    mol, sites = identify(original, rule.generalization)
    if request.target_atom_indices:
        raise OutsideScope("组合枚举不接受手动指定位点。")

    def mass(m):
        return calculate_mass(Chem.MolToSmiles(m))["monoisotopic_mass"]

    opening = None
    if rule.generalization in {"unified_v1", "methoxy_v1"}:
        opening = open_reducing_end(mol, methoxy=rule.generalization == "methoxy_v1")
    result = {}
    initial_mass = mass(original)
    # Only the bounded disaccharide path may exceed six sites.
    full_only = ((rule.generalization == "acetyl_v1" and len(sites) > 6)
                 or (rule.generalization == "benzoyl_v1" and sites[0].kind == "alcohol"))
    maximum = 1 if rule.generalization == "xanthydrol_v1" else len(sites)
    for count in range(maximum if full_only else 1, maximum + 1):
        for subset in combinations(sites, count):
            opened = opening is not None and any(s.index == opening[1] for s in subset)
            inputs, waste, current = [original], [], opening[0] if opening and opened else mol
            for site in subset:
                template = rule
                if site.kind == "phosphate_monoester":
                    template = rule.phosphate
                elif site.kind in {"aldehyde", "ketone"} and rule.generalization in {"acid_sites_v1", "unified_v1"}:
                    template = rule.oxo
                if template is None:
                    raise ValueError("缺少位点反应模板。")
                expected = _edit(current, site, rule.generalization)
                reagent, side = _verify(current, site, template, expected)
                inputs.extend(reagent)
                waste.extend(side)
                current = expected
            outputs = [current, *waste]
            if (composition(inputs) != composition(outputs)
                    or abs(sum(map(mass, inputs)) - sum(map(mass, outputs))) > 1e-6):
                raise ValueError("组合元素、电荷或质量守恒校验失败。")
            smiles = Chem.MolToSmiles(current)
            indices = [s.index for s in subset]
            if smiles in result:
                result[smiles]["site_alternatives"].append(indices)
                continue
            if len(result) >= request.max_products:
                raise ValueError("组合产物超过请求上限，未返回部分结果。")
            info = inspect_structure(smiles)
            evidence = _evidence(mol, rule, sites, subset, smiles)
            if rule.generalization == "xanthydrol_v1":
                source = "10.1080/19440049.2011.645217" if subset[0].kind == "amide_n" else rule.doi[0]
                if source not in rule.doi:
                    raise ValueError("缺少伯酰胺衍生化来源。")
                evidence.update(evidence_doi=source, evidence_note="按脲或丙烯酰胺类别外推，只计算单取代候选。")
            if rule.generalization == "chloroacetaldehyde_v1":
                evidence["bridge_indices"] = [subset[0].partner, subset[0].index]
                evidence["evidence_note"] = "腺嘌呤 N1 与 N6 形成一个乙烯桥，磷酸链未标记，未排除水解。"
            fixed_alcohol = rule.generalization == "acetyl_v1" and Chem.GetFormalCharge(original) == 1
            if fixed_alcohol or rule.generalization == "butanol_v1":
                if info.formal_charge != 1:
                    raise ValueError("季铵产物必须为单阳离子。")
                ions = [dict(adduct="[M]+", charge=1, mz=info.exact_mass, status="固有阳离子，已含电子质量校正")]
                evidence["evidence_note"] = "保留季铵正电荷，仅报固有 [M]+，不再加减质子。"
                if fixed_alcohol:
                    if "10.1039/b515558d" not in rule.doi:
                        raise ValueError("缺少胆碱乙酰化来源。")
                    evidence["evidence_doi"] = "10.1039/b515558d"
                    evidence["evidence_note"] += "胆碱催化体系外推，未验证反应条件。"
            else:
                ions = calculate_adducts(smiles, snapshot=adducts)
            if not fixed_alcohol and any(a.GetFormalCharge() for a in original.GetAtoms()) and rule.generalization in {
                    "aqc_v1", "iodoacetamide_v1", "unified_v1", "fmoc_v1", "dansyl_no_v1", "acetyl_v1"}:
                evidence["evidence_note"] += "分子内离子对按形式质子转移计算，不代表实际溶液电荷。"
            if opened:
                evidence["evidence_note"] = "还原端开链假设，未验证环链平衡。 " + evidence.get("evidence_note", "")
            result[smiles] = dict(
                smiles=smiles, formula=info.formula, exact_mass=info.exact_mass,
                mass_delta=info.exact_mass - initial_mass, adducts=ions,
                rule_id=rule.id, rule_version=rule.version, evidence_level="C",
                site_indices=indices, site_alternatives=[indices.copy()], inferred_group="+".join(s.kind for s in subset),
                byproducts=[Chem.MolToSmiles(m) for m in waste], balance="核心净反应元素、电荷及精确质量守恒通过",
                conditions=rule.conditions, doi=rule.doi, source_urls=rule.source_urls,
                limitations=rule.limitations, reported_mrm="无核验通道", status="单步组合推断，非实测",
                **evidence)
    return list(result.values())
