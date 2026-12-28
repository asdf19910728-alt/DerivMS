"""One-pot substitution subsets. A graph edit and mapped reaction must agree at each site."""
from itertools import combinations

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from derivms.chemistry.adduct_calculator import calculate_adducts
from derivms.chemistry.exact_mass import calculate_mass
from derivms.chemistry.structure_parser import parse_smiles
from derivms.chemistry.structure_validator import inspect_structure
from derivms.reactions.group_inference import OutsideScope
from derivms.reactions.site_scope import Site, identify


def _edit(mol, site: Site):
    # Retain all existing indices, including the replaced oxygen. Newly added atoms
    # can never become candidate sites in this step.
    benzoyl = site.oxygen < 0
    tail = parse_smiles("C(=O)c1ccccc1" if benzoyl else "Nc1cccc([N+](=O)[O-])c1")
    edited = Chem.RWMol(Chem.CombineMols(mol, tail))
    if not benzoyl:
        edited.ReplaceAtom(site.oxygen, Chem.Atom(7))
    edited.AddBond(site.index if benzoyl else site.oxygen, mol.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(edited)
    Chem.AssignStereochemistry(edited, cleanIt=True, force=True)
    return edited.GetMol()


def _verify(mol, site, template, expected):
    reaction = rdChemReactions.ReactionFromSmarts(template.reaction_smarts)
    if reaction is None or reaction.Validate()[1]:
        raise ValueError("多位点映射模板无效。")
    copy = Chem.Mol(mol)
    centers = {m[0] for m in mol.GetSubstructMatches(reaction.GetReactantTemplate(0))}
    if site.index not in centers:
        raise ValueError("模板未命中指定原子。")
    for idx in centers - {site.index}:
        copy.GetAtomWithIdx(idx).SetBoolProp("_protected", True)
    inputs = [copy, *map(parse_smiles, template.reagent_smiles)]
    outcomes = reaction.RunReactants(tuple(inputs), maxProducts=3)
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


def enumerate_sites(original, rule, request, adducts, composition):
    rule.check_scope()
    benzoyl = rule.generalization == "benzoyl_v1"
    mol, sites = identify(original, benzoyl)
    if request.target_atom_indices:
        raise OutsideScope("组合枚举不接受手动指定位点。")

    def mass(m):
        return calculate_mass(Chem.MolToSmiles(m))["monoisotopic_mass"]

    result = {}
    initial_mass = mass(original)
    for count in range(1, len(sites) + 1):
        for subset in combinations(sites, count):
            inputs, waste, current = [original], [], mol
            for site in subset:
                template = rule.oxo if site.kind in {"aldehyde", "ketone"} else rule
                if template is None:
                    raise ValueError("缺少腙化模板。")
                expected = _edit(current, site)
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
            result[smiles] = dict(
                smiles=smiles, formula=info.formula, exact_mass=info.exact_mass,
                mass_delta=info.exact_mass - initial_mass, adducts=calculate_adducts(smiles, snapshot=adducts),
                rule_id=rule.id, rule_version=rule.version, evidence_level="C",
                site_indices=indices, site_alternatives=[indices.copy()], inferred_group="+".join(s.kind for s in subset),
                byproducts=[Chem.MolToSmiles(m) for m in waste], balance="核心净反应元素、电荷及精确质量守恒通过",
                conditions=rule.conditions, doi=rule.doi, source_urls=rule.source_urls,
                limitations=rule.limitations, reported_mrm="无核验通道", status="单步组合推断，非实测")
    return list(result.values())
