from rdkit import Chem
from derivms.chemistry.structure_parser import parse_smiles
from derivms.functional_groups.patterns import load_patterns


def detect_groups(smiles: str) -> dict:
    mol = parse_smiles(smiles)
    document = load_patterns()
    result, blocked_n = {}, set()
    for rule in document["groups"]:
        sites = {}
        for match in mol.GetSubstructMatches(Chem.MolFromSmarts(rule["smarts"]), uniquify=True):
            index = match[rule["anchor"]]
            atom = mol.GetAtomWithIdx(index)
            if any(index in result[g]["atom_indices"] for g in rule.get("exclude_sites_of", [])):
                continue
            if rule.get("block_nitrogens"):
                blocked_n.update(i for i in match if mol.GetAtomWithIdx(i).GetAtomicNum() == 7)
            if (rule.get("amine_degree") or rule.get("exclude_blocked_nitrogens")) and index in blocked_n:
                continue
            if "amine_degree" in rule:
                neighbors = list(atom.GetNeighbors())
                if len(neighbors) != rule["amine_degree"] or any(n.GetAtomicNum() != 6 or n.GetIsAromatic() for n in neighbors):
                    continue
            if "phosphate_ester_count" in rule:
                esters = sum(n.GetAtomicNum() == 8 and any(x.GetAtomicNum() == 6 for x in n.GetNeighbors())
                             for n in atom.GetNeighbors())
                if esters != rule["phosphate_ester_count"]:
                    continue
            sites[index] = list(match)
        result[rule["id"]] = {"name": rule["name"], "count": len(sites),
                               "atom_indices": sorted(sites), "matches": list(sites.values()),
                               "rule_version": document["version"], "status": "computed_pending_review"}
    return result
