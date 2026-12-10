from pathlib import Path
import yaml
from rdkit import Chem
from derivms.config import ROOT


def load_patterns(path: Path | None = None):
    document = yaml.safe_load((path or ROOT / "rules/functional_groups.yaml").read_text(encoding="utf-8"))
    seen = set()
    for rule in document["groups"]:
        query = Chem.MolFromSmarts(rule["smarts"])
        if query is None or rule["id"] in seen or rule["anchor"] >= query.GetNumAtoms():
            raise ValueError("无效或重复的官能团规则: " + rule["id"])
        seen.add(rule["id"])
    return document
