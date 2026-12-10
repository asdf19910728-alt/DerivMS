import yaml
from derivms.config import ROOT
from pydantic import BaseModel, Field
from typing import Literal


class ReactionRule(BaseModel):
    id: str
    name: str
    version: int = Field(ge=1)
    reaction_smarts: str
    target_groups: list[str]
    reagent_smiles: list[str]
    byproduct_smiles: list[str]
    conditions: dict
    doi: list[str]
    evidence_level: Literal["A", "B", "C"]
    status: Literal["draft", "reviewed", "retired"] = "draft"


def list_reagents():
    return yaml.safe_load((ROOT / "rules/reagents.yaml").read_text(encoding="utf-8"))["reagents"]


def load_reaction_rules() -> list[ReactionRule]:
    rules = []
    for path in sorted((ROOT / "rules/reactions").glob("*.yaml")):
        document = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        rules.extend(ReactionRule.model_validate(r) for r in document.get("rules", []))
    return rules
