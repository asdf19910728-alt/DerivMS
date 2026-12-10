from pydantic import BaseModel, Field
from derivms.reactions.reaction_registry import ReactionRule


class PredictionRequest(BaseModel):
    smiles: str
    rule_id: str
    target_atom_indices: list[int] = Field(default_factory=list)
    max_products: int = Field(default=100, ge=1, le=10000)


class ReactionEngine:
    def predict(self, request: PredictionRequest, rule: ReactionRule):
        raise NotImplementedError("Phase 4：待完成映射、元素守恒、副产物和文献核验后开放。")
