from pydantic import BaseModel, Field


class ReactionStep(BaseModel):
    reagent_id: str
    atom_indices: list[int] = Field(default_factory=list)
    conditions: dict = Field(default_factory=dict)


class SequentialReactionEngine:
    def predict(self, smiles: str, steps: list[ReactionStep]):
        raise NotImplementedError("Phase 5：每步必须从上一实际产物重新识别官能团；禁止质量增量代替结构。")
