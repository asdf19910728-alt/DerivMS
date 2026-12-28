"""Same neutral acid with implicit or explicit hydroxyl hydrogen."""
import pytest

from tests.test_unified_3nph import predict, task
from derivms.compounds.prediction_service import predict_design
from derivms.reactions.reaction_registry import load_reaction_rules


@pytest.mark.parametrize("key", ["3nph", "3nph_edc"])
@pytest.mark.parametrize("base", ["CC(O)C(=O)", "C[C@H](O)C(=O)", "CC(=O)", "CC(C)C(=O)"])
def test_explicit_oh_reference(key, base):
    first, second = predict(key, base + "O", base + "[OH]")
    assert first["smiles"] and second["input_smiles"].endswith("[OH]")
    for field in ("smiles", "byproducts", "evidence_level", "adducts", "formula", "rule_id"):
        assert first[field] == second[field]


def test_reference_stereo_cannot_upgrade_evidence():
    rules = load_reaction_rules()
    ref = next(r for r in rules if r.id == "3nph_edc_hydroxy_monoacid_v1")
    ref.evidence_level = "C"
    row, = predict_design(task("3nph", "C[C@H](O)C(=O)O"), rules)
    assert row["smiles"] and row["evidence_level"] == "C"
