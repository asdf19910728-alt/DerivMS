"""Isolated ADR-0020 simulations. Never write the simulated rule to the registry."""
from pathlib import Path

import pytest
import yaml
from rdkit import Chem
from streamlit.testing.v1 import AppTest

import app.common
from derivms.database.crud import initialize_database
from derivms.reactions import reaction_registry as registry
from derivms.reactions.reaction_engine import PredictionRequest, ReactionEngine, UnsupportedReaction


@pytest.fixture
def simulation():
    doc = yaml.safe_load(Path("rules/candidates/3nph_scfa.yaml").read_text(encoding="utf-8"))
    assert type(doc["version"]) is int and doc["version"] == 1
    entry, = doc["rules"]
    draft = registry.ReactionRule.model_validate(entry)
    assert draft.status == "draft" and not draft.executable
    assert draft.id not in {r.id for r in registry.load_reaction_rules()}
    with pytest.raises(ValueError, match="未开放"):
        ReactionEngine().predict(PredictionRequest(smiles="CC(=O)O", rule_id=draft.id), draft)
    return registry.ReactionRule.model_validate({**entry, "status": "reviewed", "executable": True})


@pytest.mark.parametrize("smiles,chain,formula,carbon,hydrogen,site", [
    ("CC(=O)O", "C", "C8H9N3O3", 8, 9, 1),
    ("O=C(O)CC", "CC", "C9H11N3O3", 9, 11, 1),
    ("CCCC(=O)O", "CCC", "C10H13N3O3", 10, 13, 3),
])
def test_scfa_reference(simulation, smiles, chain, formula, carbon, hydrogen, site):
    request = PredictionRequest(smiles=smiles, rule_id=simulation.id)
    product, = ReactionEngine().predict(request, simulation)
    expected = Chem.MolFromSmiles("[O-][N+](=O)c1cc(NNC(=O)" + chain + ")ccc1")
    assert product["smiles"] == Chem.MolToSmiles(expected)
    assert product["site_indices"] == [site]
    assert product["formula"] == formula and product["evidence_level"] == "B"
    mass = 12 * carbon + 1.00782503223 * hydrogen + 14.00307400443 * 3 + 15.99491461957 * 3
    assert product["exact_mass"] == pytest.approx(mass, abs=1e-7)
    ions = {a["adduct"]: a["mz"] for a in product["adducts"]}
    for sign, label in [(1, "[M+H]+"), (-1, "[M-H]-")]:
        assert ions[label] == pytest.approx(mass + sign * 1.0072764665789, abs=1e-7)


@pytest.mark.parametrize("smiles", [
    "CC(C)C(=O)O", "CCCCC(=O)O", "CC(=O)[O-].[Na+]", "[13CH3]C(=O)O",
    "CC(=O)C(=O)O", "O=C(O)CCC(=O)O", "O=C(O)CC(O)(CC(=O)O)C(=O)O", "CCO",
])
def test_scfa_rejects_outside_scope(simulation, smiles):
    with pytest.raises(UnsupportedReaction):
        ReactionEngine().predict(PredictionRequest(smiles=smiles, rule_id=simulation.id), simulation)


def test_scfa_isolated_ui(simulation, monkeypatch, tmp_path):
    factory = initialize_database(tmp_path / "simulation.db")
    monkeypatch.setattr(app.common, "sessions", lambda: factory)
    # Reproduce ADR-0020 without also activating its overlapping successor.
    rules = [r for r in registry.load_reaction_rules() if r.id != "3nph_edc_linear_acids_v1"] + [simulation]
    monkeypatch.setattr(registry, "load_reaction_rules", lambda: rules)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    next(r for r in ui.radio if r.label == "输入方式").set_value("直接输入 SMILES").run(timeout=30)
    next(a for a in ui.text_area if a.label == "SMILES").set_value("CCC(=O)O").run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    ui.selectbox(key="step_reagent_0").set_value("3nph_edc").run(timeout=30)
    click("生成规则预测产物")
    row, = ui.session_state["predictions"]
    assert row["rule_id"] == simulation.id and row["formula"] == "C9H11N3O3"
    ui.checkbox(key="include_product_structures").check().run(timeout=30)
    click("生成产物输出文件")
