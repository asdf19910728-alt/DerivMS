"""ADR-0022 scope, structural integrity, old rules and live workflow."""
from io import BytesIO

import openpyxl
import pytest
from rdkit import Chem
from streamlit.testing.v1 import AppTest

import app.common
from derivms.compounds.prediction_service import predict_design, prediction_signature, PredictionCache
from derivms.database.crud import initialize_database
from derivms.export.design_export import export_design
from derivms.reactions.reaction_registry import load_reaction_rules


def design(reagent, *smiles):
    return {"mode": "单步衍生化", "steps": [{"reagent_id": reagent}],
            "targets": [dict(id=str(i), name="unknown", smiles=s, confirmed=True, valid=True)
                        for i, s in enumerate(smiles)]}


@pytest.mark.parametrize("reagent,substrate,expected,formula,site,group,mass", [
    ("3nph_edc", "O=C(O)c1ccccc1", "O=C(NNc1cc([N+](=O)[O-])ccc1)c1ccccc1",
     "C13H11N3O3", 1, "carboxyl", 13*12 + 11*1.00782503223 + 3*14.00307400443 + 3*15.99491461957),
    ("3nph_edc", "CC(C)C(=O)O", "CC(C)C(=O)NNc1cc([N+](=O)[O-])ccc1",
     "C10H13N3O3", 3, "carboxyl", 10*12 + 13*1.00782503223 + 3*14.00307400443 + 3*15.99491461957),
    ("pfbha", "CCC=O", "Fc1c(F)c(F)c(CON=CCC)c(F)c1F",
     "C10H8F5NO", 2, "aldehyde", 120 + 8*1.00782503223 + 5*18.99840322 + 14.00307400443 + 15.99491461957),
    ("pfbha", "O=C1CCCCC1", "Fc1c(F)c(F)c(CON=C2CCCCC2)c(F)c1F",
     "C13H12F5NO", 1, "ketone", 156 + 12*1.00782503223 + 5*18.99840322 + 14.00307400443 + 15.99491461957),
])
def test_inferred_product(reagent, substrate, expected, formula, site, group, mass):
    row, = predict_design(design(reagent, substrate), load_reaction_rules())
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert row["formula"] == formula and row["site_indices"] == [site]
    assert row["inferred_group"] == group and row["evidence_level"] == "C"
    assert "推断" in row["reason"] and "推断" in row["status"]
    assert "未验证" in row["conditions"]["scope"] and "无该底物" in row["reported_mrm"]
    assert row["exact_mass"] == pytest.approx(mass, abs=1e-7)
    ions = {a["adduct"]: a["mz"] for a in row["adducts"]}
    for sign, label in [(1, "[M+H]+"), (-1, "[M-H]-")]:
        assert ions[label] == pytest.approx(mass + sign * 1.0072764665789, abs=1e-7)
    sheet = openpyxl.load_workbook(BytesIO(export_design([row], False, "product"))).active
    assert "C" in list(sheet.values)[1] and group in list(sheet.values)[1]


@pytest.mark.parametrize("reagent", ["pfbha", "3nph_edc"])
@pytest.mark.parametrize("legacy", [True, False])
def test_reject_competing_groups_and_unsafe_forms(reagent, legacy):
    samples = ["CCO", "C(=O)O", "CC(=O)OC", "O=CC=O", "O=C(O)CCC(=O)O", "O=C(O)CC(O)(CC(=O)O)C(=O)O",
               "CC(=O)C(=O)O", "CC(=O)[O-].[Na+]", "[13CH3]C(=O)O", "NCC(=O)O", "NCCC=O",
               "OCC(O)CC=O", "OOCCC(=O)O", "CC(=O)OC(=O)C", "C[N+](C)(C)CCC(=O)[O-]",
               "CCC=O.O", "[CH2]CC=O", "O=C(O)COO", "CC(=O)O" if reagent == "pfbha" else "CC=O"]
    rules = load_reaction_rules()
    # Replay the original ADR-0022 scope including its glycine exclusion.
    if legacy:
        for rule in rules:
            if rule.generalization == "monoacid_v2":
                rule.generalization = "monoacid_v1"
    elif reagent == "3nph_edc":
        glycine, = predict_design(design(reagent, "NCC(=O)O"), rules)
        assert glycine["formula"] == "C8H10N4O3"
        samples.remove("NCC(=O)O")
    rows = predict_design(design(reagent, *samples), rules)
    assert len(rows) == len(samples)
    assert all(r["status"] == "不支持" and not r["smiles"] and "adducts" not in r for r in rows)


def test_reference_priority_stereo_and_cache():
    rules, cache = load_reaction_rules(), PredictionCache()
    task = design("3nph_edc", "CC(O)C(=O)O", "CC(=O)O", "CCCCCCC(=O)O", "C/C=C/C(=O)O",
                  "O=C(O)[C@H](Cl)F", "O=C(O)[C@@H](Cl)F", "O=C(O)CCCCCC")
    rows = predict_design(task, rules, cache=cache)
    assert [x["evidence_level"] for x in rows] == ["A", "B"] + ["C"] * 5
    assert rows[2]["smiles"] == rows[-1]["smiles"] and rows[2]["site_indices"] != rows[-1]["site_indices"]
    assert "/" in rows[3]["smiles"] and rows[4]["smiles"] != rows[5]["smiles"]
    before = prediction_signature(task, rules)
    for rule in rules:
        rule.generalization = None
    assert prediction_signature(task, rules) != before
    assert not any(x["smiles"] for x in predict_design(task, rules, cache=cache)[2:])


def test_retired_reference_cannot_fall_back_to_inference():
    rules = load_reaction_rules()
    next(r for r in rules if r.id == "3nph_edc_hydroxy_monoacid_v1").status = "retired"
    first, second = predict_design(design("3nph_edc", "CC(O)C(=O)O", "CC(C)C(=O)O"), rules)
    assert not first["smiles"] and second["evidence_level"] == "C"


def test_wrong_scope_or_changed_connectivity_is_blocked():
    rules = load_reaction_rules()
    rule = next(r for r in rules if r.reagent_id == "pfbha")
    rule.generalization = "monoacid_v1"
    row, = predict_design(design("pfbha", "CCC=O"), rules)
    assert not row["smiles"] and row["status"] == "规则校验失败"
    rule.generalization = "monocarbonyl_v1"
    rule.reaction_smarts = rule.reaction_smarts.replace("=[N;H0:3][O:4][CH2:5]", "=[N;H0:3][CH2:5][O:4]")
    row, = predict_design(design("pfbha", "CCC=O"), rules)
    assert not row["smiles"] and "独立编辑" in row["reason"]


@pytest.mark.parametrize("substrate,formula", [
    ("O=C(O)c1ccccc1", "C13H11N3O3"),
    ("C[C@H]([NH3+])C(=O)[O-]", "C9H12N4O3"),
])
def test_group_inference_in_existing_ui(tmp_path, monkeypatch, substrate, formula):
    factory = initialize_database(tmp_path / "demo.db")
    monkeypatch.setattr(app.common, "sessions", lambda: factory)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(text):
        next(b for b in ui.button if b.label == text).click().run(timeout=30)
        assert not ui.exception

    next(r for r in ui.radio if r.label == "输入方式").set_value("直接输入 SMILES").run(timeout=30)
    next(a for a in ui.text_area if a.label == "SMILES").set_value(substrate).run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    ui.selectbox(key="step_reagent_0").set_value("3nph_edc").run(timeout=30)
    click("生成规则预测产物")
    assert any("C 级" in w.value for w in ui.warning)
    assert ui.session_state["predictions"][0]["formula"] == formula
    assert ui.multiselect(key="product_ions").value == ["[M+H]+", "[M-H]-"]
    click("生成产物输出文件")


def test_alanine_pair_stereo_balance_and_legacy_cache():
    inputs = ["C[C@H](N)C(=O)O", "C[C@H]([NH3+])C(=O)[O-]", "C[C@@H](N)C(=O)[OH]"]
    task = design("3nph_edc", *inputs)
    rules, cache = load_reaction_rules(), PredictionCache()
    rows = predict_design(task, rules, cache=cache)
    mass = 9*12 + 12*1.00782503223 + 4*14.00307400443 + 3*15.99491461957
    for i, row in enumerate(rows):
        stereo = "@@" if i == 2 else "@"
        expected = Chem.MolFromSmiles(f"C[C{stereo}H](N)C(=O)NNc1cc([N+](=O)[O-])ccc1")
        assert row["input_smiles"] == inputs[i] and row["smiles"] == Chem.MolToSmiles(expected)
        assert row["inferred_group"] == "carboxyl" and row["site_indices"] == [3]
        assert row["formula"] == "C9H12N4O3" and row["evidence_level"] == "C"
        assert row["doi"] == ["10.1016/j.chroma.2026.467105"]
        assert "保留氨基" in row["limitations"][0] and "守恒通过" in row["balance"]
        assert row["exact_mass"] == pytest.approx(mass, abs=1e-7)
        ions = {a["adduct"]: a["mz"] for a in row["adducts"]}
        for sign, label in [(1, "[M+H]+"), (-1, "[M-H]-")]:
            assert ions[label] == pytest.approx(mass + sign * 1.0072764665789, abs=1e-7)
    before = prediction_signature(task, rules)
    next(r for r in rules if r.generalization == "monoacid_v2").generalization = "monoacid_v1"
    assert prediction_signature(task, rules) != before
    assert all(not r["smiles"] for r in predict_design(task, rules, cache=cache))


def test_amino_acid_classes_and_exclusions():
    accepted = {"NCC(=O)O": "C8H10N4O3", "NCCC(=O)O": "C9H12N4O3",
                "O=C([O-])C1CCC[NH2+]1": "C11H14N4O3", "CSCCC(N)C(=O)O": "C11H16N4O3S",
                "NC(Cc1ccccc1)C(=O)O": "C15H16N4O3", "CNCC(=O)O": "C9H12N4O3"}
    rejected = ["C[N+](C)(C)CC(=O)[O-]", "CN(C)CC(=O)O", "NCC(N)C(=O)O", "NCC(=O)[O-].[Na+]",
                "NC(CS)C(=O)O", "NCC(=O)OC", "NC(CO)C(=O)O", "NC(CC(=O)O)C(=O)O",
                "NCC(=O)[O-]", "NCC=O", "Nc1ccccc1C(=O)O", "[NH3+]CC(=O)O.[Cl-]",
                "N#CCC(=O)O", "C[NH2+]C(=O)[O-]", "[NH3+]CCC(=O)[O-].[Na+].[Cl-]"]
    rules = load_reaction_rules()
    rows = predict_design(design("3nph_edc", *accepted, *rejected), rules)
    assert len(rows) == len(accepted) + len(rejected)
    assert [r["formula"] for r in rows[:len(accepted)]] == list(accepted.values())
    assert all(r["status"] == "不支持" and not r["smiles"] for r in rows[len(accepted):])
    assert all(not r["smiles"] for r in predict_design(design("pfbha", *accepted), rules))
