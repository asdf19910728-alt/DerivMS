"""End-to-end C–F checks against the live rule catalog and isolated database."""
from io import BytesIO

import openpyxl
import pytest
from rdkit import Chem
from streamlit.testing.v1 import AppTest

import app.common
from app.product_results import ion_columns
from derivms.compounds.batch_input import validate_target
from derivms.compounds.prediction_service import predict_design
from derivms.database.crud import initialize_database
from derivms.export.design_export import export_design
from derivms.reactions.reaction_registry import load_reaction_rules


def batch(reagent, *inputs, reference_only=False):
    targets = [validate_target("sample", s, str(i)) for i, s in enumerate(inputs)]
    for target in targets:
        target["confirmed"] = True
    design = {"mode": "单步衍生化", "steps": [{"reagent_id": reagent}], "targets": targets}
    rules = load_reaction_rules()
    if reference_only:
        # Replay the original ADR-0021 behavior without the optional ADR-0022 field.
        for rule in rules:
            rule.generalization = None
    return predict_design(design, rules)


def verify(row, expected, formula, counts):
    mass = sum(n * m for n, m in zip(counts, (12, 1.00782503223, 14.00307400443,
                                            15.99491461957, 18.99840316273), strict=True))
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert row["formula"] == formula and row["evidence_level"] == "B"
    # NIST 19F is 18.99840316273 u. The project's fixed RDKit table
    # uses 18.99840322 u. Verify the signed difference, including ion masses.
    _, h, n, o, f = counts
    offset = (f * (18.99840322 - 18.99840316273) + h * (1.007825032 - 1.00782503223)
              + n * (14.003074 - 14.00307400443) + o * (15.99491462 - 15.99491461957))
    if not f:
        assert row["exact_mass"] == pytest.approx(mass, abs=1e-7)
    assert row["exact_mass"] - mass == pytest.approx(offset, abs=1e-8)
    ions = {item["adduct"]: item["mz"] for item in row["adducts"]}
    for sign, label in [(1, "[M+H]+"), (-1, "[M-H]-")]:
        if not f:
            assert ions[label] == pytest.approx(mass + sign * 1.0072764665789, abs=1e-7)
        assert ions[label] - (mass + sign * 1.0072764665789) == pytest.approx(offset, abs=1e-8)


def test_linear_acids_mixed_route_and_independent_mass():
    lengths = [2, 3, 4, 5, 6, 8, 9, 10, 12, 14, 16, 17, 18, 20]
    inputs = ["O=C(O)" + "C" * (n - 1) for n in lengths]
    glycolic, *acids, lactic = batch("3nph_edc", "OCC(=O)O", *inputs, "C[C@H](O)C(=O)O")
    assert glycolic["formula"] == "C8H9N3O4" and "@" in lactic["smiles"]
    for n, row in zip(lengths, acids, strict=True):
        assert row["site_indices"] == [1] and row["rule_id"] == "3nph_edc_linear_acids_v1"
        verify(row, "[O-][N+](=O)c1cc(NNC(=O)" + "C" * (n - 1) + ")ccc1",
               f"C{n+6}H{2*n+5}N3O3", (n + 6, 2*n + 5, 3, 3, 0))
    assert [round(r["adducts"][1]["mz"]) for r in acids[:3]] == [194, 208, 222]


@pytest.mark.parametrize("s,tail,c,h,nominal", [
    ("CC=O", "CC", 9, 6, 239), ("O=Cc1ccccc1", "Cc1ccccc1", 14, 8, 301),
    ("CC(C)=O", "C(C)C", 10, 8, 253), ("CCC(C)=O", "C(C)CC", 11, 10, 267),
])
def test_oximes(s, tail, c, h, nominal):
    row, = batch("pfbha", s)
    assert Chem.GetPeriodicTable().GetMassForIsotope(9, 19) == 18.99840322
    assert row["byproducts"] == ["O"] and "EDC" not in row["balance"]
    verify(row, "Fc1c(F)c(F)c(F)c(F)c1CON=" + tail, f"C{c}H{h}F5NO", (c, h, 1, 1, 5))
    assert round(row["exact_mass"]) == nominal


def test_no_product_for_competition_salts_or_missing_evidence():
    acids = batch("3nph_edc", "C(=O)O", "O=C(O)c1ccccc1", "CC(C)C(=O)O", "CCCCCCC(=O)O",
                  "CC(=O)C(=O)O", "O=C(O)CCC(=O)O", "O=C(O)CC(O)(CC(=O)O)C(=O)O",
                  "CCO", "CC(=O)[O-].[Na+]", "[13CH3]C(=O)O", reference_only=True)
    other = batch("pfbha", "CC(=O)O", "O=CC=O", "CC(=O)C(=O)O", "OCC(=O)O", "CCO")
    assert len(acids + other) == 15
    assert all(r["status"] == "不支持" and not r["smiles"] and "adducts" not in r for r in acids + other)


@pytest.mark.parametrize("s,reagent,formula", [
    ("CCC(=O)O", "3nph_edc", "C9H11N3O3"), ("CC(C)=O", "pfbha", "C10H8F5NO"),
])
def test_live_ui_and_ion_export(tmp_path, monkeypatch, s, reagent, formula):
    factory = initialize_database(tmp_path / "ui.db")
    monkeypatch.setattr(app.common, "sessions", lambda: factory)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    next(r for r in ui.radio if r.label == "输入方式").set_value("直接输入 SMILES").run(timeout=30)
    next(a for a in ui.text_area if a.label == "SMILES").set_value(s).run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    ui.selectbox(key="step_reagent_0").set_value(reagent).run(timeout=30)
    click("生成规则预测产物")
    row, = ui.session_state["predictions"]
    assert row["formula"] == formula
    assert ui.multiselect(key="product_ions").value == ["[M+H]+", "[M-H]-"]
    ui.multiselect(key="product_ions").set_value(["[M+Na]+"]).run(timeout=30)
    ui.checkbox(key="include_product_structures").check().run(timeout=30)
    click("生成产物输出文件")
    assert ui.multiselect(key="product_ions").value == ["[M+Na]+"]
    exported = ion_columns([row], ["[M+Na]+"])
    sheet = openpyxl.load_workbook(BytesIO(export_design(exported, False, "product"))).active
    headers, values = list(sheet.values)
    assert "[M+H]+" not in headers and "[M+Na]+" not in row
    assert values[headers.index("[M+Na]+")] == pytest.approx(row["adducts"][2]["mz"], abs=1e-7)
    ui.selectbox(key="step_reagent_0").set_value("pfbha" if reagent != "pfbha" else "3nph_edc").run(timeout=30)
    assert "predictions" not in ui.session_state


@pytest.mark.parametrize("fault", ["bad_reference", "bad_formula", "empty"])
def test_routing_does_not_hide_a_failed_second_rule(fault):
    rules = load_reaction_rules()
    rule = next(r for r in rules if r.id == "3nph_edc_linear_acids_v1")
    duplicate = rule.model_copy(deep=True, update={"id": "overlap"})
    if fault == "bad_reference":
        duplicate.substrates[-1]["smiles"] = "broken"
    elif fault == "empty":
        duplicate.substrates.clear()
    else:
        duplicate.substrates[0]["product_formula"] = "H2O"
    acid = validate_target("test", "CC(=O)O", "1")
    acid["confirmed"] = True
    design = {"mode": "单步衍生化", "steps": [{"reagent_id": "3nph_edc"}], "targets": [acid]}
    row, = predict_design(design, rules + [duplicate])
    assert row["status"] == "规则校验失败" and not row["smiles"] and "adducts" not in row
    assert row["reason"]
    ok, = predict_design(design, rules)
    assert ok["formula"] == "C8H9N3O3"
