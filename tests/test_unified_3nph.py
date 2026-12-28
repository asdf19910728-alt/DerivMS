"""ADR-0025. Reagent identity, independent group products and study attribution."""
from io import BytesIO

import openpyxl
import pytest
from rdkit import Chem
from streamlit.testing.v1 import AppTest

from app import common
from derivms.chemistry.adduct_calculator import calculate_adducts
from derivms.compounds.prediction_service import predict_design, PredictionCache
from derivms.database.crud import initialize_database
from derivms.export.design_export import export_design
from derivms.reactions.reaction_registry import load_reaction_rules, list_reagents


def task(key, *samples):
    return dict(mode="单步衍生化", steps=[dict(reagent_id=key)], targets=[
        dict(id=str(i), name="unknown", smiles=s, valid=True, confirmed=True)
        for i, s in enumerate(samples)])


def predict(key, *samples):
    return predict_design(task(key, *samples), load_reaction_rules())


@pytest.mark.parametrize("s,formula", [
    ("NC(=O)CC(N)C(=O)O", "C10H13N5O4"), ("NC(=O)CCC(N)C(=O)O", "C11H15N5O4"),
    ("NC(CS)C(=O)O", "C9H12N4O3S"), ("CSCCC(N)C(=O)O", "C11H16N4O3S"),
    ("NC(Cc1cnc[nH]1)C(=O)O", "C12H14N6O3"), ("NC(Cc1c[nH]c2ccccc12)C(=O)O", "C17H17N5O3"),
    ("NCCCCC(N)C(=O)O", "C12H19N5O3"),
])
def test_complex_amino_acids(s, formula):
    row, = predict("3nph", s)
    assert row["inferred_group"] == "carboxyl" and row["formula"] == formula
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(s[:-1]+"NNc1cc([N+](=O)[O-])ccc1"))


def test_phosphate_single_pn_and_oxophosphate():
    row, = predict("3nph", "OCC(O)COP(=O)(O)O")
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("O=P(O)(OCC(O)CO)NNc1cc([N+](=O)[O-])ccc1"))
    assert row["site_indices"] == [6] and row["inferred_group"] == "phosphate_monoester"
    assert row["formula"] == "C9H14N3O7P"
    expected = 9*12 + 14*1.00782503223 + 3*14.00307400443 + 7*15.99491461957 + 30.97376163
    assert row["exact_mass"] == pytest.approx(expected, abs=1e-7)
    trio = predict("3nph", "O=CC(O)COP(=O)(O)O")
    assert [r["inferred_group"] for r in trio] == ["aldehyde", "phosphate_monoester", "aldehyde+phosphate_monoester"]
    assert trio[-1]["formula"] == "C15H17N6O8P"
    sugar = predict("3nph", "O=P(O)(O)OCC1OC(O)C(O)C(O)C1O")
    cyclic, = [r for r in sugar if r["inferred_group"] == "phosphate_monoester"]
    assert [(r["inferred_group"], r["site_indices"], r["formula"]) for r in sugar] == [
        ("phosphate_monoester", [1], "C12H18N3O10P"),
        ("aldehyde", [8], "C12H18N3O10P"),
        ("phosphate_monoester+aldehyde", [1, 8], "C18H23N6O11P"),
    ]
    assert ["开链" in r["evidence_note"] for r in sugar] == [False, True, True]
    assert [Chem.rdMolDescriptors.CalcNumRings(Chem.MolFromSmiles(r["smiles"])) for r in sugar] == [2, 1, 2]
    assert cyclic["formula"] == "C12H18N3O10P" and cyclic["site_indices"] == [1]


def test_reject_phosphate_analogues_and_competing_groups():
    inputs = ["OP(=O)(O)O", "COP(=O)(OC)O", "COP(=O)(O)OP(=O)(O)O", "CP(=O)(O)O",
              "COP(=O)([O-])O", "COP(=O)([O-])O.[Na+]", "CC(=O)OC", "CC(N)C=O",
              "N=C(N)NCCCC(N)C(=O)O", "NC(=O)C", "NC(CSSCC(N)C(=O)O)C(=O)O"]
    rows = predict("3nph", *inputs)
    assert len(rows) == len(inputs) and all(not r["smiles"] and r["status"] == "不支持" for r in rows)


def test_legacy_reference_and_cache_isolation():
    rules, cache = load_reaction_rules(), PredictionCache()
    results = [predict_design(task(key, "CC(=O)C", "NC(CO)C(=O)O"), rules, cache=cache)
               for key in ("3nph_edc", "3nph_edc_multi", "3nph")]
    assert [[bool(r["smiles"]) for r in rows] for rows in results] == [[False, False], [False, True], [True, True]]
    assert results[-1][0]["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("CC(C)=NNc1cc([N+](=O)[O-])ccc1"))
    first, second = predict("3nph", "CC(O)C(=O)O", "CC(=O)O")
    assert [first["evidence_level"], second["evidence_level"]] == ["A", "B"]
    next(r for r in rules if r.id == first["rule_id"]).status = "retired"
    assert not predict_design(task("3nph", "CC(O)C(=O)O"), rules)[0]["smiles"]


def test_class_preference_is_not_universal():
    rows = predict("3nph", "O=C(O)CC(O)(CC(=O)O)C(=O)O")
    preferred, = [r for r in rows if r["priority"] == "文献条件优先候选"]
    assert len(rows) == 5 and len(preferred["site_indices"]) == 3
    assert preferred["evidence_level"] == "C" and "35 mM" in preferred["conditions"]["study"]
    assert all(r["priority"] == "未排序候选" for r in predict("3nph", "CC(=O)C(=O)O", "NC(CCC(=O)O)C(=O)O"))


def test_dnph_dansyl_and_reference_specific_mz():
    formal, acetone = predict("dnph", "C=O", "CC(C)=O")
    assert formal["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("C=NNc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"))
    assert formal["literature_mz"] == "209.0316" and "literature_mz" not in acetone
    partial, full = predict("dansyl", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1")
    assert full["formula"] == "C39H38N2O6S2" and "literature_mz" not in partial
    assert full["literature_mz"] == "695.2244"
    for row in (full, formal):
        ion, = [a for a in row["adducts"] if a["adduct"] == row["literature_ion"]]
        assert f"{ion['mz']:.4f}" == row["literature_mz"]
        assert row["evidence_doi"] in row["doi"]
    sheet = openpyxl.load_workbook(BytesIO(export_design([partial, full], False, "product"))).active
    assert "695.2244" in list(sheet.values)[2]
    assert not any(r["smiles"] for r in predict("dansyl", "CCO", "CCN", "NCCc1ccc(O)cc1"))
    assert not predict("dnph", "CC(=O)O")[0]["smiles"]


def test_ion_inventory_and_independent_shifts():
    ions = {r["adduct"]: r["mz"] for r in calculate_adducts("CCO")}
    m = 24+6*1.00782503223+15.99491461957
    proton = 1.0072764665789
    assert ions["[M+NH4]+"] == pytest.approx(m+17.02654910112+proton, abs=1e-7)
    for name, sign in [("[M+H-H2O]+", 1), ("[M-H-H2O]-", -1)]:
        assert ions[name] == pytest.approx(m+sign*proton-18.010564684, abs=1e-7)
        assert name not in {a["adduct"] for a in calculate_adducts("CC")}
    assert "[M-H-H2O]-" not in {a["adduct"] for a in calculate_adducts("C=O")}


def test_single_catalog_ui(tmp_path, monkeypatch):
    assert [r["name"] for r in list_reagents() if "3nph" in r["id"]] == ["3NPH"]
    factory = initialize_database(tmp_path / "demo.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    ui.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    next(t for t in ui.text_area if t.label == "SMILES").set_value("OCC(O)COP(=O)(O)O").run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    options = ui.selectbox(key="step_reagent_0").options
    assert options.count("3NPH") == 1 and all("EDC" not in text for text in options)
    ui.selectbox(key="step_reagent_0").set_value("3nph").run(timeout=30)
    click("生成规则预测产物")
    assert any("磷酸单酯" in m.value for m in ui.markdown)
    assert ui.multiselect(key="product_ions").value == ["[M+H]+", "[M-H]-"]
    ui.multiselect(key="product_ions").set_value(["[M+NH4]+", "[M+H-H2O]+"]).run(timeout=30)
    click("生成产物输出文件")
