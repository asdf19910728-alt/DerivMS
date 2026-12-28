"""Independent structural, mass and UI checks for ADR-0028."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict

KEY = "acetic_anhydride"


def test_alcohol_and_glycerol():
    ethanol, *rows = predict(KEY, "CC[OH]", "OCC(O)CO")
    assert ethanol["smiles"] == "CCOC(C)=O" and ethanol["byproducts"] == ["CC(=O)O"]
    assert ethanol["inferred_group"] == "alcohol" and "碱性水相" in ethanol["evidence_note"]
    assert ethanol["mass_delta"] == pytest.approx(2*12 + 2*1.00782503223 + 15.99491461957, abs=1e-7, rel=0)
    assert len(rows) == 5 and sum(len(r["site_alternatives"]) for r in rows) == 7
    tri = rows[-1]
    assert tri["formula"] == "C9H14O6" and tri["site_indices"] == [0, 3, 5]
    assert tri["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("CC(=O)OCC(OC(C)=O)COC(C)=O"))
    neutral = 9*12 + 14*1.00782503223 + 6*15.99491461957
    ions = {a["adduct"]: a["mz"] for a in tri["adducts"]}
    assert ions["[M+H]+"] == pytest.approx(neutral + 1.00727646658, abs=1e-7, rel=0)
    assert ions["[M-H]-"] == pytest.approx(neutral - 1.00727646658, abs=1e-7, rel=0)


def test_sites_and_exclusions():
    rows = predict(KEY, "N[C@@H](CO)C(=O)O")
    assert [r["inferred_group"] for r in rows] == ["primary_amine", "alcohol", "primary_amine+alcohol"]
    assert rows[0]["formula"] == rows[1]["formula"] == "C5H9NO4"
    assert rows[0]["smiles"] != rows[1]["smiles"]
    assert rows[-1]["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("CC(=O)N[C@@H](COC(C)=O)C(=O)O"))
    aromatic = predict(KEY, "Nc1ccc(O)cc1")
    assert aromatic[-1]["inferred_group"] == "aromatic_amine+phenol"
    assert aromatic[-1]["formula"] == "C10H11NO3"
    assert predict(KEY, "CNC")[0]["formula"] == "C4H9NO"
    for r in predict(KEY, "CC(=O)O", "CC(N)=O", "CN(C)C", "COC", "CC=O", "CC[O-].[Na+]", "Nc1ncccc1"):
        assert r["status"] == "不支持" and not r["smiles"]


def test_polyol_cap():
    rows = predict(KEY, "OCC(O)C(O)C(O)C(O)CO")
    assert len(rows) == 35 and sum(len(r["site_alternatives"]) for r in rows) == 63
    assert rows[-1]["formula"] == "C18H26O12"
    rejected, = predict(KEY, "OCC(O)C(O)C(O)C(O)C(O)CO")
    assert rejected["status"] == "不支持" and not rejected["smiles"]


def test_alcohol_workflow(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest

    from app import common
    from derivms.database.crud import initialize_database

    factory = initialize_database(tmp_path / "demo.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    ui.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    next(t for t in ui.text_area if t.label == "SMILES").set_value("OCC(O)CO").run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    select = ui.selectbox(key="step_reagent_0")
    assert select.options.count("乙酸酐") == 1
    select.set_value(KEY).run(timeout=30)
    click("生成规则预测产物")
    assert len(ui.session_state["predictions"]) == 5
    assert ui.multiselect(key="product_ions").value == ["[M+H]+", "[M-H]-"]
    assert any("碱性水相" in c.value for c in ui.caption)
