"""Independent formulas and Naffa et al. 10.1016/j.arabjc.2019.05.002, singly tagged ions."""
import pytest
from rdkit import Chem
from streamlit.testing.v1 import AppTest

from app import common
from derivms.database.crud import initialize_database
from tests.test_unified_3nph import predict, task, predict_design, load_reaction_rules


@pytest.mark.parametrize("sample,formula,c,h,mz,site", [
    ("NCC(=O)O", "C12H11N3O3", 12, 11, "246.1", 0),
    ("CC(N)C(=O)O", "C13H13N3O3", 13, 13, "260.1", 2),
])
def test_reference_ions(sample, formula, c, h, mz, site):
    row, = predict("aqc", sample)
    mass = c*12 + h*1.00782503223 + 3*14.00307400443 + 3*15.99491461957
    assert row["formula"] == formula and row["site_indices"] == [site]
    assert row["exact_mass"] == pytest.approx(mass, abs=1e-7, rel=0)
    ions = {r["adduct"]: r["mz"] for r in row["adducts"]}
    assert ions["[M+H]+"] == pytest.approx(mass + 1.0072764665789, abs=1e-7, rel=0)
    assert ions["[M-H]-"] == pytest.approx(mass - 1.0072764665789, abs=1e-7, rel=0)
    assert f"{ions['[M+H]+']:.1f}" == row["literature_mz"] == mz
    assert row["evidence_level"] == "C" and row["evidence_doi"] == "10.1016/j.arabjc.2019.05.002"


def test_stereo_secondary_and_equivalent_sites():
    alanine, inner, proline = predict("aqc", "N[C@@H](C)C(=O)O", "[NH3+][C@@H](C)C(=O)[O-]", "O=C(O)C1CCCN1")
    expected = "c1cnc2ccc(NC(=O)N[C@@H](C)C(=O)O)cc2c1"
    assert alanine["smiles"] == inner["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert "literature_mz" not in alanine and "质子转移" in inner["evidence_note"]
    assert proline["formula"] == "C15H15N3O3" and proline["inferred_group"] == "secondary_amine"
    single, double = predict("aqc", "NCCN")
    assert single["site_alternatives"] == [[0], [3]] and double["site_indices"] == [0, 3]
    assert double["formula"] == "C22H20N6O2" and len(double["byproducts"]) == 2


def test_amine_salt_and_spectators():
    design = task("aqc", "[Cl-].[NH3+]CC(N)=O", "NCC(N)=O")
    rules = load_reaction_rules()
    assert not predict_design(design, rules)[0]["smiles"]
    design["steps"][0]["allow_hydrochloride"] = True
    salt, base = predict_design(design, rules)
    assert salt["site_indices"] == [1] and salt["smiles"] == base["smiles"]
    controls = ["CN(C)C", "CC(N)=O", "NC(N)=O", "Nc1ccccc1", "NCC=O", "NCCS", "NCC(N)C(N)CN"]
    rows = predict("aqc", *controls)
    assert len(rows) == len(controls) and all(r["status"] == "不支持" and not r["smiles"] for r in rows)


def test_aqc_ui(tmp_path, monkeypatch):
    factory = initialize_database(tmp_path / "aqc.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    ui.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    next(t for t in ui.text_area if t.label == "SMILES").set_value("CC(N)C(=O)O").run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    ui.selectbox(key="step_reagent_0").set_value("aqc").run(timeout=30)
    click("生成规则预测产物")
    assert ui.session_state["predictions"][0]["formula"] == "C13H13N3O3"
    assert ui.multiselect(key="product_ions").value == ["[M+H]+", "[M-H]-"]
    click("生成产物输出文件")
