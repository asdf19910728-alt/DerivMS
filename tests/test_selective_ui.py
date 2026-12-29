"""Single-step selection, ions, and recovery with an isolated v2 database."""
import pytest
from streamlit.testing.v1 import AppTest

from app import common
from derivms.chemistry.adduct_calculator import load_adducts
from derivms.compounds.trace_service import record_prediction, resume_prediction
from derivms.database.crud import initialize_database
from derivms.database.migrations import migrate_copy
from derivms.reactions.reaction_registry import load_reaction_rules
from tests.test_unified_3nph import task


@pytest.fixture
def local(tmp_path, monkeypatch):
    legacy = tmp_path / "old.db"
    initialize_database(legacy).kw["bind"].dispose()
    folder = migrate_copy(legacy, tmp_path / "data", tmp_path / "backup")
    factory = initialize_database(folder / "database/derivms.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    return factory


def test_ui_ions(local):
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    ui.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    for key, s in [("butanol", "C[N+](C)(C)CC(=O)[O-]"),
                   ("chloroacetaldehyde", "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)O)C(O)C1O"),
                   ("acetic_anhydride", "[Cl-].C[N+](C)(C)CCO"),
                   ("xanthydrol", "NC(N)=O")]:
        next(t for t in ui.text_area if t.label == "SMILES").set_value(s).run(timeout=30)
        click("读取并校验结构")
        ui.checkbox(key="structure_confirm").check().run(timeout=30)
        click("确认结构，选择反应模式")
        click("配置每步试剂")
        ui.selectbox(key="step_reagent_0").set_value(key).run(timeout=30)
        ui.checkbox(key="checkpoint_opt_in").check().run(timeout=30)
        click("生成规则预测产物")
        row, = ui.session_state["predictions"]
        assert row["run_id"] and row["smiles"]
        expected = ["[M]+"] if key in ("butanol", "acetic_anhydride") else ["[M+H]+", "[M-H]-"]
        assert ui.multiselect(key="product_ions").value == expected
        assert resume_prediction(local, row["run_id"]) == [row]
        if key == "butanol":
            next(t for t in ui.text_input if t.label == "检查点运行编号").set_value(row["run_id"]).run(timeout=30)
            click("恢复原批次")
            assert any(row["run_id"] in msg.value for msg in ui.success)


def test_mixed_rows(local):
    data = task("butanol", "C[N+](C)(C)CC(=O)[O-]", "CCO")
    rows = record_prediction(local, data, load_reaction_rules(), load_adducts(), resumable=True)
    assert rows[0]["adducts"][0]["adduct"] == "[M]+" and not rows[1]["smiles"]
    assert resume_prediction(local, rows[0]["run_id"]) == rows
