from pathlib import Path
import pytest
from streamlit.testing.v1 import AppTest
from sqlalchemy import select
from derivms.database.crud import initialize_database
from derivms.database.models import Project
from derivms.compounds.compound_service import add_compound
import app.common


@pytest.fixture
def ui_database(tmp_path, monkeypatch):
    factory = initialize_database(tmp_path / "ui.db")
    with factory.begin() as session:
        add_compound(session, "乳酸测试", "C[C@H](O)C(=O)O", True)
    monkeypatch.setattr(app.common, "sessions", lambda: factory)
    return factory


def click(app, label):
    next(b for b in app.button if b.label == label).click().run(timeout=30)
    assert not app.exception


@pytest.mark.parametrize("filename", ["01_derivatization.py", "02_knowledge_base.py", "03_ai_assistant.py", "04_settings.py"])
def test_four_pages_load(filename, ui_database):
    app = AppTest.from_file(str(Path("app/pages") / filename)).run(timeout=30)
    assert not app.exception


def test_three_step_wizard_save_restore(ui_database):
    app = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)
    click(app, "读取并校验结构")
    assert app.session_state["design"]["stage"] == 1
    assert next(b for b in app.button if b.label == "确认结构，继续选择试剂").disabled
    app.checkbox(key="structure_confirm").check().run(timeout=30)
    click(app, "确认结构，继续选择试剂")
    app.multiselect(key="design_reagents").set_value(["pfbha", "3nph_edc"]).run(timeout=30)
    click(app, "继续配置反应模式")
    assert app.session_state["design"]["stage"] == 3
    app.radio(key="reaction_mode").set_value("连续衍生化").run(timeout=30)
    app.selectbox(key="step_reagent_1").set_value("3nph_edc").run(timeout=30)
    click(app, "保存项目草稿")
    with ui_database() as session:
        project = session.scalar(select(Project))
        assert project.payload["smiles"] == "C[C@H](O)C(=O)O"
        assert len(project.payload["steps"]) == 2
        assert project.payload["steps"][1]["reagent_id"] == "3nph_edc"
    app.run(timeout=30)
    click(app, "恢复项目")
    assert app.session_state["design"]["mode"] == "连续衍生化"
    assert app.selectbox(key="step_reagent_1").value == "3nph_edc"
    assert next(b for b in app.button if b.label == "预测产物（Phase 4/5）").disabled


def test_local_knowledge_query_ui(ui_database):
    app = AppTest.from_file("app/pages/03_ai_assistant.py").run(timeout=30)
    app.text_input[0].set_value("乳酸").run(timeout=30)
    click(app, "执行本地查询")
    assert app.session_state["local_tool_result"][0]["formula"] == "C3H6O3"


def test_invalid_input_cannot_proceed(ui_database):
    app = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)
    app.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    app.text_area[0].set_value("broken").run(timeout=30)
    click(app, "读取并校验结构")
    assert len(app.error) == 1
    assert app.session_state["design"]["stage"] == 1
