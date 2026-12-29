"""Use an isolated database to exercise explicit failure and reset paths."""
from streamlit.testing.v1 import AppTest
import pytest

from app import common
from derivms.database import project_repository, trace_repository
from derivms.compounds import prediction_service
from derivms.database.crud import initialize_database


@pytest.mark.parametrize("trace", [False, True])
def test_recovery(tmp_path, monkeypatch, trace):
    factory = initialize_database(tmp_path / "test.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    monkeypatch.setattr(trace_repository, "enabled", lambda _: trace)
    monkeypatch.setattr("app.trace_browser.show_history", lambda _: None)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(label):
        next(b for b in ui.button if b.label == label).click().run(timeout=30)
        assert not ui.exception

    def fail(*args, **kwargs):
        raise RuntimeError("sensitive marker")

    ui.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    next(t for t in ui.text_area if t.label == "SMILES").set_value("CN(C)CC(=O)O").run(timeout=30)

    def configure():
        click("读取并校验结构")
        ui.checkbox(key="structure_confirm").check().run(timeout=30)
        click("确认结构，选择反应模式")
        click("配置每步试剂")
        ui.selectbox(key="step_reagent_0").set_value("3nph").run(timeout=30)

    configure()
    monkeypatch.setattr(project_repository, "save_project", fail)
    click("保存项目草稿")
    assert any("草稿未保存" in e.value for e in ui.error)
    if trace:
        ui.checkbox(key="checkpoint_opt_in").check().run(timeout=30)
        configure()
        assert not ui.checkbox(key="checkpoint_opt_in").value
    else:
        click("生成规则预测产物")
        assert ui.session_state["predictions"]
        monkeypatch.setattr(prediction_service, "predict_design", fail)
        click("生成规则预测产物")
        assert any("预测未完成" in e.value for e in ui.error)
        assert "predictions" not in ui.session_state


def test_list_read_error(tmp_path, monkeypatch):
    from sqlalchemy.exc import SQLAlchemyError

    factory = initialize_database(tmp_path / "test.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)

    def unavailable():
        raise SQLAlchemyError("private driver details")

    original = project_repository.list_projects
    monkeypatch.setattr(project_repository, "list_projects", lambda _: original(unavailable))
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)
    assert not ui.exception
    assert any("无法读取本地项目" in e.value for e in ui.error)
    assert all("private" not in e.value for e in ui.error)
