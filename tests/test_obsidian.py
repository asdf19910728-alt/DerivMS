from io import BytesIO
import re
from zipfile import ZipFile

from derivms.export.obsidian import export_vault
from derivms.knowledge.index import Index


def test_vault_is_local_closed_and_repeatable():
    graph = Index()
    a = graph.add("a", "reagent", "同名", "YAML", "测试", {})
    b = graph.add("b", "reagent", "同名", "YAML", "测试", {})
    c = graph.add("../../x", "method", "x]]![[fake", "r5 文献草稿", "草稿",
                  {"zotero_item": "PRIVATE", "scope": "a\n```\n![[unsafe]]"})
    d = graph.add("record:2", "source", "PRIVATE", "SQLite", "草稿", {})
    graph.connect(a, c, "同试剂方法，仅供对照")
    graph.connect(b, d, "PRIVATE")
    raw = export_vault(graph)
    assert raw == export_vault(graph)
    with ZipFile(BytesIO(raw)) as z:
        assert len(z.namelist()) == 4
        assert all(re.fullmatch(r"[\w-]+[.]md", name) for name in z.namelist())
        pages = {name: z.read(name).decode() for name in z.namelist()}
    assert "不完整" in pages["00-Start.md"]
    assert pages["00-Start.md"].count("|同名]]") == 2
    assert "PRIVATE" not in str(pages) and "![[fake" not in pages["00-Start.md"]
    assert sum("同试剂方法" in body for body in pages.values()) == 2
    assert any("````text\na\n```\n![[unsafe]]\n````" in body for body in pages.values())
    for name, body in pages.items():
        for target in re.findall(r"\[\[([\w-]+)\|", body):
            assert target + ".md" in pages
            if name != "00-Start.md":
                assert "[[" + name[:-3] + "|" in pages[target + ".md"]


def test_export_failure_stays_in_exchange(monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest

    from app import common
    from derivms.database.crud import initialize_database
    from derivms.export import obsidian

    def failed(_index):
        raise ValueError("duplicate")

    factory = initialize_database(tmp_path / "notes.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    monkeypatch.setattr(obsidian, "export_vault", failed)
    ui = AppTest.from_file("app/pages/02_knowledge_base.py").run(timeout=30)
    assert not ui.exception and any("未能生成 Obsidian" in w.value for w in ui.warning)
    assert any(b.label == "准备化合物导出" for b in ui.button)
    assert not any("Obsidian" in b.label for b in ui.get("download_button"))
