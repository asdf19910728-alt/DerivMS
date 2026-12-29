"""Check the optional free-base convention against neutral inputs."""
import pytest

from tests.test_unified_3nph import task, predict_design, PredictionCache, load_reaction_rules


SALT = "[Cl-].[NH3+]CC[NH3+].[Cl-]"


@pytest.mark.parametrize("key", ["dansyl_no", "fmoc", "acetic_anhydride"])
def test_equivalence(key):
    rules = load_reaction_rules()
    cache = PredictionCache()
    design = task(key, SALT, "NCCN")
    before = predict_design(design, rules, cache=cache)
    assert not before[0]["smiles"]
    design["steps"][0]["allow_hydrochloride"] = True
    one, two, base1, base2 = predict_design(design, rules, cache=cache)
    assert one["site_alternatives"] == [[1], [4]]
    assert two["site_indices"] == [1, 4]
    for row, ref in [(one, base1), (two, base2)]:
        assert row["input_smiles"] == SALT and row["free_base_smiles"] == "NCCN"
        assert row["hcl_equivalents"] == 2 and "hcl_equivalents" not in ref
        assert row["task_sha256"] != before[0]["task_sha256"]
        for k in ("formula", "smiles", "exact_mass", "adducts"):
            assert row[k] == ref[k]
        assert row["byproducts"] == ref["byproducts"] + ["Cl", "Cl"]
        assert row["free_base_mass_delta"] == ref["mass_delta"]
        assert row["mass_delta"] == pytest.approx(ref["mass_delta"] - 2 * 35.976678, abs=1e-6, rel=0)
    del design["steps"][0]["allow_hydrochloride"]
    assert predict_design(design, rules, cache=cache) == before


def test_bounds():
    design = task("dansyl_no", "C[N+](C)(C)C.[Cl-]", "C[NH3+].[Br-]", SALT+".O",
                  SALT+".[Cl-]", "C[NH3+].C[NH3+].[Cl-].[Cl-]", "C[NH3+].[Cl-].[Na+].[Cl-]")
    design["steps"][0]["allow_hydrochloride"] = True
    rejected = predict_design(design, load_reaction_rules())
    assert len(rejected) == 6
    assert all(not r["smiles"] and r["status"] == "不支持" for r in rejected)
    design = task("3nph", "[NH3+]CC(=O)O.[Cl-]")
    design["steps"][0]["allow_hydrochloride"] = True
    assert not predict_design(design, load_reaction_rules())[0]["smiles"]
    design["steps"][0]["allow_hydrochloride"] = "false"
    from derivms.compounds.design_service import normalize_design

    with pytest.raises(ValueError):
        normalize_design(design)
    assert predict_design(design, load_reaction_rules())[0]["status"] == "规则校验失败"


def test_chiral_secondary():
    design = task("dansyl_no", "C[NH2+][C@H](C)CC.[Cl-]", "CN[C@H](C)CC")
    design["steps"][0]["allow_hydrochloride"] = True
    salt, neutral = predict_design(design, load_reaction_rules())
    assert "@" in salt["smiles"] and salt["smiles"] == neutral["smiles"]


def test_salt_workflow(tmp_path, monkeypatch):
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
    next(t for t in ui.text_area if t.label == "SMILES").set_value("[Cl-].[NH3+]CC[NH3+].[Cl-]").run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    select = ui.selectbox(key="step_reagent_0")
    select.set_value("dansyl_no").run(timeout=30)
    key = "step_salt_0_dansyl_no"
    assert not ui.checkbox(key=key).value
    ui.checkbox(key=key).check().run(timeout=30)
    click("生成规则预测产物")
    assert len(ui.session_state["predictions"]) == 2
    assert any("相对原盐" in c.value for c in ui.caption)
    ui.checkbox(key=key).uncheck().run(timeout=30)
    click("生成规则预测产物")
    assert not ui.session_state["predictions"][0]["smiles"]


def test_manual_indices_rejected_even_for_chloride_first():
    from derivms.reactions.reaction_engine import PredictionRequest, ReactionEngine, UnsupportedReaction

    rule = next(r for r in load_reaction_rules() if r.reagent_id == "dansyl_no")
    for index in (0, 1, 4):
        request = PredictionRequest(smiles=SALT, rule_id=rule.id, allow_hydrochloride=True,
                                    target_atom_indices=[index])
        with pytest.raises(UnsupportedReaction, match="不接受手动指定位点"):
            ReactionEngine().predict(request, rule)


def test_saved_salt_and_export():
    from io import BytesIO
    import json

    import openpyxl

    from derivms.compounds.design_service import normalize_design
    from derivms.export.design_export import export_design

    design = normalize_design(task("dansyl_no", SALT))
    design["targets"][0]["confirmed"] = True
    design["steps"][0]["allow_hydrochloride"] = True
    restored = normalize_design(json.loads(json.dumps(design)))
    assert restored["steps"][0]["allow_hydrochloride"] is True
    rows = predict_design(restored, load_reaction_rules())
    assert len(rows) == 2
    book = openpyxl.load_workbook(BytesIO(export_design(rows, True, "product")))
    headers, *values = book.active.values
    for row in values:
        assert row[headers.index("input_smiles")] == SALT
        assert row[headers.index("free_base_smiles")] == "NCCN"
        assert str(row[headers.index("hcl_equivalents")]) == "2"
