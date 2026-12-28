"""ADR-0024. Expected graphs and formulae independent of production SMARTS."""
import re
from io import BytesIO
from zipfile import ZipFile

import openpyxl
import pytest
from rdkit import Chem
from streamlit.testing.v1 import AppTest

from app import common
from derivms.chemistry.adduct_calculator import load_adducts
from derivms.compounds.prediction_service import PredictionCache, predict_design
from derivms.compounds.trace_service import record_prediction, resume_prediction
from derivms.database.crud import initialize_database
from derivms.database.migrations import migrate_copy
from derivms.export.design_export import export_design, export_structure_bundle
from derivms.reactions.reaction_engine import PredictionRequest, ReactionEngine
from derivms.reactions.reaction_registry import load_reaction_rules

ACID = "3nph_edc_multi"
BZ = "benzoyl_chloride"
PYR = "CC(=O)C(=O)O"
LYS = "NCCCCC(N)C(=O)O"
TYR = "NC(Cc1ccc(O)cc1)C(=O)O"
CIT = "O=C(O)CC(O)(CC(=O)O)C(=O)O"
WEIGHT = dict(C=12, H=1.00782503223, N=14.00307400443, O=15.99491461957)


def design(key, *samples):
    return dict(mode="单步衍生化", steps=[dict(reagent_id=key)], targets=[
        dict(id=str(i), name="test", smiles=s, confirmed=True, valid=True) for i, s in enumerate(samples)])


@pytest.mark.parametrize("key,smiles,counts,full", [
    (ACID, "NC(CO)C(=O)O", [1], "C9H12N4O4"),
    (ACID, "C[C@@H](O)[C@H](N)C(=O)O", [1], "C10H14N4O4"),
    (ACID, TYR, [1], "C15H16N4O4"),  # C9H11NO3 + C6H7N3O2 - H2O
    (ACID, "O=C(O)CCC(=O)O", [1, 2], "C16H16N6O6"),
    (ACID, "O=C(O)CC(O)C(=O)O", [1, 1, 2], "C16H16N6O7"),
    (ACID, CIT, [1, 1, 2, 2, 3], "C24H23N9O10"),
    (ACID, "NC(CCC(=O)O)C(=O)O", [1, 1, 2], "C17H19N7O6"),
    (ACID, PYR, [1, 1, 2], "C15H14N6O5"),
    (ACID, "O=CC(=O)O", [1, 1, 2], "C14H12N6O5"),
    (ACID, "O=C(O)CCC(=O)C(=O)O", [1, 1, 1, 2, 2, 2, 3], "C23H21N9O8"),
    (BZ, "NCCCC(=O)O", [1], "C11H13NO3"),
    (BZ, "O=C([O-])C1CCC[NH2+]1", [1], "C12H13NO3"),
    (BZ, TYR, [1, 1, 2], "C23H19NO5"),
    (BZ, LYS, [1, 1, 2], "C20H22N2O4"),
    (BZ, "NCCc1ccc(O)c(O)c1", [1, 1, 1, 2, 2, 2, 3], "C29H23NO5"),
])
def test_independent_products_and_ions(key, smiles, counts, full):
    rows = predict_design(design(key, smiles), load_reaction_rules())
    assert [len(r["site_indices"]) for r in rows] == counts
    assert len({r["smiles"] for r in rows}) == len({r["id"] for r in rows}) == len(rows)
    assert rows[-1]["formula"] == full
    assert sum(len(r["site_alternatives"]) for r in rows) == 2**counts[-1] - 1
    for row in rows:
        assert row["evidence_level"] == "C" and row["input_smiles"] == smiles
        assert len(row["byproducts"]) == len(row["site_indices"])
        mass = sum(WEIGHT[e]*int(n or 1) for e, n in re.findall(r"([CHNO])([0-9]*)", row["formula"]))
        assert row["exact_mass"] == pytest.approx(mass, abs=1e-7)
        ions = {a["adduct"]: a["mz"] for a in row["adducts"]}
        for sign, label in [(1, "[M+H]+"), (-1, "[M-H]-")]:
            assert ions[label] == pytest.approx(mass + sign*1.0072764665789, abs=1e-7)


def test_graphs_regioisomers_and_stereo():
    rules = load_reaction_rules()
    nph = "NNc1cc([N+](=O)[O-])ccc1"
    for reagent, sample, expected in [
        (ACID, PYR, [f"CC(={nph})C(=O)O", f"CC(=O)C(=O){nph}", f"CC(={nph})C(=O){nph}"]),
        (ACID, "C[C@@H](O)[C@H]([NH3+])C(=O)[O-]", [f"C[C@@H](O)[C@H](N)C(=O){nph}"]),
        (BZ, LYS, ["O=C(c1ccccc1)NCCCCC(N)C(=O)O", "NCCCCC(NC(=O)c1ccccc1)C(=O)O",
                   "O=C(c1ccccc1)NCCCCC(NC(=O)c1ccccc1)C(=O)O"]),
        (BZ, "Oc1ccccc1", ["O=C(Oc1ccccc1)c1ccccc1"]),
    ]:
        rows = predict_design(design(reagent, sample), rules)
        assert [r["smiles"] for r in rows] == [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in expected]


@pytest.mark.parametrize("key", [ACID, BZ])
def test_scope(key):
    deny = ["CCO", "CC(=O)NCC(=O)O", "NCC(=O)OC", "CN(C)CC(=O)O", "NCC(=O)[O-].[Na+]",
            "NCC(=O)O.O", "NC(CS)C(=O)O", "[13CH3]C(N)C(=O)O", "NCC(=O)C(=O)O",
            "O=C(O)C(C(=O)O)(C(=O)O)C(=O)O", "NCC(N)C(N)CN", "[NH3+]CC(=O)O"]
    rows = predict_design(design(key, *deny), load_reaction_rules())
    assert len(rows) == len(deny)
    assert all(r["status"] == "不支持" and not r["smiles"] and "adducts" not in r for r in rows)


def test_limits_tampering_and_cache():
    rules = load_reaction_rules()
    rule = next(r for r in rules if r.reagent_id == ACID)
    with pytest.raises(ValueError, match="上限"):
        ReactionEngine().predict(PredictionRequest(smiles=CIT, rule_id=rule.id, max_products=4), rule)
    task, cache = design(ACID, PYR, "NC(CO)C(=O)O"), PredictionCache()
    rows = predict_design(task, rules, cache=cache)
    assert len(rows) == 4 and rows == predict_design(task, rules, cache=cache)
    rule.oxo.byproduct_smiles = ["CO"]
    bad, ok = predict_design(task, rules, cache=cache)
    assert not bad["smiles"] and bad["status"] == "规则校验失败"
    assert ok["formula"] == "C9H12N4O4"


def test_history_and_exports(tmp_path):
    legacy = tmp_path / "legacy.db"
    initialize_database(legacy).kw["bind"].dispose()
    folder = migrate_copy(legacy, tmp_path / "data", tmp_path / "backup")
    factory = initialize_database(folder / "database/derivms.db")
    rows = record_prediction(factory, design(ACID, CIT, "CCO"), load_reaction_rules(), load_adducts(), resumable=True)
    assert len(rows) == 6 and len({r["result_id"] for r in rows}) == 6
    assert resume_prediction(factory, rows[0]["run_id"]) == rows
    sheet = openpyxl.load_workbook(BytesIO(export_design(rows, False, "product"))).active
    assert sheet.max_row == 7 and "site_alternatives" in list(sheet.values)[0]
    with ZipFile(BytesIO(export_structure_bundle(rows, "product"))) as z:
        assert z.read("product_structures.sdf").count(b"$$$$") == 5


@pytest.mark.parametrize("key,sample,n", [(ACID, CIT, 5), (BZ, LYS, 3)])
def test_existing_workflow(tmp_path, monkeypatch, key, sample, n):
    factory = initialize_database(tmp_path / "ui.db")
    monkeypatch.setattr(common, "sessions", lambda: factory)
    ui = AppTest.from_file("app/pages/01_derivatization.py").run(timeout=30)

    def click(text):
        next(b for b in ui.button if b.label == text).click().run(timeout=30)
        assert not ui.exception

    ui.radio[0].set_value("直接输入 SMILES").run(timeout=30)
    next(a for a in ui.text_area if a.label == "SMILES").set_value(sample).run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    ui.selectbox(key="step_reagent_0").set_value(key).run(timeout=30)
    click("保存项目草稿")
    ui.run(timeout=30)
    click("恢复项目")
    click("生成规则预测产物")
    rows = ui.session_state["predictions"]
    assert len(rows) == n and len(set(ui.selectbox(key="preview_product").options)) == n
    ui.selectbox(key="preview_product").set_value(rows[-1]["id"]).run(timeout=30)
    assert not ui.exception
    assert any(f"标记数 · {len(rows[-1]['site_indices'])}" in v.value for v in ui.markdown)
    click("生成产物输出文件")
