"""ADR-0026 single-step structural and negative controls."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("s,formula", [
    ("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)O)C(O)C1O", "C16H19N8O8P"),
    ("O=c1ccn(C2OC(COP(=O)(O)O)C(O)C2O)c(=O)[nH]1", "C15H18N5O10P"),
    ("Nc1ccn(C2OC(COP(=O)(O)O)C(O)C2O)c(=O)n1", "C15H19N6O9P"),
    ("Nc1nc2c(ncn2C2OC(COP(=O)(O)O)C(O)C2O)c(=O)[nH]1", "C16H19N8O9P"),
])
def test_nucleotide(s, formula):
    row, = predict("3nph", s)
    assert row["formula"] == formula and row["inferred_group"] == "phosphate_monoester"
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(
        s.replace("P(=O)(O)O", "P(=O)(O)NNc3cccc([N+](=O)[O-])c3")))


def test_reducing_sugar_stereo_and_ester():
    a, b, ester = predict("3nph", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
                          "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "COC(=O)CCC(=O)O")
    expected = "O=[N+]([O-])c1cccc(NN=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO)c1"
    assert a["smiles"] == b["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert "开链" in a["evidence_note"] and a["formula"] == "C12H17N3O7"
    assert ester["formula"] == "C11H13N3O5" and ester["site_indices"] == [6]


def test_closed_controls():
    rows = predict("3nph", "COC1OC(CO)C(O)C(O)C1O", "OCC(O)C(O)C(O)C(O)CO", "OC1CCCO1",
                   "CC(=O)OC(=O)CC(=O)O", "OC1OC(O)C(O)C1O", "COP(=O)(O)OP(=O)(O)O")
    assert len(rows) == 6 and all(row["status"] == "不支持" for row in rows)


def test_dansyl_n_and_o():
    alanine, proline, *tyramine = predict("dansyl_no", "[NH3+]C(C)C(=O)[O-]", "O=C(O)C1CCCN1", "NCCc1ccc(O)cc1")
    assert alanine["formula"] == "C15H18N2O4S" and proline["formula"] == "C17H20N2O4S"
    assert alanine["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("CC(NS(=O)(=O)c1cccc2c(N(C)C)cccc12)C(=O)O"))
    assert [r["inferred_group"] for r in tyramine] == ["primary_amine", "phenol", "primary_amine+phenol"]
    assert tyramine[-1]["formula"] == "C32H33N3O5S2"
    assert all(not r["smiles"] for r in predict("dansyl_no", "CN(C)C", "CCO", "CC(N)=O"))
    assert not predict("dansyl", "CCN")[0]["smiles"]
    bpa = predict("dansyl_no", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1")[-1]
    assert bpa["literature_mz"] == "695.2244" and bpa["evidence_doi"] == "10.1021/acs.analchem.2c03461"


def test_fmoc():
    rows = predict("fmoc", "NCC(=O)O", "O=C(O)C1CCCN1", "CCN", "NC(=O)CC(N)C(=O)O")
    assert [r["formula"] for r in rows] == ["C17H15NO4", "C20H19NO4", "C17H17NO2", "C19H18N2O5"]
    assert rows[-1]["site_indices"] == [5]
    assert all(not r["smiles"] for r in predict("fmoc", "CN(C)C", "CCO", "CC(N)=O", "Oc1ccccc1"))


def test_methoxy():
    rows = predict("methoxy", "CC(C)=O", "C=O", "OCC1OC(O)(CO)C(O)C1O", "O=CC(O)COP(=O)(O)O")
    assert [r["formula"] for r in rows] == ["C4H9NO", "C2H5NO", "C7H15NO6", "C4H10NO6P"]
    assert rows[2]["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("CON=C(CO)C(O)C(O)C(O)CO"))
    assert rows[2]["inferred_group"] == "ketone" and "开链" in rows[2]["evidence_note"]
    assert not any(r["smiles"] for r in predict("methoxy", "CC(=O)O", "CC(N)=O", "CC(=O)OC", "CCO", "COC1OC(CO)C(O)C(O)C1O"))


def test_dansyl_workflow(tmp_path, monkeypatch):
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
    next(t for t in ui.text_area if t.label == "SMILES").set_value("NC(C)C(=O)O").run(timeout=30)
    click("读取并校验结构")
    ui.checkbox(key="structure_confirm").check().run(timeout=30)
    click("确认结构，选择反应模式")
    click("配置每步试剂")
    control = ui.selectbox(key="step_reagent_0")
    for name in ("丹磺酰氯（DnsCl）", "FMOC-Cl", "甲氧胺（MeOX）"):
        assert control.options.count(name) == 1
    control.set_value("dansyl_no").run(timeout=30)
    click("生成规则预测产物")
    assert ui.session_state["predictions"][0]["formula"] == "C15H18N2O4S"
    ui.radio(key="reaction_mode").set_value("连续衍生化").run(timeout=30)
    ui.selectbox(key="step_reagent_1").set_value("fmoc").run(timeout=30)
    ui.text_input(key="step_condition_1").set_value("second").run(timeout=30)
    ui.radio(key="reaction_mode").set_value("单步衍生化").run(timeout=30)
    assert ui.selectbox(key="step_reagent_0").value == "dansyl_no"
    assert len(ui.session_state["design"]["steps"]) == 1
    ui.radio(key="reaction_mode").set_value("连续衍生化").run(timeout=30)
    assert ui.selectbox(key="step_reagent_1").value == "fmoc"
    assert ui.text_input(key="step_condition_1").value == "second"


def test_explicit_hydrogen_and_inferred_atom_maps():
    from derivms.chemistry.adduct_calculator import calculate_adducts

    for implicit, explicit in [("N", "[H]N([H])[H]"), ("CCO", "[H]OC([H])([H])C")]:
        assert calculate_adducts(implicit) == calculate_adducts(explicit)
    for key, substrate in [("pfbha", "CCCCC(C)=O"), ("3nph_edc", "CC(C)C(=O)O")]:
        row, = predict(key, substrate)
        assert row["smiles"] and row["inferred_group"]
        for smiles in [row["smiles"], *row["byproducts"]]:
            assert all(a.GetAtomMapNum() == 0 for a in Chem.MolFromSmiles(smiles).GetAtoms())


def test_no_fallback_fragment():
    from derivms.reactions.site_products import _edit
    from derivms.reactions.site_scope import Site

    with pytest.raises(ValueError, match="未登记"):
        _edit(Chem.MolFromSmiles("CN"), Site(1, "primary_amine"), "unknown")
    for key, s in [("3nph", "OC1OC(CO)C(O)C(O)C1O"), ("dnph", "CC=O"),
                   ("dansyl_no", "CN"), ("fmoc", "CN"), ("methoxy", "CC=O")]:
        row, = predict(key, s)
        assert row["smiles"] and ":" not in row["smiles"]


@pytest.mark.parametrize("key", ["benzoyl_chloride", "dansyl_no"])
def test_terminal_phenol_after_protected_oxygen_matches(key):
    left, right = predict(key, "O=C(O)C(O)C(O)Cc1ccc(O)cc1", "Oc1ccc(CC(O)C(O)C(=O)O)cc1")
    assert left["smiles"] and left["smiles"] == right["smiles"]
    assert left["inferred_group"] == "phenol" and right["site_indices"] == [0]
    assert len(left["byproducts"]) == 1
