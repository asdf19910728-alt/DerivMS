import pytest
from rdkit import Chem

from tests.test_unified_3nph import load_reaction_rules, predict, predict_design, task


@pytest.mark.parametrize("sample", ["NCC(=O)CCC(=O)O", "NCC(=O)c1ccccc1", "N1CCC(=O)CC1"])
def test_fmoc_amino_ketone(sample):
    row, = predict("fmoc", sample)
    assert row["site_indices"] == [0] and "竞争" in row["evidence_note"]
    assert row["mass_delta"] == pytest.approx(15*12+10*1.00782503223+2*15.99491461957, abs=1e-6, rel=0)
    assert Chem.MolFromSmiles(row["smiles"]).HasSubstructMatch(Chem.MolFromSmarts("[#6]C(=O)[#6]"))


def test_fmoc_salt_and_competition():
    design = task("fmoc", "[Cl-].[NH3+]CC(=O)C", "NCC(=O)C")
    rules = load_reaction_rules()
    assert not predict_design(design, rules)[0]["smiles"]
    design["steps"][0]["allow_hydrochloride"] = True
    salt, neutral = predict_design(design, rules)
    assert salt["site_indices"] == [1] and salt["smiles"] == neutral["smiles"]
    assert not any(r["smiles"] for r in predict("fmoc", "NCC=O", "NCC(=O)CN", "NCC(=O)CC(=O)C"))


@pytest.mark.parametrize("sample", ["NCCc1cnc[nH]1", "NCCc1c[nH]c2ccccc12", "NCC(=O)NCC(N)=O", "NCC1CCNC1=O"])
def test_side_chain_amine_only(sample):
    row, = predict("benzoyl_chloride", sample)
    expected = Chem.MolFromSmiles("O=C(c1ccccc1)" + sample)
    assert row["site_indices"] == [0] and row["smiles"] == Chem.MolToSmiles(expected)
    assert "竞争" in row["evidence_note"] or "酰胺" in row["evidence_note"]


def test_oxide_retains_charge():
    for key in ("fmoc", "benzoyl_chloride", "methoxy"):
        for row in predict(key, "C[N+](C)(C)[O-]", "NCC[N+](C)(C)[O-]", "CC(=O)c1cccc[n+]1[O-]"):
            assert not row["smiles"] and "氧化物" in row["reason"]


def test_benzoyl_reference_and_spectators():
    rule, = [r for r in load_reaction_rules() if r.generalization == "benzoyl_v1"]
    ref, = rule.substrates
    row, = predict("benzoyl_chloride", ref["smiles"])
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(ref["product_reference"]))
    assert row["formula"] == ref["product_formula"] == "C11H13NO3"
    assert row["site_indices"] == [0] and "literature_mz" not in row
    with pytest.raises(ValueError, match="首要文献"):
        rule.model_copy(update={"doi": list(reversed(rule.doi))}).check_scope()
    controls = ["CC(N)=O", "c1cc[nH]c1", "CC(=O)O"]
    assert not any(r["smiles"] for r in predict("benzoyl_chloride", *controls))
    histamine, ethanolamine = predict("benzoyl_chloride", "NCCc1cnc[nH]1", "NCCO")
    assert histamine["evidence_doi"] == "10.1016/j.talanta.2009.02.001"
    assert "环氮" in histamine["evidence_note"]
    assert "脂肪醇羟基未枚举" in ethanolamine["evidence_note"]
    assert ethanolamine["site_indices"] == [0]
