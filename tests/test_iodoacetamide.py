import pytest
from rdkit import Chem

from derivms.functional_groups.detector import detect_groups
from tests.test_unified_3nph import predict


def test_iam_thiol_mass_and_stereo():
    for sample in ("N[C@@H](CS)C(=O)O", "[NH3+][C@@H](C[SH])C(=O)[O-]"):
        row, = predict("iodoacetamide", sample)
        assert row["site_indices"] == [3] and row["formula"] == "C5H10N2O3S"
        assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("N[C@@H](CSCC(N)=O)C(=O)O"))
        assert row["mass_delta"] == pytest.approx(57.02146372, abs=1e-7)
        ions = {a["adduct"]: a["mz"] for a in row["adducts"]}
        assert ions["[M+H]+"] == pytest.approx(179.048490, abs=1e-6)
        assert ions["[M-H]-"] == pytest.approx(177.033937, abs=1e-6)


def test_sulfur_selectivity():
    groups = detect_groups("CSCCS")
    assert groups["thiol"]["count"] == groups["thioether"]["count"] == 1
    assert predict("iodoacetamide", "CSCCS")[0]["site_indices"] == [4]
    assert {r["formula"] for r in predict("iodoacetamide", "SCCS")} == {"C4H9NOS2", "C6H12N2O2S2"}
    assert predict("iodoacetamide", "NC(CCC(=O)NC(CS)C(=O)NCC(=O)O)C(=O)O")[0]["formula"] == "C12H20N4O7S"
    controls = ["CSCCC(N)C(=O)O", "CSSC", "Sc1ccccc1", "CS(=O)C", "SCC=O", "SCC(S)C(S)CS"]
    assert not any(r["smiles"] for r in predict("iodoacetamide", *controls))


def test_iam_reference_and_scope_message():
    from derivms.reactions.reaction_registry import load_reaction_rules

    rule, = [r for r in load_reaction_rules() if r.id == "iodoacetamide_v1"]
    ref, = rule.substrates
    row, = predict(rule.reagent_id, ref["smiles"])
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(ref["product_reference"]))
    assert row["formula"] == ref["product_formula"] == "C5H10N2O3S"
    rejected, = predict(rule.reagent_id, "SCCOP(=O)(O)O")
    assert not rejected["smiles"] and "3NPH" not in rejected["reason"]
