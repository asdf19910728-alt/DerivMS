import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("sample,expected,kind", [
    ("OCC1(O)OC(CO)C(O)C1O", "OCC(=NOC)C(O)C(O)C(O)CO", "ketone"),
    ("OCC1(O)OC(COP(=O)(O)O)C(O)C1O", "OCC(=NOC)C(O)C(O)C(O)COP(=O)(O)O", "ketone"),
    ("OC1OC(COP(=O)(O)O)C(O)C(O)C1O", "CON=CC(O)C(O)C(O)C(O)COP(=O)(O)O", "aldehyde"),
    ("CC(=O)NC1C(O)OC(COP(=O)(O)O)C(O)C1O", "CON=CC(NC(C)=O)C(O)C(O)C(O)COP(=O)(O)O", "aldehyde"),
])
def test_open_end(sample, expected, kind):
    row, = predict("methoxy", sample)
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert row["inferred_group"] == kind and "开链" in row["evidence_note"]
    assert row["mass_delta"] == pytest.approx(12+3*1.00782503223+14.00307400443, abs=1e-6, rel=0)
    if "P" in sample:
        assert "保留磷酸单酯" in row["evidence_note"]
    if "N" in sample:
        assert row["formula"] == "C9H19N2O9P" and row["site_indices"] == [5]
        phosphate, = predict("3nph", sample)
        assert phosphate["inferred_group"] == "phosphate_monoester"
        assert "开链" not in phosphate["evidence_note"]


def test_only_neutral_c6_phosphate_extension():
    controls = ["CC(=O)NC1C(O)OC(CO)C(OP(=O)(O)O)C1O",
                "CC(=O)NC1C(O)OC(COP(=O)(O)OC)C(O)C1O",
                "CC(=O)NC1C(O)OC(COP(=O)(O)[O-])C(O)C1O",
                "CC(=O)NC1C(OC)OC(COP(=O)(O)O)C(O)C1O"]
    assert not any(r["smiles"] for r in predict("methoxy", *controls))


def test_non_monoesters_rejected_before_opening():
    for tail in ("OP(=O)(O)OC", "OP(=O)(OC)OC", "P(=O)(O)O"):
        row, = predict("methoxy", f"OC1OC(C{tail})C(O)C(O)C1O")
        assert row["status"] == "不支持" and not row["smiles"]
