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
