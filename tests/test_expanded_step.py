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
