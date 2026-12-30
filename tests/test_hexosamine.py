import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


def test_acetamido_sugar_ring_opening():
    sample = "CC(=O)N[C@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O"
    product = "CC(=O)N[C@@H](C=NOC)[C@@H](O)[C@H](O)[C@H](O)CO"
    row, = predict("methoxy", sample)
    assert row["site_indices"] == [5] and row["formula"] == "C9H18N2O6"
    mass = 9 * 12 + 18 * 1.00782503223 + 2 * 14.00307400443 + 6 * 15.99491461957
    assert row["exact_mass"] == pytest.approx(mass, abs=1e-6, rel=0)
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(product))
    assert row["evidence_doi"] == "10.1021/acs.analchem.9b04582"
    assert "开链" in row["evidence_note"]
    assert not predict("3nph", sample)[0]["smiles"]


def test_no_free_amine_or_blocked_end():
    samples = ["NC1C(O)OC(CO)C(O)C1O", "CC(=O)NC1C(OC)OC(CO)C(O)C1O",
               "CCC(=O)NC1C(O)OC(CO)C(O)C1O", "CC(=O)NC1C(O)OC(CO)C(O)C1OC"]
    assert not any(r["smiles"] for r in predict("methoxy", *samples))
