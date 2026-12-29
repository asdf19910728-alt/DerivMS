"""Independent 1,N6-ethenoadenosine connectivity and phosphate retention."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("n", range(4))
@pytest.mark.parametrize("sugar", ["[C@@H](O)[C@H]1O", "[C@@H](O)C1"])
def test_adenylate(n, sugar):
    ribose = "[C@@H]1O[C@H](CO"+"P(=O)(O)O"*n+")"+sugar
    substrate = "Nc1ncnc2c1ncn2"+ribose
    row, = predict("chloroacetaldehyde", substrate)
    expected = "C1=CN2C=NC3=C(C2=N1)N=CN3"+ribose
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert row["bridge_indices"] == [2, 0] and row["site_indices"] == [0]
    assert row["mass_delta"] == pytest.approx(24, abs=1e-7, rel=0)
    assert row["byproducts"] == ["Cl", "O"]
    if n == 3 and sugar.endswith("1O"):
        assert row["formula"] == "C12H16N5O13P3"
        assert not predict("3nph", substrate)[0]["smiles"]


def test_invalid_base_and_chain():
    base = "Nc1ncnc2c1ncn2C1OC(CO{})C(O)C1O"
    rows = predict("chloroacetaldehyde", "Nc1ncnc2c1nc[nH]2", "Nc1ccn(C2OC(CO)C(O)C2O)c(=O)n1",
                   base.format("P(=O)(O)O"*4), base.format("P(=O)(O)[O-]"), "Nc1ccccc1")
    assert len(rows) == 5 and all(r["status"] == "不支持" for r in rows)
