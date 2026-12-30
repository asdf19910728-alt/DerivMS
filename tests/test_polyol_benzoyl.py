import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("sample,formula,n", [
    ("OC[C@H](O)[C@H](O)CO", "C32H26O8", 4),
    ("OCC(O)C(O)C(O)CO", "C40H32O10", 5),
    ("OC[C@@H](O)[C@H](O)[C@@H](O)[C@H](O)CO", "C48H38O12", 6),
    ("OC1C(O)C(O)C(O)C(O)C1O", "C48H36O12", 6),
])
def test_full_polyol(sample, formula, n):
    row, = predict("benzoyl_chloride", sample)
    assert row["formula"] == formula and row["byproducts"] == ["Cl"] * n
    assert row["mass_delta"] == pytest.approx(n*(7*12+4*1.00782503223+15.99491461957), abs=1e-6, rel=0)
    substrate = Chem.MolFromSmiles(sample)
    assert row["site_indices"] == [a.GetIdx() for a in substrate.GetAtoms() if a.GetAtomicNum() == 8]
    product = Chem.MolFromSmiles(row["smiles"])
    assert len(product.GetSubstructMatches(Chem.MolFromSmarts("OC(=O)c"))) == n
    assert len(Chem.FindMolChiralCenters(substrate)) == len(Chem.FindMolChiralCenters(product))
    assert "未确认取代数" in row["evidence_note"]


def test_no_unrelated_alcohol_or_sugar():
    controls = ["CCO", "OCC(O)CO", "OCC(O)C(O)C(O)C(O)C(O)CO", "OC1OC(CO)C(O)C(O)C1O",
                "OCC(O)(CO)CO", "OCC(O)CC(O)CO", "OCC(O)C(O)C(O)C(=O)O"]
    assert not any(r["smiles"] for r in predict("benzoyl_chloride", *controls))
    assert predict("benzoyl_chloride", "NCCO")[0]["inferred_group"] == "primary_amine"
