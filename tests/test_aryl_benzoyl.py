"""Benzanilide and competing phenols without a substrate whitelist."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("aryl", ["c1ccccc1", "c1ccc(F)cc1", "c1ccc(C)cc1", "c1cccc2ccccc12"])
def test_benzanilides(aryl):
    row, = predict("benzoyl_chloride", "N"+aryl)
    expected = Chem.MolFromSmiles("O=C(c1ccccc1)N"+aryl)
    assert row["smiles"] == Chem.MolToSmiles(expected)
    assert row["inferred_group"] == "aromatic_amine" and row["site_indices"] == [0]
    assert row["evidence_doi"] == "10.1246/nikkashi.1979.631"
    assert "进一步" in row["evidence_note"]


def test_competition_and_exclusions():
    rows = predict("benzoyl_chloride", "Nc1ccc(O)cc1")
    assert [row["site_indices"] for row in rows] == [[0], [5], [0, 5]]
    assert rows[1]["evidence_doi"] == "10.1016/j.chroma.2024.464872"
    assert rows[-1]["formula"] == "C20H15NO3"
    rejected = predict("benzoyl_chloride", "Nc1ncccc1", "CNc1ccccc1", "CC(=O)Nc1ccccc1")
    assert len(rejected) == 3 and all(r["status"] == "不支持" for r in rejected)
