"""Single N-xanthylation and equivalent urea nitrogens."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("tail", ["C", "C=C", "CC", "C(C)C", "c1ccccc1", "c1cccnc1", "NC", "NCC"])
def test_amide_family(tail):
    row, = predict("xanthydrol", "NC(=O)"+tail)
    expected = "C3(NC(=O)"+tail+")c2ccccc2Oc2ccccc23"
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert row["site_indices"] == [0] and row["byproducts"] == ["O"]
    assert row["mass_delta"] == pytest.approx(13*12 + 8*1.00782503223 + 15.99491461957, abs=1e-6, rel=0)
    assert row["evidence_doi"].startswith("10.1016" if tail.startswith("N") else "10.1080")


def test_urea_one_tag_only():
    row, = predict("xanthydrol", "[NH2]C(N)=O")
    assert row["site_alternatives"] == [[0], [2]] and row["formula"] == "C14H12N2O2"
    rejected = predict("xanthydrol", "NC(=O)OC", "CC(=O)NC", "NCC(N)=O", "NC(=O)CC(N)=O",
                       "NNC(N)=O", "NC(=O)NC1NC(=O)NC1=O", "NC(N)=N")
    assert len(rejected) == 7 and all(r["status"] == "不支持" for r in rejected)
