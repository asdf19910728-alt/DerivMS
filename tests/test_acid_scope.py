"""Selective acid labelling with coexisting neutral guanidine."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("s,formula", [
    ("N=C(N)NCCC(=O)O", "C10H14N6O3"),
    ("CN=C(N)NCCC(=O)O", "C11H16N6O3"),
    ("NC(=N)N(C)CC(=O)O", "C10H14N6O3"),
])
def test_guanidino_acid(s, formula):
    row, = predict("3nph", s)
    assert row["inferred_group"] == "carboxyl" and row["formula"] == formula
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(s[:-1] + "NNc1cccc([N+](=O)[O-])c1"))
    assert row["evidence_level"] == "C"


def test_competing_sites_and_old_scope():
    rows = predict("3nph", "N=C(N)NCCC(N)C(=O)O", "N=C(N)NCC=O", "NC(=N)N", "N=C(N)NCCC(=O)[O-]")
    assert len(rows) == 4
    for row in rows:
        assert row["status"] == "不支持" and not row["smiles"]
    assert not predict("3nph_edc", "N=C(N)NCCC(=O)O")[0]["smiles"]
