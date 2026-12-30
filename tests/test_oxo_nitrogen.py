from rdkit import Chem

from tests.test_unified_3nph import predict


def test_carbonyl_next_to_nitrogen_context():
    for sample, expected in [("CC(=O)c1ccccn1", "CC(=NOC)c1ccccn1"),
                             ("NC(=O)CC=O", "NC(=O)CC=NOC"),
                             ("CC(=O)CC(=O)N(C)C", "CC(=NOC)CC(=O)N(C)C")]:
        row, = predict("methoxy", sample)
        assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
        assert "不作靶点" in row["evidence_note"] and len(row["site_indices"]) == 1


def test_no_amine_oxide_or_free_amine():
    controls = ["NC(=O)c1ccccn1", "CN(C)C(=O)C", "CC(=O)c1cccc[n+]1[O-]",
                "C[N+](C)([O-])CC=O", "NCC=O", "CC(=O)c1cc[nH]c1"]
    assert not any(r["smiles"] for r in predict("methoxy", *controls))
    assert not predict("dnph", "NC(=O)CC=O")[0]["smiles"]
