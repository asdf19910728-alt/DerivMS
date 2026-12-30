from rdkit import Chem

from tests.test_unified_3nph import predict


def test_single_end_keeps_bridge_and_stereo():
    for link in ("OC2C(O)C(O)OC(CO)C2O", "OCC2OC(O)C(O)C(O)C2O"):
        sugar = f"OCC1O[C@H]({link})C(O)C(O)C1O"
        mol = Chem.MolFromSmiles(sugar)
        for order in (list(range(23)), list(reversed(range(23)))):
            sample = Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)
            row, = predict("methoxy", sample)
            assert row["formula"] == "C13H25NO11"
            end, = row["site_indices"]
            atom = Chem.MolFromSmiles(sample).GetAtomWithIdx(end)
            assert any(n.GetAtomicNum() == 8 and n.GetTotalNumHs() for n in atom.GetNeighbors())
            product = Chem.MolFromSmiles(row["smiles"])
            assert product.GetRingInfo().NumRings() == 1
            assert product.HasSubstructMatch(Chem.MolFromSmarts("[CH]=NOC"))
            assert "@" in row["smiles"] and "开链" in row["evidence_note"]
        assert not predict("3nph", sugar)[0]["smiles"]


def test_no_oxime_without_free_end():
    samples = ["OCC1OC(OC2(CO)OC(CO)C(O)C2O)C(O)C(O)C1O",
               "OCC1OC(OC2OC(CO)C(O)C(O)C2O)C(O)C(O)C1O", "OCC(O)C(O)C(O)C(O)CO"]
    assert not any(r["smiles"] for r in predict("methoxy", *samples))
    assert "C18H26O12" in {r["formula"] for r in predict("acetic_anhydride", samples[-1])}
