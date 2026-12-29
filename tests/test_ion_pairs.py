"""Formal proton exchange preserves graph identity outside the selected site."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("tail", ["CC(=O)", "CCC(=O)", "C[C@H](O)C(=O)"])
def test_tertiary_acids(tail):
    ion, neutral = predict("3nph", "C[NH+](C)"+tail+"[O-]", "CN(C)"+tail+"O")
    expected = "CN(C)"+tail+"NNc1cccc([N+](=O)[O-])c1"
    assert ion["smiles"] == neutral["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert ion["adducts"] == neutral["adducts"]
    assert "质子转移" in ion["evidence_note"] and ion["inferred_group"] == "carboxyl"


@pytest.mark.parametrize("key", ["fmoc", "dansyl_no", "acetic_anhydride"])
@pytest.mark.parametrize("chain", ["CCCNC(N)=[NH2+]", "CC[NH+](C)C"])
def test_only_free_nitrogen(key, chain):
    ion = "N[C@@H]("+chain+")C(=O)[O-]"
    neutral = ion.replace("[NH2+]", "N").replace("[NH+]", "N").replace("[O-]", "O")
    a, b = predict(key, ion, neutral)
    assert a["site_indices"] == [0] and a["smiles"] == b["smiles"] and "@" in a["smiles"]


def test_permanent_ions_and_phosphate_boundary():
    chain = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO{})[C@@H](O)[C@H]1O"
    rows = predict("3nph", "C[N+](C)(C)CC(=O)[O-]", "C[N+](C)(C)[O-]",
                   *(chain.format("P(=O)(O)O"*n) for n in (2, 3)))
    assert len(rows) == 4 and all(r["status"] == "不支持" for r in rows)
    assert all("P-O-P" in r["reason"] for r in rows[2:])
    independent = predict("3nph", "O=P(O)(O)OCCCOP(=O)(O)O")
    # C3H10O8P2 + 2 (C6H7N3O2 - H2O)
    assert independent[-1]["formula"] == "C15H20N6O10P2"
    assert independent[-1]["exact_mass"] == pytest.approx(
        15*12 + 20*1.00782503223 + 6*14.00307400443 + 10*15.99491461957 + 2*30.97376199842,
        abs=1e-6, rel=0)
    assert len(independent[-1]["site_indices"]) == 2
