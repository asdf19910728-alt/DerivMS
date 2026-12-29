"""Ribose O-acetylation hypotheses, not claims about O/N selectivity."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("base,formula", [
    ("O=c1cc[nH]c(=O)n1", "C15H18N2O9"),
    ("Nc1ncnc2c1ncn2", "C16H19N5O7"),
    ("Nc1ccn({})c(=O)n1", "C15H19N3O8"),
])
def test_ribose_only(base, formula):
    if "{}" not in base:
        base += "{}"
    substrate = base.format("[C@@H]3O[C@H](CO)[C@@H](O)[C@H]3O")
    expected = base.format("[C@@H]3O[C@H](COC(C)=O)[C@@H](OC(C)=O)[C@H]3OC(C)=O")
    rows = predict("acetic_anhydride", substrate)
    assert len(rows) == 7 and all(set(r["inferred_group"].split("+")) == {"alcohol"} for r in rows)
    assert all("竞争" in r["evidence_note"] for r in rows)
    assert rows[-1]["formula"] == formula
    assert rows[-1]["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))


def test_no_broad_aromatic_amine_or_phosphate():
    rows = predict("acetic_anhydride", "Nc1ncccc1", "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)O)C(O)C1O")
    assert len(rows) == 2
    for row in rows:
        assert not row["smiles"] and row["status"] == "不支持"
