"""Acetylation with independent structural controls."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("s,groups", [
    ("O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", 5),
    ("O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12", 3),
])
def test_flavones(s, groups):
    rows = predict("acetic_anhydride", s)
    assert len(rows) == 2**groups - 1
    expected = s.replace("(O)", "(OC(C)=O)")
    assert rows[-1]["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(expected))
    assert rows[-1]["evidence_doi"] == "10.3390/molecules15074722"
    assert all("黄酮" in r["evidence_note"] for r in rows)


@pytest.mark.parametrize("s", [
    "OCC1OC(OC2C(O)C(O)OC(CO)C2O)C(O)C(O)C1O",
    "OCC1OC(OCC2OC(O)C(O)C(O)C2O)C(O)C(O)C1O",
    "OCC1OC(OC2(CO)OC(CO)C(O)C2O)C(O)C(O)C1O",
])
def test_full_only(s):
    row, = predict("acetic_anhydride", s)
    assert len(row["site_indices"]) == 8 and row["formula"] == "C28H38O19"
    assert row["exact_mass"] == pytest.approx(28*12+38*1.00782503223+19*15.99491461957, abs=1e-6, rel=0)
    assert "不枚举部分" in row["evidence_note"]
    assert row["evidence_doi"] == "10.1007/s10529-010-0468-5"


def test_no_spillover():
    rows = predict("acetic_anhydride", "OCC(O)C(O)C(O)C(O)C(O)CO", "OC1CCCCC1=O",
                   "OCC1OC(CC2C(O)C(O)OC(CO)C2O)C(O)C(O)C1O")
    assert len(rows) == 3 and all(r["status"] == "不支持" for r in rows)


def test_pentose_hexose_pair():
    row, = predict("acetic_anhydride", "OCC1OC(OC2C(O)C(O)OCC2O)C(O)C(O)C1O")
    assert len(row["site_indices"]) == 7 and row["formula"] == "C25H34O17"


def test_high_site_count_requires_disaccharide():
    rows = predict("acetic_anhydride", "NCC(O)C(O)C(O)C(O)C(O)CO",
                   "OCC(O)C(O)C(O)C(O)C(O)C(O)C(O)CO", "OCC1OC(O)C(O)C(O)C1C(O)C(O)CO")
    assert len(rows) == 3 and all(r["status"] == "不支持" for r in rows)
