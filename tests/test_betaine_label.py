"""A butyl ester of a betaine has a permanent positive charge."""
from dataclasses import replace

import pytest
from rdkit import Chem

from derivms.chemistry.adduct_calculator import load_adducts
from tests.test_unified_3nph import PredictionCache, load_reaction_rules, task, predict, predict_design


@pytest.mark.parametrize("chain", ["C", "CC", "CCC", "CC(O)C", "C[C@H](O)C", "CC(C)CC"])
def test_permanent_ion(chain):
    start = "C[N+](C)(C)"+chain+"C(=O)"
    row, = predict("butanol", start+"[O-]")
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(start+"OCCCC"))
    assert row["byproducts"] == ["O", "[Cl-]"]
    ion, = row["adducts"]
    assert ion["adduct"] == "[M]+" and ion["mz"] == row["exact_mass"] and ion["charge"] == 1
    if chain == "C":
        mass = 9*12 + 20*1.00782503223 + 14.00307400443 + 2*15.99491461957 - 0.000548579909
        assert ion["mz"] == pytest.approx(mass, abs=1e-6, rel=0)


def test_cache_switch_and_invalid_ions():
    design = task("butanol", "C[N+](C)(C)CC(=O)[O-]", "[Cl-].C[N+](C)(C)CCO", "C[N+](C)(C)[O-]",
                  "CN(C)CC(=O)O", "C[N+](C)(C)CC(OC(C)=O)CC(=O)[O-]", "C[N+](C)(C)CC(=O)O")
    cache, rules, ions = PredictionCache(), load_reaction_rules(), load_adducts()
    for snapshot in (ions, replace(ions, ions=ions.ions[:1])):
        first, *rest = predict_design(design, rules, cache=cache, adducts=snapshot)
        assert first["adducts"][0]["adduct"] == "[M]+"
        assert len(rest) == 5 and all(r["status"] == "不支持" for r in rest)


@pytest.mark.parametrize("key,s", [
    ("butanol", "C[N+](C)(C)C.CC(=O)[O-]"),
    ("butanol", "C[N+](C)(C)CC(=O)[O-].CCO"),
    ("xanthydrol", "NC(=O)C.Cl"),
    ("chloroacetaldehyde", "Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O.O"),
])
def test_separate_fragments_rejected_at_both_boundaries(key, s):
    from derivms.reactions.site_scope import identify
    from derivms.reactions.group_inference import OutsideScope

    row, = predict(key, s)
    assert row["status"] == "不支持" and not row["smiles"]
    with pytest.raises(OutsideScope, match="单片段"):
        identify(Chem.MolFromSmiles(s), key+"_v1")


def test_reagent_atoms_cannot_come_from_an_internal_alcohol():
    row, = predict("butanol", "C[N+](C)(CCO)CC(=O)[O-]")
    expected = Chem.MolFromSmiles("C[N+](C)(CCO)CC(=O)OCCCC")
    assert row["smiles"] == Chem.MolToSmiles(expected)
    blocked, = predict("xanthydrol", "NC(=O)C(O)C")
    assert blocked["status"] == "不支持"
