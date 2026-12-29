"""Preserve the organic +1 ion and original heavy-atom numbering."""
from dataclasses import replace

import pytest
from rdkit import Chem

from derivms.chemistry.adduct_calculator import load_adducts
from tests.test_unified_3nph import PredictionCache, load_reaction_rules, task, predict, predict_design


def test_chloride_is_not_a_hydrochloride():
    base = "C[N+](C)(C)CCO"
    data = task("acetic_anhydride", base, "[Cl-]."+base, base+".[Cl-]", "CCO")
    cache, rules, ions = PredictionCache(), load_reaction_rules(), load_adducts()
    for snapshot in (ions, replace(ions, ions=ions.ions[:1])):
        cation, first, last, alcohol = predict_design(data, rules, cache=cache, adducts=snapshot)
        assert [r["site_indices"] for r in (cation, first, last)] == [[6], [7], [6]]
        assert cation["formula"] == "C7H16NO2+"
        for row in (cation, first, last):
            assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles(base+"C(C)=O"))
            ion, = row["adducts"]
            assert ion["adduct"] == "[M]+"
            assert ion["mz"] == pytest.approx(146.117555, rel=0, abs=1e-6)
            assert "质子转移" not in row["evidence_note"]
        assert first["spectator_ions"] == last["spectator_ions"] == ["[Cl-]"]
        assert first["mass_delta"] == pytest.approx(cation["mass_delta"] - 34.96940126, abs=1e-6, rel=0)
        assert alcohol["adducts"][0]["adduct"] == "[M+H]+"


def test_quaternary_alcohol_scope():
    base = "CC[N+](C)(C)CCCO"
    good, = predict("acetic_anhydride", base)
    assert good["formula"] == "C9H20NO2+"
    denied = predict("acetic_anhydride", base+".[Br-]", base+".[Cl-].O", base+".[Cl-].[Cl-]",
                     "C[N+](C)(CCO)CCO", "C[N+](C)(C)CC(O)C", "C[N+](C)(C)[O-]")
    assert len(denied) == 6 and all(r["status"] == "不支持" for r in denied)


def test_neutral_custom_label_is_not_an_intrinsic_cation():
    data = task("acetic_anhydride", "CCO", "C[N+](C)(C)CCO")
    cache, rules, ions = PredictionCache(), load_reaction_rules(), load_adducts()
    custom = replace(ions, sha256="custom", ions=(("[M]+", 1, 0.0),))
    first = predict_design(data, rules, cache=cache, adducts=custom)
    assert first[0]["adducts"][0]["adduct"] == "[M]+"
    refreshed = predict_design(data, rules, cache=cache, adducts=ions)
    assert refreshed == predict_design(data, rules, cache=PredictionCache(0), adducts=ions)
    assert refreshed[1]["adducts"] == first[1]["adducts"]
