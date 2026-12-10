import re
import pytest
from derivms.chemistry.exact_mass import calculate_mass
from derivms.chemistry.adduct_calculator import calculate_adducts, ELECTRON_MASS, PROTON_MASS

# Independent elemental sum using published isotope masses; no RDKit calls in oracle.
ISOTOPES = {"C": 12.0, "H": 1.00782503223, "N": 14.00307400443,
            "O": 15.99491461957, "P": 30.97376199842}


def test_exact_mass_independent(molecule):
    _, smiles, formula, _ = molecule
    expected = sum(ISOTOPES[element] * int(count or 1) for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula))
    actual = calculate_mass(smiles)
    assert actual["monoisotopic_mass"] == pytest.approx(expected, abs=2e-6)
    assert actual["average_molecular_weight"] != pytest.approx(expected, abs=1e-3)


def test_adduct_mass_and_charge():
    values = {r["adduct"]: r["mz"] for r in calculate_adducts("CC(O)C(=O)O")}
    neutral = 90.031694052
    assert values["[M+H]+"] == pytest.approx(neutral + 1.0072764665789, abs=1e-7)
    assert values["[M-H]-"] == pytest.approx(neutral - 1.0072764665789, abs=1e-7)
    assert values["[M+Na]+"] == pytest.approx(neutral + 22.989769282 - ELECTRON_MASS, abs=1e-7)
    assert values["[M+2H]2+"] == pytest.approx((neutral + 2 * PROTON_MASS) / 2, abs=1e-7)
    assert values["[M-2H]2-"] == pytest.approx((neutral - 2 * PROTON_MASS) / 2, abs=1e-7)


@pytest.mark.parametrize("smiles", ["[Na+]", "C[N+](C)(C)C", "[Cl-].[NH3+]CC"])
def test_charged_or_salt_adducts_rejected(smiles):
    with pytest.raises(ValueError):
        calculate_adducts(smiles)


def test_intrinsic_ion_mass_and_isotope():
    sodium = calculate_mass("[Na+]")
    assert sodium["mass_kind"] == "ion"
    assert sodium["monoisotopic_mass"] == pytest.approx(22.989769282 - ELECTRON_MASS, abs=1e-8)
    assert sodium["intrinsic_mz"] == sodium["monoisotopic_mass"]
    assert calculate_mass("[13CH4]")["monoisotopic_mass"] == pytest.approx(17.034654967, abs=1e-6)
