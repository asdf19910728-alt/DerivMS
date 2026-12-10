import yaml
from rdkit import Chem
from derivms.config import ROOT
from derivms.chemistry.structure_parser import parse_smiles
from derivms.chemistry.exact_mass import calculate_mass

# CODATA 2022, atomic mass units. Neutral atom masses come from RDKit isotope tables.
ELECTRON_MASS = 0.0005485799090441
PROTON_MASS = 1.0072764665789


def calculate_adducts(smiles: str) -> list[dict]:
    mol = parse_smiles(smiles)
    if Chem.GetFormalCharge(mol) or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("带电结构或多组分盐不能套用中性 M 的加合离子公式；请确认离子化组分。")
    mass = calculate_mass(smiles)["monoisotopic_mass"]
    pt = Chem.GetPeriodicTable()
    shifts = {"proton": PROTON_MASS, "minus_proton": -PROTON_MASS,
              "two_protons": 2 * PROTON_MASS, "minus_two_protons": -2 * PROTON_MASS,
              "sodium_ion": pt.GetMostCommonIsotopeMass(11) - ELECTRON_MASS,
              "potassium_ion": pt.GetMostCommonIsotopeMass(19) - ELECTRON_MASS}
    rules = yaml.safe_load((ROOT / "rules/adducts.yaml").read_text(encoding="utf-8"))
    hydrogen_count = sum(a.GetTotalNumHs() for a in mol.GetAtoms())
    result = []
    for rule in rules["adducts"]:
        if rule["charge"] < 0 and hydrogen_count < abs(rule["charge"]):
            continue
        result.append({"adduct": rule["name"], "charge": rule["charge"],
                       "mz": (mass + shifts[rule["addition"]]) / abs(rule["charge"]),
                       "status": "仅理论质量，未判断离子形成能力"})
    return result
