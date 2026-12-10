from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from derivms.chemistry.structure_parser import parse_smiles


def calculate_mass(smiles: str) -> dict:
    mol = parse_smiles(smiles)
    charge = Chem.GetFormalCharge(mol)
    mass = rdMolDescriptors.CalcExactMolWt(mol)
    return {
        "monoisotopic_mass": mass,
        "average_molecular_weight": Descriptors.MolWt(mol),
        "formal_charge": charge,
        "mass_kind": "neutral" if charge == 0 else "ion",
        "intrinsic_mz": mass / abs(charge) if charge else None,
        "fragment_count": len(Chem.GetMolFrags(mol)),
    }
