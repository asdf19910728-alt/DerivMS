from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from derivms.chemistry.structure_parser import parse_smiles


def molecular_formula(smiles: str) -> str:
    return CalcMolFormula(parse_smiles(smiles))
