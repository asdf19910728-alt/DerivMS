from pydantic import BaseModel
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from derivms.chemistry.structure_parser import parse_smiles
from derivms.chemistry.exact_mass import calculate_mass


class StructureInfo(BaseModel):
    input_smiles: str
    canonical_smiles: str
    isomeric_smiles: str
    formula: str
    exact_mass: float
    average_mass: float
    formal_charge: int
    inchi: str
    inchikey: str
    stereo: list[tuple[int, str]]
    warnings: list[str]


def inspect_structure(smiles: str) -> StructureInfo:
    mol = parse_smiles(smiles)
    mass = calculate_mass(smiles)
    stereo = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    warnings = []
    if mass["fragment_count"] > 1:
        warnings.append("多组分结构/盐型：保留全部组分；总质量不等于待测有机离子 m/z。")
    if mass["formal_charge"]:
        warnings.append("结构具有形式电荷；单同位素质量为该离子的质量，已包含电子质量校正。")
    if any(label == "?" for _, label in stereo):
        warnings.append("存在未指定手性中心，请确认立体化学。")
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        warnings.append("结构含自由基；待人工确认。")
    return StructureInfo(input_smiles=smiles, canonical_smiles=Chem.MolToSmiles(mol, isomericSmiles=False),
                         isomeric_smiles=Chem.MolToSmiles(mol, isomericSmiles=True),
                         formula=rdMolDescriptors.CalcMolFormula(mol),
                         exact_mass=mass["monoisotopic_mass"], average_mass=mass["average_molecular_weight"],
                         formal_charge=mass["formal_charge"], inchi=Chem.MolToInchi(mol),
                         inchikey=Chem.MolToInchiKey(mol), stereo=stereo, warnings=warnings)


def structure_svg(smiles: str, atom_indices: bool = False) -> str:
    mol = parse_smiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DSVG(680, 320)
    drawer.drawOptions().addAtomIndices = atom_indices
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()
