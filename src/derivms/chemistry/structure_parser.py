from rdkit import Chem, rdBase


def parse_smiles(smiles: str) -> Chem.Mol:
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("请输入非空 SMILES。")
    if len(smiles) > 20000:
        raise ValueError("SMILES 超过本地交互限制。")
    params = Chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles.strip(), params)
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError("RDKit 无法校验该 SMILES；原始输入保留，不能作为正式结构。")
    if any(a.GetAtomicNum() == 0 or a.HasQuery() for a in mol.GetAtoms()):
        raise ValueError("不接受通配原子或查询结构作为确定分子。")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol
