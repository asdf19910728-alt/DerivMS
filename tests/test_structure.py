import pytest
from derivms.chemistry.structure_parser import parse_smiles
from derivms.chemistry.structure_validator import inspect_structure, structure_svg


def test_valid_structures(molecule):
    _, smiles, formula, _ = molecule
    info = inspect_structure(smiles)
    assert info.formula == formula
    assert info.inchi.startswith("InChI=1S/")
    assert len(info.inchikey) == 27
    assert "<svg" in structure_svg(smiles, True)


@pytest.mark.parametrize("value", ["", "not smiles", "C1CC", "C(C)(C)(C)(C)C", "*", "CCO trailing"])
def test_invalid_rejected(value):
    with pytest.raises(ValueError):
        parse_smiles(value)


def test_stereo_and_salt_preserved():
    assert inspect_structure("C[C@H](O)C(=O)O").inchikey != inspect_structure("C[C@@H](O)C(=O)O").inchikey
    salt = inspect_structure("[Cl-].[NH3+]CCCC[NH3+].[Cl-]")
    assert salt.formula == "C4H14Cl2N2"
    assert salt.warnings
