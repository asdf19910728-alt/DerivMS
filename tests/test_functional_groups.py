import pytest
from derivms.functional_groups.detector import detect_groups


def counts(smiles):
    return {k: v["count"] for k, v in detect_groups(smiles).items() if v["count"]}


def test_target_functional_groups(molecule):
    _, smiles, _, expected = molecule
    assert counts(smiles) == expected


@pytest.mark.parametrize("smiles, expected", [
    ("CC(=O)N", {"amide": 1}),
    ("N=C(N)NCCC", {"guanidine": 1}),
    ("CC(=N)N", {"amidine": 1}),
    ("NC(=O)N", {"urea": 1}),
    ("CN(C)C", {"tertiary_amine": 1}),
    ("C[N+](C)(C)C", {"quaternary_ammonium": 1}),
    ("C[N+](C)(C)[O-]", {"amine_oxide": 1}),
    ("Nc1ccccc1", {"aromatic_amine": 1}),
    ("COP(=O)(O)OC", {"phosphate_diester": 1}),
    ("[Cl-].[Cl-].[Cl-].[Cl-].[NH3+]CCC[NH2+]CCCC[NH2+]CCC[NH3+]", {"primary_amine": 2, "secondary_amine": 2}),
    ("OCC(O)CO", {"alcohol": 3}),
    ("O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", {"ketone": 1, "phenol": 5}),
])
def test_exclusions_and_sites(smiles, expected):
    assert counts(smiles) == expected
    for group in detect_groups(smiles).values():
        assert len(set(group["atom_indices"])) == group["count"]


def test_aromatic_lactam_not_a_ketone():
    assert detect_groups("O=c1cc[nH]c(=O)[nH]1")["ketone"]["count"] == 0
