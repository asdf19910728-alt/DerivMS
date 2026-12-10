import pytest

# Explicit test fixtures, never imported into the user's compound library.
MOLECULES = [
    ("lactic_acid", "C[C@H](O)C(=O)O", "C3H6O3", {"carboxyl": 1, "alcohol": 1}),
    ("malic_acid", "O=C(O)C[C@H](O)C(=O)O", "C4H6O5", {"carboxyl": 2, "alcohol": 1}),
    ("citric_acid", "O=C(O)CC(O)(CC(=O)O)C(=O)O", "C6H8O7", {"carboxyl": 3, "alcohol": 1}),
    ("pyruvic_acid", "CC(=O)C(=O)O", "C3H4O3", {"carboxyl": 1, "ketone": 1}),
    ("tyrosine", "N[C@@H](Cc1ccc(O)cc1)C(=O)O", "C9H11NO3", {"carboxyl": 1, "primary_amine": 1, "phenol": 1}),
    ("cyclic_glucose", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "C6H12O6", {"alcohol": 5}),
    ("spermine_free_base", "NCCCNCCCCNCCCN", "C10H26N4", {"primary_amine": 2, "secondary_amine": 2}),
    ("ATP_free_acid", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O", "C10H16N5O13P3", {"aromatic_amine": 1, "alcohol": 2, "phosphate_monoester": 1, "phosphoanhydride": 2}),
]


@pytest.fixture(params=MOLECULES, ids=[r[0] for r in MOLECULES])
def molecule(request):
    return request.param
