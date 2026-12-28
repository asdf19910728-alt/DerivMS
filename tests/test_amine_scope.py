"""Free amine vs coexisting nitrogens. ADR-0028."""
import pytest
from rdkit import Chem

from tests.test_unified_3nph import predict


@pytest.mark.parametrize("key", ["fmoc", "dansyl_no"])
@pytest.mark.parametrize("s", [
    "NCCNC(N)=N", "NCCNC(N)=O", "NCCN(C)C", "NCCc1cnc[nH]1",
    "N[C@@H](CCCNC(N)=N)C(=O)O", "N[C@@H](CCCNC(N)=O)C(=O)O",
])
def test_only_free_amine(key, s):
    row, = predict(key, s)
    assert row["site_indices"] == [0] and row["inferred_group"] == "primary_amine"
    tail = "C(=O)OCC1c2ccccc2-c2ccccc21" if key == "fmoc" else "S(=O)(=O)c1cccc2c(N(C)C)cccc12"
    assert row["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("N(" + tail + ")" + s[1:]))
    assert row["evidence_level"] == "C"


@pytest.mark.parametrize("key", ["fmoc", "dansyl_no"])
def test_no_free_amine(key):
    for row in predict(key, "NC(N)=O", "NC(N)=N", "CN(C)C", "c1cnc[nH]1", "NCC[N+](C)(C)C"):
        assert row["status"] == "不支持" and not row["smiles"]
