import pytest

from derivms.functional_groups.patterns import load_patterns
from derivms.reactions import reaction_registry as registry
from derivms.rule_yaml import load_rule_yaml


@pytest.mark.parametrize("key", ["version: 1", "  version: 1", "  reagent_id: fmoc", "    smiles: NCC(=O)O"])
def test_duplicate_fields_rejected_before_prediction(tmp_path, monkeypatch, key):
    original = (registry.ROOT / "rules/reactions/fmoc.yaml").read_text("utf8")
    assert key in original.splitlines()
    raw = original.replace(key, key.replace("version: 1", "version: 2") + "\n" + key, 1).encode()
    target = tmp_path / "rules/reactions/fmoc.yaml"
    target.parent.mkdir(parents=True)
    target.write_bytes(raw)
    monkeypatch.setattr(registry, "ROOT", tmp_path)
    with pytest.raises(ValueError, match="重复"):
        registry.load_reaction_rules()
    assert target.read_bytes() == raw


def test_ambiguous_metadata(tmp_path, monkeypatch):
    directory = tmp_path / "rules"
    directory.mkdir()
    monkeypatch.setattr(registry, "ROOT", tmp_path)
    path = directory / "reagents.yaml"
    path.write_text("reagents: [{id: a, id: b}]", encoding="utf8")
    with pytest.raises(ValueError, match="重复"):
        registry.list_reagents()
    path.write_text("groups: [{anchor: 0, anchor: 1}]", encoding="utf8")
    with pytest.raises(ValueError, match="重复"):
        load_patterns(path)
    with pytest.raises(ValueError, match="重复"):
        load_rule_yaml("base: &a {version: 2}\nrule: {<<: *a, version: 1}")
