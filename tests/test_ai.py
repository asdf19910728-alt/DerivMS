import pytest
from pydantic import ValidationError
from derivms.ai.providers import ProviderConfig, create_provider
from derivms.ai.providers.base import AIProvider
from derivms.ai.knowledge.retrieval import build_local_tools
from derivms.ai import secrets
from derivms.database.crud import initialize_database
from derivms.compounds.compound_service import add_compound


@pytest.mark.parametrize("provider", ["openai", "deepseek", "compatible"])
def test_provider_contract_and_honest_state(provider):
    adapter = create_provider(ProviderConfig(provider=provider))
    assert isinstance(adapter, AIProvider)
    for operation in [lambda: adapter.chat([]), lambda: adapter.stream_chat([]), adapter.list_models, adapter.validate_connection]:
        with pytest.raises(NotImplementedError):
            operation()


@pytest.mark.parametrize("url", ["http://example.com", "https://user:secret@example.com", "https://api.example.com?key=secret"])
def test_provider_configuration_rejects_insecure_urls(url):
    with pytest.raises(ValidationError):
        ProviderConfig(base_url=url)


def test_config_cannot_store_key():
    with pytest.raises(ValidationError):
        ProviderConfig(api_key="secret")
    assert "key" not in str(ProviderConfig().model_dump())


def test_keys_environment_and_backend_rejection(monkeypatch):
    monkeypatch.setenv("DERIVMS_DEEPSEEK_API_KEY", "test-only-not-a-real-key")
    assert secrets.get_api_key("deepseek") == "test-only-not-a-real-key"
    monkeypatch.setattr(secrets.keyring, "get_keyring", lambda: object())
    with pytest.raises(RuntimeError):
        secrets.save_api_key("deepseek", "test-only")
    with pytest.raises(ValueError):
        secrets.get_api_key("unknown")


def test_read_only_allowlist_and_queries(tmp_path):
    factory = initialize_database(tmp_path / "db.sqlite")
    with factory.begin() as session:
        add_compound(session, "乳酸", "CC(O)C(=O)O", True)
    router = build_local_tools(factory)
    assert len(router.names) == 10
    assert router.invoke("compound_search", {"query": "乳酸"})[0]["formula"] == "C3H6O3"
    assert router.invoke("exact_mass_calculator", {"smiles": "CC(O)C(=O)O"})["monoisotopic_mass"] == pytest.approx(90.031694052)
    with pytest.raises(PermissionError):
        router.invoke("os.system", {"command": "whoami"})
    with pytest.raises(ValidationError):
        router.invoke("compound_search", {"query": "", "code": "print('bad')"})
    with pytest.raises(NotImplementedError):
        router.invoke("reaction_product_predictor", {"smiles": "CCO"})
    assert all("arguments" not in entry for entry in router.audit)
