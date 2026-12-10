import yaml
from derivms.config import ROOT
from derivms.ai.providers.base import ProviderConfig


def read_provider_config():
    path = ROOT / "config/providers.local.yaml"
    if path.exists():
        return ProviderConfig(**(yaml.safe_load(path.read_text(encoding="utf-8")) or {}))
    return ProviderConfig()


def save_provider_config(config: ProviderConfig):
    path = ROOT / "config/providers.local.yaml"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(yaml.safe_dump(config.model_dump(), allow_unicode=True), encoding="utf-8")
    temporary.replace(path)
