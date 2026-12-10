from derivms.ai.providers.base import ProviderConfig
from derivms.ai.providers.deepseek import DeepSeekProvider
from derivms.ai.providers.openai import OpenAIProvider
from derivms.ai.providers.compatible import CompatibleProvider


def create_provider(config: ProviderConfig):
    return {"deepseek": DeepSeekProvider, "openai": OpenAIProvider,
            "compatible": CompatibleProvider}[config.provider](config)
