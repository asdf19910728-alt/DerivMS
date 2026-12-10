import os
import keyring
from keyring.backends.Windows import WinVaultKeyring

PROVIDERS = {"deepseek", "openai", "compatible"}


def validate_provider(provider):
    if provider not in PROVIDERS:
        raise ValueError("未知 Provider")


def get_api_key(provider: str) -> str | None:
    validate_provider(provider)
    value = os.environ.get("DERIVMS_" + provider.upper() + "_API_KEY")
    if value:
        return value
    backend = keyring.get_keyring()
    if not isinstance(backend, WinVaultKeyring):
        return None
    return backend.get_password("DerivMS", provider)


def save_api_key(provider: str, value: str):
    validate_provider(provider)
    backend = keyring.get_keyring()
    if not isinstance(backend, WinVaultKeyring):
        raise RuntimeError("未检测到 Windows 安全凭据存储；请改用环境变量。")
    if not value.strip():
        raise ValueError("密钥不能为空。")
    backend.set_password("DerivMS", provider, value.strip())
