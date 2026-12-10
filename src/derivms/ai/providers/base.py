from abc import ABC, abstractmethod
from collections.abc import Iterator
from typing import Literal
from urllib.parse import urlparse
from pydantic import BaseModel, ConfigDict, Field, field_validator


class ProviderConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")
    provider: Literal["deepseek", "openai", "compatible"] = "deepseek"
    base_url: str = "https://api.deepseek.com"
    model: str = "deepseek-chat"
    temperature: float = Field(default=0.2, ge=0, le=2)
    timeout: int = Field(default=60, ge=1, le=600)
    max_tokens: int = Field(default=2048, ge=1, le=131072)

    @field_validator("base_url")
    @classmethod
    def validate_url(cls, value):
        parsed = urlparse(value)
        if parsed.username or parsed.password or parsed.query or parsed.fragment:
            raise ValueError("Base URL 不能包含密钥、用户凭据、查询参数或片段。")
        if parsed.scheme != "https" and not (parsed.scheme == "http" and parsed.hostname in ("localhost", "127.0.0.1", "::1")):
            raise ValueError("远程 API 必须使用 HTTPS；HTTP 仅限本机。")
        if not parsed.hostname:
            raise ValueError("Base URL 缺少主机名。")
        return value.rstrip("/")


class ChatMessage(BaseModel):
    role: Literal["system", "user", "assistant"]
    content: str


class AIProvider(ABC):
    def __init__(self, config: ProviderConfig):
        self.config = config

    @abstractmethod
    def chat(self, messages: list[ChatMessage]) -> str: ...

    @abstractmethod
    def stream_chat(self, messages: list[ChatMessage]) -> Iterator[str]: ...

    @abstractmethod
    def list_models(self) -> list[str]: ...

    @abstractmethod
    def validate_connection(self) -> bool: ...
