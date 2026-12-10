from derivms.ai.providers.base import AIProvider


class CompatibleProvider(AIProvider):
    """Transport boundary reserved for Phase 7; never pretends to connect."""
    def chat(self, messages):
        raise NotImplementedError("Phase 7 尚未启用 API 请求；当前仅保存非敏感配置和本地检索。")

    def stream_chat(self, messages):
        raise NotImplementedError("Phase 7 尚未启用流式 API。")

    def list_models(self):
        raise NotImplementedError("尚未连接服务，不能返回伪造的可用模型列表。")

    def validate_connection(self):
        raise NotImplementedError("尚未实现连接测试。")
