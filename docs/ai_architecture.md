# AI 接口与安全边界

`AIProvider` 明确定义 `chat`, `stream_chat`, `list_models`, `validate_connection`。DeepSeek、OpenAI、Compatible 分别有适配器类；当前仅建立边界，调用网络方法会明确报未启用，不伪造模型状态或回答。

ProviderConfig 校验 provider、base URL、model、temperature、timeout、max_tokens，拒绝未知配置字段、URL 凭据和查询参数；配置模型没有 API Key 字段。

密钥支持 `DERIVMS_DEEPSEEK_API_KEY` / `DERIVMS_OPENAI_API_KEY` / `DERIVMS_COMPATIBLE_API_KEY`；设置页可写 Windows Credential Manager。拒绝退回不安全的 keyring 后端。密钥不进入普通 YAML、日志或 Git；保存按钮不调用外部 API。

本地工具有 10 个固定名称，参数由 Pydantic 检查；不接受任意代码/模块/系统命令。8 个本地查询/计算入口可用，两个预测入口明确未实现。`literature_search` 仅检索本地文献表，不是在线搜索。工具记录不含参数或密钥。

Phase 7 才增加真实网络适配、对话历史和流式 UI。涉及发送内容时须显示必要上下文并明确取得用户授权；不默认发送完整数据库。知识写入流程必须是草稿 → 来源检查 → 人工审核 → 正式入库，并有版本历史；当前未开放正式写入工具。
