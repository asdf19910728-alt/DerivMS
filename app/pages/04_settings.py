import platform
from importlib.metadata import version
import streamlit as st
from pydantic import ValidationError
from derivms import __version__
from derivms.config import ROOT, load_settings
from derivms.database.crud import backup_database
from derivms.ai.providers.base import ProviderConfig
from derivms.ai.settings import read_provider_config, save_provider_config
from derivms.ai.secrets import save_api_key
from derivms.functional_groups.patterns import load_patterns

st.title("系统设置")
st.caption("本地环境、模型配置与数据管理")
st.subheader("AI Provider 配置")
current = read_provider_config()
with st.form("provider_configuration"):
    options = ["deepseek", "openai", "compatible"]
    provider = st.selectbox("Provider", options, index=options.index(current.provider))
    base_url = st.text_input("API Base URL", current.base_url)
    model = st.text_input("Model Name", current.model)
    st.caption("切换 Provider 后请同步修改 Base URL 与 Model。OpenAI 使用独立 API Key；不依赖 ChatGPT 登录。")
    temperature = st.number_input("Temperature", 0.0, 2.0, current.temperature)
    timeout = st.number_input("Timeout / 秒", 1, 600, current.timeout)
    max_tokens = st.number_input("Max Tokens", 1, 131072, current.max_tokens)
    if st.form_submit_button("保存非敏感配置"):
        try:
            config = ProviderConfig(provider=provider, base_url=base_url, model=model,
                                    temperature=temperature, timeout=timeout, max_tokens=max_tokens)
            save_provider_config(config)
            st.success("配置已保存。未发起 API 请求。")
        except ValidationError:
            st.error("配置校验失败：请检查 URL 与参数范围，URL 不得含凭据或查询参数。")
st.caption("密钥可通过 DERIVMS_DEEPSEEK_API_KEY / DERIVMS_OPENAI_API_KEY / DERIVMS_COMPATIBLE_API_KEY 环境变量提供。")
with st.form("credentials", clear_on_submit=True):
    key_provider = st.selectbox("密钥对应 Provider", ["deepseek", "openai", "compatible"])
    secret = st.text_input("API Key（保存至 Windows 安全凭据存储）", type="password")
    if st.form_submit_button("保存到 Windows Credential Manager"):
        try:
            save_api_key(key_provider, secret)
            st.success("密钥已安全保存，不写入配置文件。")
        except Exception:
            st.error("安全凭据存储不可用或密钥为空；可改用环境变量。")
st.subheader("数据库与备份")
settings = load_settings()
st.code(str(settings.db_path), language=None)
st.caption("自定义数据库路径：config/settings.local.yaml 的 database_path。修改后重启；不会自动复制旧数据库。")
if st.button("创建 SQLite 一致性备份"):
    path = backup_database(settings.db_path, ROOT / "backups")
    st.success("备份已写入：" + str(path))
st.caption("完整数据备份使用 scripts/backup.bat。恢复与跨电脑验收流程见 docs/migration.md。")
st.subheader("版本与环境诊断")
st.write(f"DerivMS {__version__} · Python {platform.python_version()} · Schema 1 · 官能团规则 {load_patterns()['version']}")
st.dataframe([{"依赖": name, "版本": version(name)} for name in
              ["rdkit", "pandas", "numpy", "scipy", "SQLAlchemy", "streamlit", "plotly", "pydantic", "openpyxl", "pytest"]], hide_index=True)
st.info("Phase 0/1 基础版。PyOpenMS、反应预测、在线标识符检索与在线 AI 尚未启用。")
