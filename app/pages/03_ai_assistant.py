import streamlit as st
from app.common import sessions
from derivms.ai.knowledge.retrieval import build_local_tools
from derivms.ai.settings import read_provider_config

st.title("AI 研究助手")
config = read_provider_config()
st.caption(f"配置：{config.provider} / {config.model} · 连接状态：尚未启用")
st.info("当前提供本地知识查询。Provider 抽象和配置已建立；在线对话与历史记录工作流将在 Phase 7 开放。")
router = build_local_tools(sessions())
available = [n for n in router.names if n.endswith("search")]
tool = st.selectbox("本地查询工具", available)
query = st.text_input("检索内容", placeholder="例如：乳酸、PFBHA、羧基")
if st.button("执行本地查询", type="primary"):
    result = router.invoke(tool, {"query": query})
    st.session_state["local_tool_result"] = result
    st.session_state["local_tool_audit"] = router.audit
if "local_tool_result" in st.session_state:
    st.caption("来源：本地 SQLite / YAML；未发送网络请求。")
    st.json(st.session_state["local_tool_result"])
    with st.expander("工具调用记录"):
        st.json(st.session_state["local_tool_audit"])
st.chat_input("在线模型对话将在 Phase 7 启用", disabled=True)
