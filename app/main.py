import streamlit as st
from derivms import __version__
from derivms.config import load_settings
from derivms.database.crud import initialize_database

st.set_page_config(page_title="DerivMS 科研工作站", page_icon="⚗️", layout="wide")
initialize_database(load_settings().db_path)
st.sidebar.title("⚗️ DerivMS")
st.sidebar.caption("个人 LC-MS 科研工作站")
st.sidebar.caption(f"v{__version__} · Phase 0 / 1")
st.sidebar.info("本地运行 · 数据保存在本机\n\n计算结果需结合结构与实验审核。")
pages = [
    st.Page("pages/01_derivatization.py", title="衍生化设计", icon="🧪", default=True),
    st.Page("pages/02_knowledge_base.py", title="科研知识库", icon="📚"),
    st.Page("pages/03_ai_assistant.py", title="AI 研究助手", icon="💬"),
    st.Page("pages/04_settings.py", title="系统设置", icon="⚙️"),
]
st.navigation(pages).run()
