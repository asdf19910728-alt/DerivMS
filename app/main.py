import streamlit as st
from derivms import __version__
from derivms.config import load_settings
from derivms.database.crud import initialize_database

st.set_page_config(page_title="DerivMS 科研工作站", page_icon="⚗️", layout="wide")
initialize_database(load_settings().db_path)
st.title("DerivMS")
st.caption("Multi-functional Group Derivatization Workbench · " + __version__)
st.success("本地科研工作站已启动。Phase 0 基础环境就绪。")

