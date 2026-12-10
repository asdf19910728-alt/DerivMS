import streamlit as st
from sqlalchemy import select, func
from app.common import sessions, show_structure
from derivms.config import ROOT
from derivms.database.models import Compound, SourceRow, KnowledgeRecord
from derivms.database.importer import inspect_workbook, import_workbook
from derivms.compounds.compound_service import search_compounds, add_compound, compound_dict
from derivms.functional_groups.patterns import load_patterns
from derivms.reactions.reaction_registry import list_reagents
from derivms.export.excel_export import export_compounds
from derivms.export.csv_export import export_csv

st.title("科研知识库")
st.caption("独立于分析项目的本地科研资产 · 原始资料与结构计算分开保存")
factory = sessions()
with factory() as session:
    total = session.scalar(select(func.count()).select_from(Compound))
    valid = session.scalar(select(func.count()).select_from(Compound).where(Compound.structure_status == "valid"))
    pending = session.scalar(select(func.count()).select_from(Compound).where(Compound.review_status == "pending"))
a, b, c = st.columns(3)
a.metric("化合物记录", total)
b.metric("通过结构解析", valid)
c.metric("待人工审核", pending)
tabs = st.tabs(["化合物", "导入与导出", "官能团规则", "试剂与反应", "文献与实验"])
with tabs[0]:
    query = st.text_input("查询化合物", placeholder="中文、英文、标识符")
    with factory() as session:
        hits = search_compounds(session, query, 500)
    st.dataframe([{"ID": r.id, "名称": r.name, "英文": r.english_name, "分子式": r.formula,
                   "单同位素质量": r.exact_mass, "结构": r.structure_status,
                   "审核": r.review_status, "提示数量": len(r.issues)} for r in hits], hide_index=True, width="stretch")
    if hits:
        selected = st.selectbox("查看详情", [r.id for r in hits], format_func=lambda i: next(f"#{r.id} {r.name}" for r in hits if r.id == i))
        record = next(r for r in hits if r.id == selected)
        with st.expander("结构、计算结果与原始记录", expanded=False):
            if record.structure_status == "valid":
                show_structure(record.source_smiles)
            for issue in record.issues:
                st.warning(issue)
            st.caption("结构合法不等于名称、供应商盐型或实验适用性已核实。")
            if record.source_row_id:
                with factory() as session:
                    source = session.get(SourceRow, record.source_row_id)
                    st.dataframe(source.raw_cells, hide_index=True, width="stretch")
    with st.expander("新增化合物（人工结构确认）"):
        name = st.text_input("化合物名称")
        smiles = st.text_area("新记录 SMILES")
        if st.button("预览新结构"):
            try:
                show_structure(smiles)
            except ValueError as exc:
                st.error(str(exc))
        confirmed = st.checkbox("我已确认新记录的 SMILES 结构")
        if st.button("保存新化合物", disabled=not confirmed):
            try:
                with factory.begin() as session:
                    add_compound(session, name, smiles, confirmed)
                st.success("已保存，不与同名或相同结构记录自动合并。")
            except ValueError as exc:
                st.error(str(exc))
with tabs[1]:
    st.caption("读取本机 data/input 下的 Excel。导入采用文件 SHA-256 去重，保留原始文件和所有工作表。")
    files = list((ROOT / "data/input").glob("*.xlsx"))
    if files:
        path = st.selectbox("本地 Excel", files, format_func=lambda p: p.name)
        if st.button("检查 Excel 结构"):
            st.json(inspect_workbook(path))
        if st.button("确认导入所选文件"):
            try:
                result = import_workbook(path, factory, ROOT / "data/originals")
                st.success("文件已导入过，无重复新增。" if result["duplicate"] else "导入完成。")
                st.json({k: v for k, v in result.items() if k != "sheets"})
            except (ValueError, OSError) as exc:
                st.error(str(exc))
    else:
        st.warning("未找到 STD Excel，请将最新版原始文件放入 data/input。不会自动生成原始数据。")
    if st.button("准备化合物导出"):
        with factory() as session:
            st.session_state["export_xlsx"] = export_compounds(session)
            st.session_state["export_csv"] = export_csv([compound_dict(r) for r in search_compounds(session, limit=1_000_000)])
    if "export_xlsx" in st.session_state:
        st.download_button("下载 Excel（含原始字段）", st.session_state["export_xlsx"], "DerivMS-compounds.xlsx")
        st.download_button("下载 CSV", st.session_state["export_csv"], "DerivMS-compounds.csv", "text/csv")
with tabs[2]:
    st.info(f"规则 v{load_patterns()['version']}：初步结构识别，保留位点编号。不能据数量推断位点反应活性；人工修改与审核历史在 Phase 6 开放。")
    st.dataframe(load_patterns()["groups"], hide_index=True, width="stretch")
with tabs[3]:
    st.dataframe(list_reagents(), hide_index=True, width="stretch")
    st.warning("当前正式反应规则为 0 条；待文献和守恒测试核验。A/B/C 证据等级仅在有真实依据时记录。")
with tabs[4]:
    with factory() as session:
        records = session.scalars(select(KnowledgeRecord)).all()
    st.dataframe([{"类型": r.kind, "标题": r.title, "状态": r.status, "证据": r.evidence_level} for r in records], hide_index=True)
    st.info("文献证据、实验记录、草稿审核和版本回滚的数据接口已预留，编辑工作流在 Phase 6 开放。")
    st.warning("AcAC / 3-HB 历史原始信息冲突仍待核实；不生成缺失记录或未经核验的 DOI。")
