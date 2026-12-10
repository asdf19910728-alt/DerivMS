import json
import streamlit as st
from sqlalchemy import select
from app.common import sessions, show_structure
from derivms.database.models import Project
from derivms.compounds.compound_service import search_compounds
from derivms.chemistry.structure_validator import inspect_structure
from derivms.reactions.reaction_registry import list_reagents

st.title("衍生化设计")
st.caption("从目标化合物开始 · 结构确认 → 选择试剂 → 配置方案")
st.info("当前可完成结构分析与方案草稿。产物预测将在反应规则核验后开放。")
factory = sessions()
design = st.session_state.setdefault("design", {"stage": 1})
with st.expander("打开已保存项目"):
    with factory() as session:
        projects = session.scalars(select(Project).order_by(Project.id.desc())).all()
    if projects:
        project = st.selectbox("本地项目", projects, format_func=lambda p: f"{p.id} · {p.name}")
        if st.button("恢复项目"):
            st.session_state["design"] = {**project.payload, "stage": 3}
            st.session_state["design_reagents"] = project.payload.get("reagents", [])
            st.session_state["structure_confirm"] = project.payload.get("confirmed", False)
            for key in list(st.session_state):
                if key.startswith(("step_reagent_", "step_condition_", "step_sites_")) or key in ("reaction_mode", "step_count"):
                    del st.session_state[key]
            st.rerun()
    else:
        st.caption("暂无保存项目。")

st.progress(design["stage"] / 3, text=f"第 {design['stage']} / 3 步")
st.subheader("1 · 目标物输入与结构确认")
mode = st.radio("输入方式", ["本地名称查询", "直接输入 SMILES"], horizontal=True)
candidate = None
source_issues = []
target_name = ""
if mode == "本地名称查询":
    query = st.text_input("名称 / CAS / HMDB / CID（本地）", placeholder="例如：乳酸、Lactic、ATP")
    with factory() as session:
        hits = search_compounds(session, query)
    if hits:
        selected_id = st.selectbox("选择记录（同名记录分别显示）", [r.id for r in hits],
                                   format_func=lambda i: next(f"#{r.id} · {r.name} / {r.english_name}" for r in hits if r.id == i))
        selected = next(r for r in hits if r.id == selected_id)
        candidate, target_name, source_issues = selected.source_smiles, selected.name, selected.issues
        st.caption("记录状态：" + selected.review_status + " · 来源：" + selected.source)
    else:
        st.warning("本地未找到记录。可切换至直接输入 SMILES；在线检索接口尚未启用。")
else:
    target_name = st.text_input("目标物名称（可不在本地库）", value="新目标物")
    candidate = st.text_area("SMILES", placeholder="CC(O)C(=O)O")
if st.button("读取并校验结构", type="primary", disabled=not candidate):
    try:
        info = inspect_structure(candidate)
        design = {"stage": 1, "smiles": candidate, "name": target_name, "confirmed": False,
                  "source_issues": source_issues, "structure": info.model_dump(), "reagents": [], "steps": []}
        st.session_state["design"] = design
        st.session_state["structure_confirm"] = False
        st.session_state["design_reagents"] = []
    except ValueError as exc:
        st.error(str(exc))

if design.get("smiles"):
    st.write("**当前方案目标：** " + design["name"])
    show_structure(design["smiles"])
    for issue in design.get("source_issues", []):
        st.warning(issue)
    confirmed = st.checkbox("我已核对当前结构、盐型和立体化学；将此结构用于方案草稿", key="structure_confirm")
    if not confirmed:
        design["confirmed"] = False
        design["stage"] = 1
    if st.button("确认结构，继续选择试剂", disabled=not confirmed):
        design["confirmed"] = True
        design["stage"] = 2
        st.rerun()

if design["stage"] >= 2 and design.get("confirmed"):
    st.divider()
    st.subheader("2 · 选择衍生化试剂")
    catalog = list_reagents()
    labels = {r["id"]: r["name"] for r in catalog}
    st.caption("候选目录来自开发需求，尚未核验适用性、反应条件及文献；本阶段不提供自动推荐。")
    chosen = st.multiselect("候选试剂", list(labels), format_func=lambda i: labels[i], key="design_reagents")
    st.dataframe([r for r in catalog if r["id"] in chosen], hide_index=True, width="stretch")
    if chosen != design.get("reagents", []):
        design["stage"] = 2
    design["reagents"] = chosen
    if st.button("继续配置反应模式", disabled=not chosen):
        design["stage"] = 3
        st.rerun()

if design["stage"] >= 3 and design.get("confirmed"):
    st.divider()
    st.subheader("3 · 反应模式与方案草稿")
    modes = ["单步衍生化", "连续衍生化"]
    reaction_mode = st.radio("反应模式", modes, horizontal=True, key="reaction_mode",
                             index=modes.index(design.get("mode", modes[0])))
    count = 1 if reaction_mode == modes[0] else st.number_input("反应步骤数（可增减）", 2, 10,
                              max(2, len(design.get("steps", []))), key="step_count")
    steps = []
    saved_steps = design.get("steps", [])
    for index in range(int(count)):
        old = saved_steps[index] if index < len(saved_steps) else {}
        st.markdown(f"**步骤 {index + 1}**")
        old_reagent = old.get("reagent_id", chosen[0])
        reagent = st.selectbox(f"步骤 {index + 1} 试剂", chosen, format_func=lambda i: labels[i],
                               key=f"step_reagent_{index}", index=chosen.index(old_reagent) if old_reagent in chosen else 0)
        sites = st.text_input(f"步骤 {index + 1} 目标位点备注", old.get("sites_note", "待确认"), key=f"step_sites_{index}")
        conditions = st.text_input(f"步骤 {index + 1} 条件备注", old.get("conditions_note", ""), key=f"step_condition_{index}")
        steps.append({"reagent_id": reagent, "sites_note": sites, "conditions_note": conditions})
    design.update({"mode": reaction_mode, "steps": steps})
    st.warning("尚无经过核验的反应规则。以上为设计草稿；未生成产物、质量增量或兼容性结论。后续步骤位点需从实际产物重新编号。")
    st.button("预测产物（Phase 4/5）", disabled=True)
    project_name = st.text_input("项目名称", value=design["name"] + " · 衍生化草稿")
    if st.button("保存项目草稿", disabled=not project_name.strip()):
        with factory.begin() as session:
            session.add(Project(name=project_name.strip(), payload={**design, "schema_version": 1, "status": "draft"}))
        st.success("项目已保存在本地数据库。")
    st.download_button("导出方案 JSON", json.dumps(design, ensure_ascii=False, indent=2),
                       "derivms-design.json", "application/json")
