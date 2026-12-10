import streamlit as st
from derivms.config import load_settings
from derivms.database.crud import initialize_database
from derivms.chemistry.structure_validator import inspect_structure, structure_svg
from derivms.chemistry.adduct_calculator import calculate_adducts
from derivms.functional_groups.detector import detect_groups


def sessions():
    return initialize_database(load_settings().db_path)


def show_structure(smiles):
    info = inspect_structure(smiles)
    left, right = st.columns([1, 1])
    with left:
        st.image(structure_svg(smiles, atom_indices=True), width="stretch")
        st.caption("原子编号从 0 开始，对应当前输入 SMILES；更换结构后编号可能改变。")
    with right:
        st.metric("分子式", info.formula)
        st.metric("单同位素质量 / Da", f"{info.exact_mass:.8f}")
        st.caption(f"平均分子量：{info.average_mass:.5f} · 净形式电荷：{info.formal_charge}")
        st.code(info.isomeric_smiles, language=None)
        st.caption("InChIKey: " + info.inchikey)
    for warning in info.warnings:
        st.warning(warning)
    groups = detect_groups(smiles)
    rows = [{"官能团": g["name"], "数量": g["count"], "原子位点": str(g["atom_indices"]),
             "状态": "结构匹配 · 待审核"} for g in groups.values() if g["count"]]
    st.dataframe(rows, hide_index=True, width="stretch")
    with st.expander("理论加合离子质量"):
        try:
            st.dataframe(calculate_adducts(smiles), hide_index=True, width="stretch")
        except ValueError as exc:
            st.info(str(exc))
        st.caption("理论 m/z 不代表实际可形成该离子，也不代表响应强度。")
    return info
