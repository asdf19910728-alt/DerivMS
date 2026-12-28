"""Render stored mass values without changing a prediction or its audit snapshot."""
import streamlit as st

from derivms.chemistry.structure_validator import structure_svg
from derivms.functional_groups.detector import detect_groups


def ion_columns(rows: list[dict], labels: list[str]) -> list[dict]:
    result = []
    for row in rows:
        values = {ion["adduct"]: ion["mz"] for ion in row.get("adducts", [])}
        result.append({**row, **{label: values.get(label) for label in labels}})
    return result


def show_predictions(rows: list[dict]) -> list[str]:
    options = list(dict.fromkeys(ion["adduct"] for row in rows for ion in row.get("adducts", [])))
    labels = []
    if options:
        default = [label for label in ("[M+H]+", "[M-H]-") if label in options]
        labels = st.multiselect("显示及导出的理论离子 m/z", options, default=default or options[:1],
                                key="product_ions", help="Excel 增加所选离子的独立列，原始预测保留完整离子记录。")
    table = []
    for row in ion_columns(rows, labels):
        table.append({"名称": row["name"], "分子式": row["formula"], "单同位素质量 / Da": row["exact_mass"],
                      **{label: row[label] for label in labels}, "证据": row["evidence_level"],
                      "状态": row["status"], "说明": row["reason"]})
    formats = {key: st.column_config.NumberColumn(format="%.6f")
               for key in ["单同位素质量 / Da", *labels]}
    st.dataframe(table, hide_index=True, width="stretch", column_config=formats)
    return labels


def show_product(row: dict, labels: list[str]) -> None:
    left, right = st.columns(2)
    with left:
        st.image(structure_svg(row["smiles"]), width="stretch")
        st.code(row["smiles"], language=None)
    with right:
        if row.get("inferred_group"):
            st.warning("C 级 · 官能团推断。未找到该底物的参考产物，以下结构需实验确认。")
        groups = detect_groups(row["input_smiles"])
        site, = row["site_indices"]
        names = [g["name"] for g in groups.values() if site in g["atom_indices"]]
        st.write(f"底物位点 · {'、'.join(names) or '目标碳'} · 原子 {site}（从 0 编号）")
        st.write(f"产物 · {row['formula']} · {row['exact_mass']:.6f} Da")
        values = {a["adduct"]: a["mz"] for a in row["adducts"]}
        for label in labels:
            if label in values:
                st.text(f"{label}   {values[label]:.6f} m/z")
        st.caption("理论离子不保证实际检出。结构仅为规则预测，未验证收率或立体选择性。")
        for note in row["limitations"]:
            st.caption(note)
        st.caption("文献 DOI · " + " · ".join(row["doi"]))
