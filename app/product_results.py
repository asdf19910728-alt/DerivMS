"""Render stored mass values without changing a prediction or its audit snapshot."""
import streamlit as st

from derivms.chemistry.structure_validator import structure_svg
from derivms.functional_groups.detector import detect_groups


SITE_NAMES = {"thiol": "游离巯基硫", "urea_n": "脲端氮", "amide_n": "伯酰胺氮",
              "adenine_bridge": "腺嘌呤 N6", "carboxylate": "羧酸根氧", "alcohol": "醇羟基", "aromatic_amine": "芳香胺",
              "carboxyl": "羧基", "aldehyde": "醛基", "ketone": "酮基", "primary_amine": "伯胺",
              "secondary_amine": "仲胺", "phenol": "酚羟基", "phosphate_monoester": "磷酸单酯"}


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
        default = [label for label in ("[M+H]+", "[M-H]-", "[M]+") if label in options]
        labels = st.multiselect("显示及导出的理论离子 m/z", options, default=default or options[:1],
                                key="product_ions", help="Excel 增加所选离子的独立列，原始预测保留完整离子记录。")
    table = []
    for row in ion_columns(rows, labels):
        groups = " + ".join(SITE_NAMES.get(g, g) for g in (row.get("inferred_group") or "").split("+"))
        table.append({"名称": row["name"], "标记官能团": groups or ("见结构详情" if row.get("smiles") else ""),
                      "分子式": row["formula"], "单同位素质量 / Da": row["exact_mass"],
                      **{label: row[label] for label in labels}, "证据": row["evidence_level"],
                      "候选依据": row.get("priority", ""), "文献 m/z": row.get("literature_mz", ""),
                      "文献离子": row.get("literature_ion", ""),
                      "状态": row["status"], "说明": row["reason"]})
    formats = {key: st.column_config.NumberColumn(format="%.6f")
               for key in ["单同位素质量 / Da", *labels]}
    preferred = [row["name"] for row in rows if row.get("priority") == "文献条件优先候选"]
    if preferred:
        st.info(f"有 {len(preferred)} 个文献条件优先候选。该研究的二、三羧酸以完全标记为主，其他条件下需另行验证。")
    st.dataframe(table, hide_index=True, width="stretch", column_config=formats)
    return labels


def show_product(row: dict, labels: list[str]) -> None:
    left, right = st.columns(2)
    with left:
        st.image(structure_svg(row["smiles"]), width="stretch")
        st.code(row["smiles"], language=None)
    with right:
        if row.get("inferred_group"):
            st.warning("C 级 · 官能团推断。以下结构需实验确认。")
        groups = detect_groups(row["input_smiles"])
        if row.get("site_alternatives"):
            st.write(f"标记数 · {len(row['site_indices'])}（单步候选，不代表主要产物）")
        labels_by_site = (row.get("inferred_group") or "").split("+")
        for pos, site in enumerate(row["site_indices"]):
            names = [g["name"] for g in groups.values() if site in g["atom_indices"]]
            kind = labels_by_site[pos] if pos < len(labels_by_site) else ""
            label = SITE_NAMES.get(kind, "、".join(names) or "目标位点")
            st.write(f"底物位点 · {label} · 原子 {site}（从 0 编号）")
        if len(row.get("site_alternatives", [])) > 1:
            st.caption("同一结构的等效标记组合 · " + " 或 ".join(
                " + ".join(map(str, sites)) for sites in row["site_alternatives"]))
        if row.get("bridge_indices"):
            n1, n6 = row["bridge_indices"]
            st.caption(f"同一个乙烯桥连接 N1（原子 {n1}）和 N6（原子 {n6}）。")
        if row.get("hcl_equivalents"):
            st.caption(f"原盐含 {row['hcl_equivalents']} 当量 HCl，按游离胺计算。"
                       f"相对游离胺质量差 {row['free_base_mass_delta']:+.6f} Da，"
                       f"相对原盐 {row['mass_delta']:+.6f} Da。")
            st.code(row["free_base_smiles"], language=None)
        if row.get("priority"):
            st.write(row["priority"])
            if row.get("conditions", {}).get("study"):
                st.caption(row["conditions"]["study"])
            if row.get("evidence_note"):
                st.caption(row["evidence_note"])
            if row.get("evidence_doi"):
                st.caption("DOI " + row["evidence_doi"])
        if row.get("literature_mz") and row.get("literature_ion"):
            st.write(f"文献对照 · {row['literature_ion']} {row['literature_mz']} m/z（非本样品实测）")
        st.write(f"产物 · {row['formula']} · {row['exact_mass']:.6f} Da")
        values = {a["adduct"]: a["mz"] for a in row["adducts"]}
        for label in labels:
            if label in values:
                st.text(f"{label}   {values[label]:.6f} m/z")
        st.caption("脱水是理论中性丢失。理论离子不保证实际检出。结构仅为规则预测，未验证收率或立体选择性。")
        for note in row["limitations"]:
            st.caption(note)
        if row.get("doi"):
            st.caption("文献 DOI · " + " · ".join(row["doi"]))
