"""A local, one-way Obsidian snapshot of the file-backed knowledge graph."""
from hashlib import sha256
from io import BytesIO
import json
import re
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from derivms.knowledge.index import Index, SECTIONS

SECTIONS_ALLOWED = ("reagent", "group", "rule", "product", "source", "method", "lc", "ms")
FIELDS = {
    "smarts": "SMARTS", "doi": "DOI", "target_groups": "目标官能团", "conditions": "条件", "limitations": "限制",
    "scope": "适用范围", "smiles": "底物 SMILES", "product_reference": "产物 SMILES",
    "product_formula": "分子式", "literature_mz": "文献 m/z", "ion": "离子", "locator": "定位",
    "protocol": "方法", "text": "原文记录", "value": "数值", "unit": "单位", "polarity": "极性",
    "precursor_mz": "前体 m/z", "kind": "类型", "reported_mrm": "MRM", "version": "版本",
}


def _label(value: str) -> str:
    return re.sub(r"[^\w\- 一-龥·（）()，。、+/]", " ", value).strip()[:120] or "未命名"


def _literal(value) -> str:
    text = json.dumps(value, ensure_ascii=False, sort_keys=True) if not isinstance(value, str) else value
    fence = "`" * max([3, *(len(m) + 1 for m in re.findall(r"`+", text))])
    return f"{fence}text\n{text}\n{fence}"


def export_vault(index: Index) -> bytes:
    entries = {k: e for k, e in index.entries.items()
               if e.section in SECTIONS_ALLOWED and e.origin in {"YAML", "r5 文献草稿"}}
    names = {}
    for k, e in entries.items():
        slug = re.sub(r"[^\w-]+", "-", e.title).strip("-")[:38]
        names[k] = f"{e.section}-{slug}-{sha256(k.encode()).hexdigest()[:16]}"
    if len(set(names.values())) != len(entries):
        raise ValueError("知识文件名冲突")

    def link(k):
        return f"[[{names[k]}|{_label(entries[k].title)}]]"

    home = ["# DerivMS 科研知识库", "本地快照。文献草稿和理论产物需核验。编辑笔记不会修改预测。"]
    if not index.catalog_available or not index.rules_available or not index.select("group"):
        home.append("部分来源未加载，快照不完整。")
    output = BytesIO()
    with ZipFile(output, "w") as archive:
        def save(stem, lines):
            archive.writestr(ZipInfo(stem + ".md"), "\n\n".join(lines) + "\n", compress_type=ZIP_DEFLATED)

        for section in SECTIONS_ALLOWED:
            keys = sorted(k for k, e in entries.items() if e.section == section)
            if not keys:
                continue
            home.append(f"## {SECTIONS[section]} · {len(keys)}")
            home.append("\n".join("- " + link(k) for k in keys))
            for k in keys:
                e = entries[k]
                lines = [f"# {_label(e.title)}", f"{SECTIONS[section]} · {e.origin}",
                         _literal(e.title), _literal(e.status), _literal(k)]
                if e.evidence:
                    lines.append("证据等级 " + _label(e.evidence))
                for field, title in FIELDS.items():
                    if e.payload.get(field) is not None:
                        lines.extend(["### " + title, _literal(e.payload[field])])
                related = [f"- {_label(reason)} · {link(target)}"
                           for target, reason in sorted(index.links[k].items()) if target in entries]
                if related:
                    lines.extend(["## 关联", "\n".join(related)])
                save(names[k], lines)
        save("00-Start", home)
    return output.getvalue()
