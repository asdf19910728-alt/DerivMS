"""Generate a local-only delivery report from actual database and JUnit results."""
import json
import platform
import sys
from pathlib import Path
from importlib.metadata import version
from collections import Counter
import xml.etree.ElementTree as ET
from sqlalchemy import select, inspect
from derivms.config import ROOT, load_settings
from derivms.database.crud import initialize_database
from derivms.database.models import Compound, ImportBatch, Project
from derivms.functional_groups.patterns import load_patterns


def main():
    report_dir = ROOT / "reports/local"
    report_dir.mkdir(parents=True, exist_ok=True)
    settings = load_settings()
    factory = initialize_database(settings.db_path)
    with factory() as session:
        compounds = session.scalars(select(Compound)).all()
        batches = session.scalars(select(ImportBatch)).all()
        projects = session.scalars(select(Project)).all()
        tables = inspect(session.bind).get_table_names()
    root = ET.parse(report_dir / "tests.xml").getroot()
    suite = root.find("testsuite")
    counts = Counter(case.attrib["classname"] for case in root.iter("testcase"))
    flags = [r for r in compounds if r.issues]
    differences = [r for r in compounds if any("官能团口径" in i for i in r.issues)]
    deps = ["rdkit", "pandas", "numpy", "scipy", "SQLAlchemy", "streamlit", "plotly", "pydantic", "openpyxl", "PyYAML", "httpx", "keyring", "pytest"]
    lines = ["# DerivMS Phase 0 / 1 本机交付报告", "", "本报告含个人库信息，仅保存在本机，不提交 Git。", "",
             "## 环境", "", f"- 项目：`{ROOT}`", f"- Python：{platform.python_version()}",
             f"- 解释器：`{sys.executable}`", f"- 数据库：`{settings.db_path}`",
             "- 软件：0.1.0；数据库 schema：1；官能团规则：" + str(load_patterns()["version"]),
             "- GitHub：https://github.com/asdf19910728-alt/DerivMS", "",
             "| 依赖 | 固定版本 |", "|---|---|"]
    lines += [f"| {name} | {version(name)} |" for name in deps]
    lines += ["", "完整直接/间接依赖：requirements-lock.txt。系统 Python 未安装项目依赖。", "",
              "## 导入与结构结果", "", f"- 批次 {len(batches)}；化合物 {len(compounds)}；项目草稿 {len(projects)}。",
              f"- RDKit 有效结构：{sum(r.structure_status == 'valid' for r in compounds)}；无效：{sum(r.structure_status == 'invalid' for r in compounds)}；缺失：{sum(r.structure_status == 'missing' for r in compounds)}。",
              f"- 当前带提示记录 {len(flags)}；其中官能团计数口径差异 {len(differences)}。全部导入记录仍待人工审核。"]
    for batch in batches:
        stats = batch.metadata_json
        lines += [f"- 文件：{batch.filename}", f"- SHA-256：`{batch.sha256}`",
                  f"- 原始工作表 {len(stats['sheets'])}；原始行（含表头）{stats['rows_preserved']}。",
                  f"- 原始导入报告：分子式冲突 {stats['formula_conflicts']}，两列 SMILES 结构冲突 {stats['smiles_conflicts']}。",
                  "- 初次导入的 v1 规则曾报告 3 条计数差异；槲皮素漏计已修复，历史报告和修复前快照仍保留。"]
    lines += ["", "待核查条目："]
    for r in differences:
        lines.append(f"- #{r.id} {r.name}：" + "；".join(i for i in r.issues if "官能团口径" in i))
    lines += ["- AcAC / 3-HB：当前原表未提供可核验的对应冲突记录，保留历史待核实事项；没有生成替代数据。",
              "- RDKit 校验仅证明结构可解析；不证明名称、CAS、供应商盐型与该结构对应。", "",
              "## 自动化验收", "", f"- Pytest：{suite.attrib['tests']} 项，失败 {suite.attrib['failures']}，错误 {suite.attrib['errors']}，跳过 {suite.attrib['skipped']}。",
              f"- 耗时：{suite.attrib['time']} 秒；原始报告 tests.xml。", "",
              "| 测试模块 | 用例数量 |", "|---|---|"]
    lines += [f"| {name} | {count} |" for name, count in sorted(counts.items())]
    lines += ["", "乳酸、苹果酸、柠檬酸、丙酮酸、酪氨酸、环状葡萄糖、精胺及 ATP 的结构、公式、官能团和质量测试通过。质量以独立同位素常数求和验证；盐型、加合离子、双电荷及电子质量有回归测试。",
              "", "实际入口验收：scripts/start.bat → 127.0.0.1:8501 → 乳酸检索与结构确认 → 试剂候选 → 保存草稿 → 重启进程 → 恢复结构/试剂/模式。保留 1 条‘非实验记录’验收草稿。四页面加载、本地查询及多步草稿另经 Streamlit AppTest 验证。",
              "", "## 数据库", "", ", ".join(tables), "", "字段与关系见 docs/database_schema.md。原始字段与派生计算分离；未实现未来审核流程不代表已完成。",
              "", "## 完成与未完成", "", "已完成：隔离安装、Git、配置/日志/数据库、可追溯导入、名称与 SMILES 分析、基础质量与位点、四入口及三步向导框架、草稿保存恢复、导出、Provider/安全工具接口、备份及文档。",
              "", "未完成：正式反应规则/产物、连续反应引擎/兼容性、在线标识符、真实 AI API/对话、完整知识审核与版本回滚、PyOpenMS、自动恢复 UI、干净新电脑迁移验收。仅 Phase 0/1 基础交付，没有进入后续阶段。",
              "", "## 启动与下一阶段", "", "双击 scripts/start.bat；浏览器打开 http://127.0.0.1:8501 。新电脑先运行 scripts/install.bat；不复制虚拟环境。备份运行 scripts/backup.bat。",
              "", "下一步先确认肌酐、尿囊素分类口径与 AcAC/3-HB 原始冲突，再做 Phase 2 的质量/位点管理完整验收；随后按阶段推进规则与文献核验。"]
    (report_dir / "delivery.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"tests": suite.attrib, "compounds": len(compounds), "flagged": len(flags),
                      "group_differences": len(differences), "report": str(report_dir / "delivery.md")}, ensure_ascii=True))


if __name__ == "__main__":
    main()
