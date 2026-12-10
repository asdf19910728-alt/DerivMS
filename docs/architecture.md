# 架构与本次范围

当前版本 0.1.0，完成 Phase 0 / Phase 1 基础开发，不代表完整 V1.0。

Streamlit (`app/`) → 业务服务 (`compounds`, `database`, `ai/knowledge`) → 确定性化学 (`chemistry`, `functional_groups`) → SQLite / YAML。

结构输入先由 RDKit sanitize；分子式、单同位素质量、平均分子量、InChI、位点由本地 Python 产生。结构解析通过不意味着化合物身份或反应活性已确认。

每条记录保留 `source_smiles`，`canonical_smiles` 为不含立体标记的规范化结果，`isomeric_smiles` 为含立体标记的规范化结果；不据 canonical SMILES 合并记录。数据库原子索引对应 `source_smiles`；二维图也使用该结构。

原始 Excel 按 SHA-256 归档，含图像、格式与公式的完整字节保持不变；各工作表的逐行单元格另存 SQLite，保留公式值和缓存值。名称、标识符和结构并不自动相互纠正。

反应引擎、连续反应、外部数据库和质谱后端只有清晰接口，未实现的方法明确报 `NotImplementedError`。没有假产物、假 DOI 或 AI 生成的正式质量。

数据和程序逻辑分离。所有个人文件均在 Git ignore 范围；源码、依赖锁、通用测试和规则目录进入 GitHub。当前仓库是公开仓库，提交前必须检查暂存区。
