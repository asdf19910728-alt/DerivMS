# DerivMS

Multi-functional Group Derivatization Workbench — 面向 LC-MS 的本地科研工作站。

当前开发范围：Phase 0 与 Phase 1 基础功能。反应预测、连续反应与正式 AI 对话尚未开放；不能将界面框架视作已核验的化学反应。

源码仓库：https://github.com/asdf19910728-alt/DerivMS

## 当前可使用

- 中文/英文名称、本地标识符查询与直接 SMILES 输入；人工结构确认和新增。
- 原始 Excel 归档、全工作表原始单元格保留、去重导入、Excel / CSV 导出。
- RDKit 二维结构、立体标记、分子式、单同位素质量、平均分子量与基础加合离子。
- 18 类初步官能团识别与原子位点，原表与计算结果差异提示。
- 四个主入口、三步向导框架，单步/多步方案草稿保存与恢复。
- AI Provider 配置、安全密钥存储接口和受控本地知识查询。

试剂目录仅为待核验候选，产物预测按钮保持禁用。在线 AI、在线 CAS/HMDB/PubChem 检索、正式知识审核、反应预测和 PyOpenMS 留待后续阶段。

本机导入统计、差异、环境和验收结果见 `reports/local/delivery.md`（不上传 GitHub）；通用架构及接口见 `docs/`。

## Windows 启动

1. 双击 `scripts/install.bat`，在项目内建立 Python 3.12 与 `.venv`。
2. 双击 `scripts/start.bat`。
3. 打开 http://127.0.0.1:8501 。

不修改系统 Python。不要复制其他电脑的 `.venv`、`.python` 或 `.tools`；复制程序和个人数据后重新安装。所有依赖版本固定，完整环境另见 `requirements-lock.txt`。

## 数据与版本管理

`data/input` 保存用户提供的 Excel；`data/originals` 保存按 SHA-256 归档的不可变输入副本；SQLite 位于 `database/derivms.db`。原始行、来源、结构校验和审核状态分别保存，不按名称或 InChIKey 自动合并。

个人数据、备份、日志、导出文件和本地配置均不提交 Git。将本地设置写入 `config/settings.local.yaml`，升级不会替换此文件。API Key 仅允许环境变量或 Windows Credential Manager。

## 检查与备份

```powershell
.venv\Scripts\python.exe -m pytest -q
.venv\Scripts\python.exe -m pip check
.venv\Scripts\python.exe scripts\backup.py
.venv\Scripts\python.exe scripts\report.py
```

`scripts/update.bat` 先备份再执行 `git pull --ff-only` 和环境安装，失败即停止。备份含个人数据，请仅本地保存。数据库迁移版本记录在 `schema_versions`，未来迁移需先备份；当前版本不接受高于自身的数据库版本。

科学计算与 AI 严格分离；原始记录、结构计算结果和人工审核互不替代。所有导入记录初始为待审核。

## STD 导入

将原始 `.xlsx` 放入 `data/input`，在科研知识库的“导入与导出”中先检查列结构再确认导入；或执行：

```powershell
.venv\Scripts\python.exe scripts\import_std.py "data\input\YOUR_STD.xlsx"
```

最新版文件缺失时不生成原始记录。AcAC / 3-HB 冲突保留为待核实事项。规则修改后可运行 `scripts/refresh_groups.py` 重新计算未审核记录的派生官能团，程序会先备份并留存旧计算快照，原始字段不变。

## 下一阶段

先人工确认肌酐、尿囊素的分类口径及 AcAC / 3-HB 历史冲突，再进入 Phase 2 的完整质量与位点管理验收。反应开发前需核验具体试剂结构、文献、元素守恒和适用范围，不把候选名录当作可执行规则。
