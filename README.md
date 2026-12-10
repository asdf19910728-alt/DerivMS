# DerivMS

Multi-functional Group Derivatization Workbench — 面向 LC-MS 的本地科研工作站。

当前开发范围：Phase 0 与 Phase 1 基础功能。反应预测、连续反应与正式 AI 对话尚未开放；不能将界面框架视作已核验的化学反应。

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
```

`scripts/update.bat` 先备份再执行 `git pull --ff-only` 和环境安装，失败即停止。备份含个人数据，请仅本地保存。数据库迁移版本记录在 `schema_versions`，未来迁移需先备份；当前版本不接受高于自身的数据库版本。

科学计算与 AI 严格分离；原始记录、结构计算结果和人工审核互不替代。所有导入记录初始为待审核。

