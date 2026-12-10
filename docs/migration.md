# 本地备份、恢复与迁移

## 备份

运行 `scripts/backup.bat`。SQLite 用在线一致性备份 API；完整 ZIP 包含 database、data、rules、config，不含虚拟环境和 Windows 凭据。备份只保存在本机 `backups`，含个人数据，不提交 Git。

## 恢复（当前人工流程）

1. 在启动程序的控制台按 Ctrl+C，关闭 DerivMS；确认程序已停止后再替换数据库。
2. 先对当前工作目录和数据库另做备份。不要覆盖唯一副本。
3. 将备份 ZIP 解压到新目录，检查其内容；从中恢复 `database/derivms.db`、`data`，按需恢复个人配置与规则。不要覆盖程序升级后已有的默认规则而不核对版本。
4. 如果本地配置使用自定义数据库路径，将 ZIP 内数据库复制到该路径，或先改用默认路径。
5. 运行 `scripts/start.bat`，核对化合物数量与保存项目。归档文件按摘要命名保留；旧批次的 archive_path 是审计时的原路径，迁移后可在新 `data/originals` 下按 SHA-256 找到文件。

自动恢复 UI 与干净电脑迁移验收属于 Phase 8，本次未宣称完成。

## 新电脑

复制源码和个人数据，不复制 `.venv`、`.python`、`.tools`。运行 `scripts/install.bat` 会在项目内安装固定 Python 并创建新环境。独立安装不修改系统 Python 或 PATH，使用 uv `--no-registry`。然后启动并核对数据。安装需能访问 GitHub 和 Python 包索引。

API Key 需在新电脑重新通过环境变量或 Windows 凭据设置，不随数据 ZIP 搬运。`scripts/update.bat` 会先备份，再快进更新 Git；遇冲突停止，不覆盖本地修改。
