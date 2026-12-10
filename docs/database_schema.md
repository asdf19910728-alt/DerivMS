# 数据库 schema v1

SQLite 开启外键，SQLAlchemy 事务管理。首次创建与重复初始化均有测试，当前没有跨版本结构变更。迁移脚手架只记录版本、为未来变更提供备份和拒绝过新版本的保护；后续迁移必须编写显式迁移脚本。

| 表 | 用途 | 主要关联 |
|---|---|---|
| schema_versions | 数据结构版本和时间 | version 主键 |
| import_batches | 文件名、SHA-256、归档路径、导入统计 | sha256 唯一 |
| source_rows | 所有工作表的逐行原始单元格、类型和缓存值 | batch_id → import_batches |
| compounds | 身份字段、原始/规范结构、确定性计算、审核状态 | source_row_id → source_rows |
| projects | 结构确认和试剂/步骤草稿 JSON | 独立于化合物库，可使用临时结构 |
| knowledge_records | 试剂/反应/文献/实验草稿的未来统一元数据 | kind、status、version |
| revisions | 未来知识记录版本快照 | record_id → knowledge_records |
| conversations | 未来对话记录 | provider、messages |

后 3 张表为后续工作流预留，不意味着审核、回滚、在线对话功能已完成。正式实验与理论方案不会混在一起。当前 `projects.status` 在 JSON 内为 draft。

导入不按名称、SMILES 或 InChIKey 去重；仅同一文件摘要防重复导入。新版本文件作为新批次保留。

数据库一致性备份使用 SQLite backup API。导入原始记录不被计算修复覆盖；官能团规则刷新前保存数据库备份和派生结果审计快照。
