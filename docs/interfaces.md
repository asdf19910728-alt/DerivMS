# 后续扩展接口

| 模块 | 接口与状态 |
|---|---|
| 化合物识别 | IdentifierQuery / IdentifierType；ExternalCompoundProvider.search，外部实现未接入 |
| 化学计算 | inspect_structure、calculate_mass、calculate_adducts、molecular_formula，已实现 |
| 官能团 | YAML + detect_groups，返回数量、锚点、匹配原子、规则版本 |
| 反应 | ReactionRule / PredictionRequest / ReactionEngine.predict，待 Phase 4 |
| 连续反应 | ReactionStep / SequentialReactionEngine.predict，待 Phase 5 |
| 知识库 | KnowledgeRecord / Revision 基础表；草稿审核与回滚待 Phase 6 |
| AI | AIProvider 四方法、ProviderConfig、ToolRouter，网络实现待 Phase 7 |
| 质谱 | Spectrum / MassSpectrometryBackend 协议；不依赖 PyOpenMS |
| 导出 | export_compounds / export_csv，包含原始字段的 Excel 已实现 |

接口独立于 Streamlit；未实现方法明确报错，不返回假数据。目录按当前职责合并少量模块，避免建立大量无行为空文件。后续可在各包中增量扩展，无需重写 UI 与计算边界。
