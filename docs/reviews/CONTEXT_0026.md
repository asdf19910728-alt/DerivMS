# 0026 复核上下文
请核实首轮疑点与下列事实是否相符。审查列出文件的新增及既有问题，注明触发条件。完整源文件在 staged_content，历史未提交导致部分历史实现也在 diff。
- 119 项固定科研基线见 SCIENCE_BASELINE。它有独立审批流程，后续扩围的测试由全量 pytest 和指纹覆盖，并非全部自动冻结。将新模块纳入该固定清单需另行审批。不要自行更改既有保护。JUnit 为扁平测试函数。离子质量常量与依赖由版本和测试共同维护。
- rules/reagents.yaml 的 status 一直是显示说明。prediction_enabled 是目录提示，service 校验差异，路由实际检查 ReactionRule.status 和 executable。C 级按 ADR-0025/26 可执行，指理论候选，禁止声称有实测验证。禁止将外审通过等同于规则状态。项目采用此契约，仍需核对有无违反契约的代码路径。
- 文献草稿通过 strict extra forbid 模型，只有 Source 含附件等字段。数据库 snapshot 负责包装 SQLAlchemyError 后再交给 service。
- 新建单步只展示一个 3NPH 和一个丹磺酰氯。历史草稿保留 ID 范围。核对 UI 试剂 ID 与恢复路径。扩围规则仅做中性单步候选，不推断优势异构体和转化率。

- 本轮已按意见更正 UI 文案及缺失字段展示。test_unified_3nph.test_single_catalog_ui 覆盖默认 3nph，test_expanded_step.test_dansyl_workflow 覆盖默认丹磺酰氯。
- 补齐糖磷酸三产物位点、环数和开链证据。项目 RDKit 已执行 [H]N([H])[H] 和 [H]OC([H])([H])C，与隐式形式离子一致，原子映射实测不残留在产物和副产物，新增用例见 test_expanded_step。prediction_service 在每行捕获 RuntimeError 等异常。请结合证据独立复核。完整列出可定位问题，表述简短，避免重复。
