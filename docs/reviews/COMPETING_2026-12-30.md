# ADR-0035 单步衍生化开发与复审 · 2026-12-30

从 c342ffc 的 853 项基线开始。62edc01 支持单胺单酮的 FMOC-Cl、芳杂环氮或羧酰胺与游离胺共存的苯甲酰化，明确拒绝胺氧化物。7903526 支持直链四至六碳糖醇和环己六醇的全 O-苯甲酰化假设。e1fbfc6 增加中性 6-磷酸化 N-乙酰己糖胺还原端。e707548 收紧苯甲酰化模板、绑定主文献并补充竞争提示和反例。均为 C 级候选。未推断丰度、部分糖醇标记、自动还原或多步反应。未修改操作步骤、库结构、依赖或架构边界。

## 本地验证

- 项目虚拟环境 pytest 分组 50、32、33、23 项交叉检查。新增测试最初误判 3NPH 必须拒绝磷酸糖，已修正为保留磷酸单酯标记且不开环。原参考值和容差未改。首轮 scripts/quality.bat 872 项通过。外审后专项 48 项通过。修订后门禁 874 项通过，失败、错误、跳过均为零。
- 原库 mode=ro 回放 95 条。默认 85 条命中，666 候选，原盐酸盐选项下 92 条命中，727 候选。对照 scope33 的 722 个候选按试剂、记录、位点、式、六位质量与结构多重集比对无缺失。新增苯甲酰氯 4、FMOC-Cl 1。修订后逐条再次验证。原两项计数差异保留。
- 临时库 Streamlit AppTest 验证三种试剂的原有选择流程、默认离子、切换和生成文件。11 例 Excel 及 SDF 回读，五类代表结构每类随机 12 种原子顺序结果一致。reports/local/scope35 为本机输出。
- DeepSeek Flash 仅接收公开摘要条目。三条 Zotero DOI 匹配、两条补充公开摘要。草稿核对后仅作待核卡片，Obsidian 共 205 篇笔记，无断链。规则依据独立核对 PMID 19362195 与 17540624，摘要不证明具体取代数或选择性。

## Claude Fable 5 专项审阅

api.tehui.xyz/v1 · Anthropic 流式协议。下列指纹前缀仅表示对应源码包。完整记录在 reports/local/code-review。

- binding2-58b7cd2e changes_requested 文件匹配 · rules/reactions/benzoyl_sites.yaml、rules/reactions/fmoc.yaml、src/derivms/reactions/reaction_registry.py、tests/test_aryl_benzoyl.py、tests/test_competing_amine.py
- catalog-cae1c8aa changes_requested 修订前 · rules/reactions/benzoyl_sites.yaml、rules/reagents.yaml、src/derivms/reactions/reaction_registry.py、tests/test_knowledge.py
- fmoc3-78cda13a model_pass_pending_verification 文件匹配 · rules/reactions/fmoc.yaml、src/derivms/reactions/site_products.py、src/derivms/reactions/site_scope.py、tests/test_amine_scope.py、tests/test_competing_amine.py
- nitrogen-cc54a8a0 changes_requested 修订前 · rules/reactions/benzoyl_sites.yaml、rules/reactions/fmoc.yaml、src/derivms/reactions/site_scope.py、tests/test_competing_amine.py
- oxygen-7043896c changes_requested 修订前 · rules/reactions/benzoyl_sites.yaml、src/derivms/reactions/site_products.py、src/derivms/reactions/site_scope.py、tests/test_polyol_benzoyl.py
- rings3-929325d5 model_pass_pending_verification 文件匹配 · rules/reactions/methoxy.yaml、src/derivms/reactions/acetyl_scope.py、src/derivms/reactions/reducing_sugar.py、tests/test_hexosamine.py、tests/test_linked_oxime.py、tests/test_sugar_phosphate.py
- sites2-d8ce22fe changes_requested 文件匹配 · rules/reactions/benzoyl_sites.yaml、src/derivms/reactions/site_products.py、src/derivms/reactions/site_scope.py、tests/test_aryl_benzoyl.py、tests/test_competing_amine.py、tests/test_polyol_benzoyl.py
- sugar-48db83a5 model_pass_pending_verification 修订前 · rules/reactions/methoxy.yaml、src/derivms/reactions/reducing_sugar.py、src/derivms/reactions/site_products.py、tests/test_hexosamine.py、tests/test_sugar_phosphate.py
- sugar2-caac830f changes_requested 文件匹配 · rules/reactions/methoxy.yaml、src/derivms/reactions/reducing_sugar.py、src/derivms/reactions/site_products.py、src/derivms/reactions/site_scope.py、tests/test_sugar_phosphate.py

首审 catalog 关注模板可能误标酰胺或羧酸。入口按位点选择，实测乙酰胺、吡咯、乙酸均无产物，GABA 保留羧基。模板另加排除并校验首要 DOI，MRM 字段仍明确无核验通道。nitrogen 关注四至六位点绕过限制，枚举仅取全标记一个子集，具备结构、数量、位点、质量回归。混合底物增加醇旁观提示。oxygen 关注覆盖，复审合并原芳香胺测试和新增杂环来源断言。sugar 的非单酯疑问通过实际入口核实，二酯、三酯、膦酸酯均拒绝并补回归。

复审 binding2 的 FMOC 误标条件假设绕过 identify。项目入口实测乙酰胺、氨基甲酸甲酯和脲无产物，甘氨酰胺及多酰胺底物只标记游离胺 0。补送完整位点路径 fmoc3 返回通过意见。sugar2 所指双糖测试在 test_linked_oxime.py，linked_sugars 校验环大小，补送 rings3 返回通过意见。两次均核对当前文件。

sites2 提出 RDKit 不识别 _protected。直接对照项目 2025.09.3 的 RunReactants，四碳糖醇、对氨基苯酚、乙醇胺原始中心分别为 [0,3,5,7]、[0,5]、[0,3]，保护后均仅 [0]。实际候选分别为全标记、三种组合和单 N 标记。P1 未复现，保留原意见与本地 protected.json，不据此改动有效保护机制。首轮及复审 changes_requested 未改写。本批未取得全部包通过。

保留 P3 跟进。静态目标列表无法表达所有共存条件，苯甲酰化不覆盖芳香仲胺，FMOC 不放行伴芳胺的脂肪胺。模板不可单独作预测器。非单酯须在开环前按现有入口拦截。当前组合规则强制 C 级，MRM 未核验，其他历史模板的 DOI 校验另行处理。糖类共享判定的模块归属、双糖逐中心构型断言与条件展示可加强。

## 交接

开发分支 feature/batch-design-workflow。起点原有 51 项暂存按二进制核对，其他未提交历史保留。共享文件的本批增量位于 integration/scope35，顺序 Amines、Polyols、Guard、Handoff，均基于相应改前副本回放。本机已应用。远端单独检出缺少原有未提交文件。无真实数据库迁移、无发布。后续优先核验取代数、竞争选择性和更多实测通道，保留历史待审状态。
