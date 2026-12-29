# 2026-12-29 · 官能团单步预测与复核

[ADR-0030](../decisions/0030-functional-scope.md)。起点 40fc91d。沿用原工作流。全部新增范围为 C 级理论候选，无数据库迁移、无新增依赖、无科研参考值或容差调整。未发布。

## 开发与验证

- 2c219a1。统一 3NPH 的叔胺共存羧酸。四种试剂可按限定的分子内离子对处理质子化叔胺，FMOC-Cl、新版丹磺酰氯和乙酸酐可处理限定胍鎓配对。只对其他适用位点标记。永久电荷仍拒绝。两个独立的中性磷酸单酯与含 P-O-P 的 ADP、ATP 分开验证。[3NPH 研究](https://doi.org/10.1021/acs.analchem.1c00767) 未提供本次所需的多磷酸位点确证，未开放磷酸酐。
- 0da2e99。苯甲酰氯新增苯环直接相连的芳香伯胺。每个氮一次，未排除进一步酰化，见 [苯甲酰苯胺中间体](https://doi.org/10.1246/nikkashi.1979.631)。
- 7667686。乙酸酐支持限定黄酮和 10–12 个碳、七至八个游离醇的限定双糖。前者枚举部分和完全标记，后者只给全乙酰化假设，已在结果和规则说明。参照 [槲皮素酯](https://pmc.ncbi.nlm.nih.gov/articles/PMC6257647/) 和 [蔗糖八乙酸酯](https://pubmed.ncbi.nlm.nih.gov/21072559/)。不预测异构体丰度、反应成功率或离子可检测性。
- b11b946、11db28a。新设计复位保存检查点的选择，草稿读写、会话计算异常和恢复元信息不全时给出相应提示。16f696a 补充分支负例与组合规则候选文献说明。
- 用项目 Python 执行分组 pytest、两轮 scripts/quality.bat。初轮 804，用于复审的 11db28a 为 809，失败、错误、跳过均为 0。受检代码指纹 c849e870de49972ca3e50cdc2ffc70403ad0db576f3975dc8d821322e9b079d4。临时库 AppTest 从输入切换到芳胺、内盐和双糖，默认正负氢离子保持。40 个系列输入产生 57 个候选，另查正负氢质量、24 个叔胺的中性对照。12 个库外示例的 22 个候选做 Excel、SDF 回读。
- 95 条有效记录、8 个试剂只读回放。默认命中 75 → 78，候选 617 → 650。可选盐型 81 → 84，候选 677 → 710。旧 677 项按记录、试剂、位点、结构、分子式及质量和两种 m/z 六位小数比对无缺失。未发生规则校验失败。新增命中均来自乙酸酐。原库仍有 24 条标记和 2 条官能团差异，未修改。剩余 11 条涉及永久电荷、磷酸酐、酰胺或脲类、共存醛酮等。覆盖率不能代表预测准确率。
- DeepSeek Flash 只整理 4 条公开摘要短句。Codex 核对并纠正草稿将本次核查称为综述的措辞。没有上传个人文献、自动入库或更改个人笔记。本机 data/reagent_library/2026-12-29/scope30 下有 literature.md 和只读 vault.zip，174 页、717 条定向链接，入口及非入口互链检查通过。本机 reports/local/scope30 有 coverage-verified.xlsx、examples.xlsx、structures.zip、审阅结果。开发服务 127.0.0.1 端口 8510。

## Claude Fable 5 审阅

使用配置网关 api.tehui.xyz，请求模型 claude-fable-5，未独立验证后端模型。仅选定源码、规则、测试及摘要，无全仓批准。保留旧 pending 和各次原始意见。

- ions · changes_requested · 1bdf874f6891edaf7ebe076efbd39dedb933011e2ffb8a8f6ccb6876b3683bb9

  docs/decisions/0030-functional-scope.md rules/reactions/dansyl_no.yaml rules/reactions/fmoc.yaml rules/reactions/unified_3nph.yaml src/derivms/reactions/group_inference.py tests/test_ion_pairs.py

- mapping · changes_requested · 411444f6a727afdfc3d717efcfea377bdba4f5df90ae8bd85a2b967e63216495

  docs/decisions/0030-functional-scope.md rules/reactions/acetyl.yaml rules/reactions/benzoyl_sites.yaml src/derivms/reactions/reaction_registry.py src/derivms/reactions/site_products.py tests/test_knowledge.py

- recovery · model_pass_pending_verification · e54d001192e9bb67529d5e01768391fa0ad1047883ff8d808f3258882aec2caf

  app/pages/01_derivatization.py rules/reagents.yaml src/derivms/database/project_repository.py tests/test_design_recovery.py

- recovery2 · changes_requested · 5ea70a2426bef3c33e754bec910e71fcc5038df2210e4492a78ecbdc54276de3

  app/pages/01_derivatization.py rules/reagents.yaml src/derivms/compounds/batch_input.py src/derivms/database/project_repository.py tests/test_design_recovery.py

- rules2 · pending · 852ddcfa3922bd596961442e1d4b4e3d821c0a0b5f27a9685da51fd258c792d9

  docs/reviews/SCOPE_0030.md rules/reactions/acetyl.yaml rules/reactions/benzoyl_sites.yaml rules/reactions/dansyl_no.yaml rules/reactions/fmoc.yaml rules/reactions/unified_3nph.yaml src/derivms/reactions/reaction_registry.py src/derivms/reactions/site_products.py src/derivms/reactions/site_scope.py tests/test_knowledge.py

- scope2 · model_pass_pending_verification · e59f433d502d3d9e988b5f60e008579012a30800167adb68ca270c446d22c2ea

  docs/decisions/0030-functional-scope.md docs/reviews/SCOPE_0030.md src/derivms/reactions/acetyl_scope.py src/derivms/reactions/group_inference.py src/derivms/reactions/site_products.py src/derivms/reactions/site_scope.py tests/test_aryl_benzoyl.py tests/test_extended_acetyl.py tests/test_ion_pairs.py

- sites · changes_requested · 6e78c6afeb905913b2cba3b47111fed2d8ab09dd9e5732764cf23adb2870ebd3

  docs/decisions/0030-functional-scope.md src/derivms/reactions/acetyl_scope.py src/derivms/reactions/site_scope.py tests/test_aryl_benzoyl.py tests/test_extended_acetyl.py


首轮意见处置

1. sites 对既有乙酸酐芳香伯胺、中性胍基与带电胍鎓的范围质疑经 ADR-0028/0029 与代码核查。中性共存与带电质子转移是不同情况。补 3NPH 胍鎓负例与多离子边界。
2. ions 的酰胺、脲、醇误标假设经完整调用验证未复现。identify 先选位点，SMARTS 只验证已有位点。旧 infer 不参与。补回归。
3. mapping 的超六位点误标假设由 linked_sugars 和 identify 阻止。补高位点氨基醇等拒绝用例，保留知识库计数防遗漏。试剂身份固定为苯甲酰氯。补通用证据字段与参考匹配。
4. recovery 的读取异常和恢复提示已修复。归档使用内容哈希与白名单后缀。草稿、盐型、检查点测试分布于多个文件。

复审核验

- scope2 无 findings，逐文件核对与受测工作区一致。Codex 接受该包对应的计算与回归测试范围，未覆盖的注册表和规则配置不在此结论内。
- rules2 返回 HTTP 403，按合同 pending，不自动重试。保留首轮原始 changes_requested。
- recovery2 五条 P3，保留 changes_requested。批量导入物理行上限先于空行跳过，不支持硬链接的目录无法完成原件归档，归档与解析失败提示未细分，列为既有导入限制。没有取消上限或绕过归档。test_trace 和 test_site_products 已覆盖持久化和重复恢复，旧试剂别名与检查点页面级测试仍可加强。没有将该包标成通过。
- 本批整体外审未通过，无全仓或发布验收。后续处理规则包服务拒绝、上传提示和历史草稿界面覆盖。

本地原有 51 个暂存文件用 git diff --cached --binary 原件核对。共享文件以 integration/scope30 补丁保存，顺序 Benzoyl、Acetyl、Recovery、Readback、Handoff。每次在对应改前副本回放。本机已应用，请勿重复应用。远端缺少历史未提交依赖，不能单独复现实测工作区。
