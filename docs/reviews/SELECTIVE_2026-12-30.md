# 2026-12-30 · 三种单步标记及永久电荷

[ADR-0031](../decisions/0031-selective-labels.md)。起点 8b79c52，开发服务 127.0.0.1 端口 8511。原操作顺序不变。仅增加三个独立单步试剂，均为 C 级推断。无依赖变动、真实数据库迁移、科研参考或容差调整。未发布。

## 化学范围

- c3f0c25 [正丁醇盐酸体系](https://doi.org/10.1002/elps.201100005) 识别限定季铵羧酸内盐，生成阳离子酯，只报固有 [M]+，保留原输入和位点映射。甜菜碱产物 C9H20NO2+，理论 m/z 174.148855。未将丁酯化推广到氯化胆碱或酰基肉碱。
- 1c65aa1 [氯乙醛](https://pmc.ncbi.nlm.nih.gov/articles/PMC9123122/) 在腺嘌呤 N1、N6 成桥。核糖或 2′-脱氧糖，保留输入构型和零至三个 5′ 线性磷酸。中性输入 ATP 得 C12H16N5O13P3，理论 [M+H]+ 532.003022、[M-H]- 529.988469。脱氧糖属外推，不预测水解、去盐、离解平衡。3NPH 对磷酸酐保持原拒绝边界。
- 0935919 9-羟基氧杂蒽（Xanthydrol）限定伯羧酰胺与脲端氮。按[脲单取代方法](https://pubmed.ncbi.nlm.nih.gov/17570379/)和[丙烯酰胺方法](https://pubmed.ncbi.nlm.nih.gov/22257340/)外推，等效脲氮合并，不预测双取代沉淀。脲产物 C14H12N2O2，理论 [M+H]+ 241.097154、[M-H]- 239.082601。
- 456f334 项目 v2 隔离库检验 UI、离子切换、混批和检查点回读。区分解析失败和原件归档错误，保留上传硬链接约束，明确空行计数。831ffa1 解决全门禁初次 834 项通过、2 项目录数量断言失败。对原 13 条试剂继续执行原检查，新增 3 项按名称与全目录去重核对。119 项受保护科研基线保持原样。

- dba8012 [ADR-0032](../decisions/0032-choline.md) 在原乙酸酐入口支持饱和季铵伯醇及单氯盐。依据[胆碱催化乙酰化](https://pubmed.ncbi.nlm.nih.gov/16465329/)。产物乙酰胆碱 C7H16NO2+ 的固有 m/z 146.117555。保留氯离子记录，不计入产物 m/z。ac2e264 加强多片段边界与界面实际恢复验证，复用目录断言。

## 验证和资料

项目环境 pytest 分组检查、scripts/quality.bat。最终受检提交 a492902f，844 项，失败、错误、跳过均 0。代码指纹 8dc6ecab973438744229a723ec64ea96c1f4fde258f5808ba596b6134d6d3a90。95 条有效结构、11 种试剂只读回放，默认 78 → 85 条有候选，650 → 659 个结构；启用原有盐酸盐选项后 84 → 91 条，710 → 719 个结构。旧 710 项按记录、试剂、位点、结构、分子式、质量及两种正负氢 m/z 六位小数核对无缺失。未发生规则校验失败。这是样本覆盖率，不能推断实验正确率。原库质量报告 24 条标记、2 条官能团差异未写回。

本机 reports/local/scope31 下 coverage-verified.xlsx、examples.xlsx、structures.zip。34 条示例含 26 条按立体 SMILES 比对的库外结构，Excel 行数和 SDF 结构回读通过。4 个测试底物共 132 次有重复的 SMILES 重排输入，验证产物一致性和位点回映。data/reagent_library/2026-12-30/scope31 下有 188 页、771 条定向链接的 vault.zip 和 literature.md。DeepSeek Flash 整理五条公开摘录，Codex 核对后更正草稿中 Xanthydrol 的中文误译和成桥措辞。未导入原始草稿或上传个人数据。未覆盖整个 Zotero 文库。

## 外审包

配置网关 api.tehui.xyz，请求 claude-fable-5，无法独立核实后端模型。按筛选的源码及检查摘要分包。保留各轮原始状态，不代替全仓验收。

- binding2 · model_pass_pending_verification · 8e16f395c038ba129c31b18266ae238f3fa0f0e7e532cdadda70b1302272a7ec · 当前文件一致 False

  docs/decisions/0031-selective-labels.md rules/reactions/butanol.yaml rules/reactions/xanthydrol.yaml src/derivms/reactions/selective_sites.py src/derivms/reactions/site_products.py tests/test_betaine_label.py tests/test_xanthydrol.py

- cache3 · model_pass_pending_verification · 349380263b0683e78fa35abb3e0e04bcc053e0c43160685fbb3fc158a4ffa318 · 当前文件一致 True

  src/derivms/chemistry/exact_mass.py src/derivms/compounds/prediction_cache.py tests/test_betaine_label.py tests/test_choline_label.py tests/test_prediction_cache.py

- catalog · model_pass_pending_verification · 097066af25661c526bb9e68089cc0be948ff3f04c254d6700d533674c35f9087 · 当前文件一致 False

  rules/reagents.yaml tests/test_selective_ui.py tests/test_ui.py

- charge2 · changes_requested · 04483d760e31f9552be6a2bb53b069a43ecedf6706bc3bf78062e7fffed57ee0 · 当前文件一致 False

  docs/decisions/0031-selective-labels.md docs/decisions/0032-choline.md rules/reactions/acetyl.yaml src/derivms/compounds/prediction_cache.py src/derivms/reactions/reaction_engine.py src/derivms/reactions/selective_sites.py tests/test_betaine_label.py tests/test_choline_label.py

- chem · changes_requested · 409049ea57a7f9c5449c3c376d45ec0ffcf5d3e25adc385e5289229960a8f077 · 当前文件一致 False

  docs/decisions/0031-selective-labels.md rules/reactions/butanol.yaml rules/reactions/chloroacetaldehyde.yaml rules/reactions/xanthydrol.yaml src/derivms/reactions/selective_sites.py src/derivms/reactions/site_products.py src/derivms/reactions/site_scope.py tests/test_betaine_label.py tests/test_etheno.py tests/test_xanthydrol.py

- chem2 · pending · f01cfbac796d0033b0e851ee8484f0a228967b53495f55615b02fc252c758ab8 · 当前文件一致 False

  docs/decisions/0031-selective-labels.md docs/decisions/0032-choline.md rules/reactions/butanol.yaml rules/reactions/chloroacetaldehyde.yaml rules/reactions/xanthydrol.yaml src/derivms/reactions/selective_sites.py src/derivms/reactions/site_products.py src/derivms/reactions/site_scope.py tests/test_betaine_label.py tests/test_choline_label.py tests/test_etheno.py tests/test_xanthydrol.py

- fragment3 · changes_requested · 12507f7835d7572c55dabea9a2e2e28820648396ab975553fdb82d32e4c7a9ca · 当前文件一致 True

  docs/decisions/0031-selective-labels.md docs/decisions/0032-choline.md src/derivms/reactions/selective_sites.py src/derivms/reactions/site_scope.py tests/test_betaine_label.py tests/test_choline_label.py tests/test_etheno.py

- ions3 · model_pass_pending_verification · f0ff0d278538cec7ec5d55f588a78ebabc00484ed1e199f162232f2ee75cdf53 · 当前文件一致 True

  docs/decisions/0032-choline.md rules/reactions/acetyl.yaml src/derivms/reactions/reaction_engine.py src/derivms/reactions/selective_sites.py src/derivms/reactions/site_products.py tests/test_choline_label.py

- page · model_pass_pending_verification · 719fd9517bbb5c144e383b48e207440829a55ef540231c040e683e761847494e · 当前文件一致 False

  app/pages/01_derivatization.py app/product_results.py docs/decisions/0031-selective-labels.md src/derivms/compounds/prediction_cache.py tests/test_selective_ui.py

- registry2 · changes_requested · f112097793fd1471c9b53d2aba3aa5f130dd3f172208d4999ab184e8d542194f · 当前文件一致 True

  docs/decisions/0031-selective-labels.md docs/decisions/0032-choline.md rules/reactions/acetyl.yaml rules/reactions/butanol.yaml rules/reactions/chloroacetaldehyde.yaml rules/reactions/xanthydrol.yaml rules/reagents.yaml src/derivms/reactions/reaction_registry.py tests/test_knowledge.py

- rules · model_pass_pending_verification · 4e397a39fa364552dd1af6927bfe78271d6dce0a613d1a9f8f722cb7472864c3 · 当前文件一致 False

  docs/decisions/0031-selective-labels.md rules/reactions/butanol.yaml rules/reactions/chloroacetaldehyde.yaml rules/reactions/xanthydrol.yaml rules/reagents.yaml src/derivms/reactions/reaction_registry.py tests/test_knowledge.py

- ui2 · model_pass_pending_verification · dfc699cb37e06d0e6bdb69ef19340934f85347fc701cff91df4364eed11affd0 · 当前文件一致 True

  app/product_results.py rules/reagents.yaml tests/test_selective_ui.py tests/test_ui.py

- urea4 · pending · de283d3ce2aaa9921cc612d2cc5291ec02ecbfcefb448d5404a27a54a9cc8062 · 当前文件一致 True

  docs/decisions/0031-selective-labels.md rules/reactions/xanthydrol.yaml src/derivms/reactions/selective_sites.py src/derivms/reactions/site_products.py src/derivms/reactions/site_scope.py tests/test_betaine_label.py tests/test_xanthydrol.py


## 核实与处置

首轮 catalog、rules、page 返回模型通过意见。界面历史提示与计数属约定，目录测试去重并保留旧断言，补充页面恢复。chem 首轮提出分片拼接，已有引擎拦截，另在 identify 增加显式防线和两层拒绝测试。首轮结果不顺延至修改后的文件。

复审 chem2 回复截断，保留 pending。ui2 通过意见已核对，优先提示仅在二、三羧酸的限定路径产生，历史不完整字段处理仍可加强。registry2 对模板试剂来源提出疑问。实测两条映射的 3 号原子均来自 react_idx=1，即独立试剂。正丁酯保留底物自带伯醇，含羟基伯酰胺直接拒绝。binding2 结合模板及执行器复核后给出模型通过意见。单羰基边界仍保守，多个酰胺不自动给出产物。空规则文件的校验在开发前已存在。

charge2 的中性产物自定义 [M]+ 缓存问题已复现，a492902 改用产物实际形式电荷并补切换对照。17 项专项测试通过。缓存由当前会话串行使用，不保证并发共享。任务键使用规则快照生成。腺苷糖构型按输入保留，非标准构型为外推。此前每个包及新包分别核对，不能把模型回复当作全仓批准。

cache3、ions3 均已比对当前文件，模型通过意见限对应范围。自定义加合表用例确实传入三元组序列。带旁观离子的质量校正有单独的拆分与核验，通用多片段质量 API 不用于固有离子展示。spectator_ions 只在带氯离子的分支出现。后续可进一步整合固定阳离子说明与通用方法提示。

fragment3 的修改意见源于该包未含 tests/test_xanthydrol.py。该文件的 9 个正反例覆盖连接图、质量差、等效脲氮去重、禁用双取代。上层 enumerate_sites 按产物 SMILES 合并位点。仅一个产物，site_alternatives 为 [[0], [2]]。补送 urea4 含对应测试和完整调用链，回复被截断，pending，不接受残缺回复。chem2 的截断与此前 changes_requested 记录保留。整批外审未通过，不发布。

未覆盖的 4 条结构分别涉及胺酮盐酸盐、环状含氮化合物、带其他酰胺羰基的脲及胺氧化物。保留限制，未作名称特判。

起点已有 51 个暂存文件，git diff --cached --binary 核对保留。共享文件以 integration/scope31 增量保存，每个补丁都按相应改前副本验证回放。顺序 Betaine、Etheno、Xanthydrol、Workflow、Catalog、Choline、Review、Refresh、Handoff。本机已应用，不应重复应用。历史未提交部分不在远端，单独检出分支不能复现实测环境。
