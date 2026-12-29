# 0030 复核范围
首轮拆分导致多个意见未能看到调用链。各包负责其列出的文件，其他文件另包复核。请按实际可触发路径简明反馈。

- ADR-0028 已开放乙酸酐苯环芳香伯胺。ADR-0029 已允许统一 3NPH 的一个中性胍基共存羧酸，胍鎓离子与中性胍基不同。ADR-0030 的一个配对限制仅适用于有局部电荷时的形式质子转移，不限制中性叔胺数量。
- 单步组合调用 enumerate_sites → identify → _edit 与 _verify。位点来自 identify，模板仅验已选位点。反应引擎在此前拒绝净电荷、同位素和自由基。组合规则不调用历史 infer。单体上限 6，唯有 linked_sugars 合格的 7–8 羟基双糖只计算全乙酰化。
- 覆盖测试分布在 test_ion_pairs、test_extended_acetyl、test_aryl_benzoyl、test_acetyl、test_nucleoside_acetyl、test_acid_scope。知识库计数为显式快照。
