# 结构规则与反应边界

官能团规则位于 `rules/functional_groups.yaml`，当前版本 2，共 18 类。SMARTS 匹配后按锚点去重，普通胺排除酰胺、胍/脒/脲结构氮，并区分与芳环直接相连的氮。

磷酸单酯/二酯按 P–O–C 连接数量区分，P–O–P 以桥氧计数。环状葡萄糖按输入环结构计游离羟基，不假定开环醛。盐型保留全部组分，质子化多胺仍按碳邻接数量分类。

规则 v2 修复：RDKit 芳香性模型可把槲皮素羰基碳表示为 `c`，原先仅匹配 `C` 导致漏计；改为元素碳匹配并接受芳香键，仍要求羰基两侧均为碳。已添加槲皮素与芳香内酰胺的回归测试。

结构依据：[PubChem Quercetin](https://pubchem.ncbi.nlm.nih.gov/compound/Quercetin) 的 chromen-4-one 结构；本条仅验证结构识别，不作为衍生化文献证据。

已知待核实：肌酐的脒/胍归类、尿囊素中环状脲/内酰胺与原表计数口径不同；保持原始值和计算值并列，不自动纠正。原表的杂芳环外环氨基、酰胺羰基、内酰胺羰基等细分不与宽泛类别一一等价。本阶段规则不覆盖全部互变异构体、芳香内酰胺分类或所有化学环境，不能用于自动反应活性判定。

`rules/reagents.yaml` 是需求中的候选名录，9 个候选均未启用预测。`rules/reactions/pending.yaml` 为合法空规则集，没有可运行反应。添加正式规则前必须确认结构、原子映射、共反应物、副产物、元素/电荷守恒、条件、DOI 和证据等级。

质量基础：RDKit 的 `CalcExactMolWt` 区分带电结构，禁止二次减电子质量。中性单组分加合离子计算使用质子质量，金属离子使用中性原子同位素质量减电子质量，再除以电荷绝对值。多组分盐和带净电荷分子拒绝套用中性 M 公式。

来源：[RDKit descriptors](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolDescriptors.html)、[CODATA 2022](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf)。此阶段不计算同位素包络、反应净增量或产率。
