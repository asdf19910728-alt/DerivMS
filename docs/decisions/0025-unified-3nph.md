# ADR-0025 统一 3NPH 与证据分级

2026-12-28 用户授权单步扩围、统一 3NPH 展示，独立审查后仅更新旧科研界面用例。沿用 ADR-0024。选择及知识索引只列 3NPH，EDC 和吡啶只作条件。新单步写入 3nph，保留原有 3nph_edc 与 3nph_edc_multi 草稿的执行范围和复现入口。参考连接图优先，拒绝回退绕过停用参考。连续预测不开放。

[Meng 等 2021 图 1 A–C](https://doi.org/10.1021/acs.analchem.1c00767) 支持醛酮腙、羧酸酰肼和磷酸单酯的 P–NH–NH–Ar 产物，每个磷中心仅一次。多磷酸链、二酯、游离磷酸和带电盐不外推。不得把闭环糖自动当开链醛酮。只在研究所述条件及相符的简单二、三羧酸类别中标示完全标记为文献优先候选，不推断具体底物的产率。其余无证据时不排序。羧基路径允许中性酰胺、芳杂环氮、巯基、硫醚及多个游离胺共存，排除胍基等未覆盖环境，不推断这些共存基团被标记。

[DNPH 研究](https://doi.org/10.1016/j.chroma.2023.464332) 支持醛酮 2,4-二硝基苯腙。[丹磺酰氯研究](https://doi.org/10.1021/acs.analchem.2c03461) 支持酚羟基磺酰化。各路径独立模板、图编辑及守恒验证，旧规则不自动获得新范围。实验离子按原文精度及来源独立记录，不用其校准理论值。增加理论铵和正负离子脱水，按元素库存过滤，默认正负氢不变。保持缓存、快照与导出，旧快照不改写，回退须同步撤回新增规则、目录和代码。无数据库迁移。

## 受保护界面用例的独立变更审查提案

只审查以下待实施差异对已有约束和用户授权的符合性。旧限定模式仅乳酸成功，旧规则拒绝路径仍由原测试保留。新统一单步恢复后按原输入顺序核验产物结构个数（单位为个），丝氨酸 1，谷氨酸 3，赖氨酸 1，精氨酸 0，多巴胺 0，没食子酸 1，苹果酸 3，柠檬酸 5，酪氨酸 1，乳酸 1，无效 0。对称结构去重。公式、质量、容差、用例名及 119 项身份清单不变。只在用户与独立审阅确认后，将原文件另存并手工替换其单个源码指纹。变更后全量复测及复审。

复核 R-001：新用例明确选择 3nph，恢复后断言 ID。旧脚本及旧项目中的 3nph_edc、3nph_edc_multi 仍单独路由。R-002：以 target_index 定位乳酸。
旧 SHA256 7c9e6c145267c049b20d268c13dc0e796abb48b6e97956102df23358c3331532，新 SHA256 44e492f4430fca00c90502a66814d2e780aeec411e67a1a6a3ddd1a0e3d2bf19。

```diff
--- before/tests/test_multifunctional.py
+++ after/tests/test_multifunctional.py
@@ -133,12 +133,24 @@
     app.checkbox(key='structure_confirm').check().run(timeout=30)
     click('确认结构，选择反应模式')
     click('配置每步试剂')
-    app.selectbox(key='step_reagent_0').set_value('3nph_edc').run(timeout=30)
+    app.selectbox(key='step_reagent_0').set_value('3nph').run(timeout=30)
     click('保存项目草稿')
     app.run(timeout=30)
     click('恢复项目')
     click('生成规则预测产物')
     rows = app.session_state['predictions']
-    assert len(rows) == len(CASES) + 2
-    assert sum(bool(r['smiles']) for r in rows) == 1
-    assert all(not r['smiles'] for r in rows[:len(CASES)])
+    # New single-step designs select one unified 3NPH profile. Preserve the
+    # original scoped-rule negatives above and check every restored target.
+    counts = [1, 3, 1, 0, 0, 1, 3, 5, 1, 1, 0]
+    assert len(rows) == sum(max(1, n) for n in counts)
+    for index, count in enumerate(counts):
+        group = [r for r in rows if r["target_index"] == index]
+        assert len(group) == max(1, count)
+        assert len({r["smiles"] for r in group if r["smiles"]}) == count
+        if count:
+            assert all(r["smiles"] and r["exact_mass"] is not None for r in group)
+        else:
+            assert group[0]["status"] == "不支持" and group[0]["exact_mass"] is None
+    lactate, = [r for r in rows if r["target_index"] == len(CASES)]
+    assert lactate["formula"] == "C9H11N3O4"
+    assert app.session_state["design"]["steps"][0]["reagent_id"] == "3nph"
```
