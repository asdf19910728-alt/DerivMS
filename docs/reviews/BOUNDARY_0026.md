# 交付边界核验

请结合实际契约复核此前的具体问题及本批新增或恶化风险。历史问题单列，保持独立判断。
1. group_inference.Candidate.metadata() 在 ReactionEngine.predict 返回前覆盖参考规则的证据等级、条件、MRM 和限制。实测支链酸和非参考酮得到 C，tests/test_group_inference.py 有回归。目录键是历史键。UI 新建单步选择使用 3nph、dansyl_no，旧单步使用 3nph_edc、dansyl 保留旧范围，代码从不直接用 catalog_id 覆盖新单步执行编号。实测乙胺在 dansyl 拒绝、dansyl_no 返回 C。目录开关是展示提示，执行由 reviewed 与 executable 控制。统一 3NPH 停用参考优先于外推。
2. 正式入口 prediction_service 深复制加载好的受信规则并在当前任务内绑定。默认无绑定 ReactionEngine 是供调用方注入自有规则的底层接口，可检测版本、守恒和模板错误，不会认证传入 DOI；规则文件不是签名来源。外部 Python 能任意修改对象不是该引擎的防护边界，不能把直调接口用于验证不受信任输入。
3. Obsidian 新增导出只使用文件来源，故障隔离。service.build_index 的 SQLite 快照以整个来源为单位隔离，避免将部分数据误当作全库，保持现有行为。仓储按 ORM 固定字段返回字典，created_at 列存在；缺失数据库列是读取错误。_add_records 只给非空字符串调用 catalog_id。索引不能建立时设计上禁用写入。请按实际数据路径核实问题，并区分新增与其他历史限制。
