# 复核实测
Claude Fable 5 提出 CD4 被错误减氢。已用项目 Python 和当前 RDKit 运行 calculate_adducts。全氘代 [2H]C([2H])([2H])[2H] 的负离子结果为空。部分氘代 [2H]C([2H])[2H] 只返回 [M-H]- 一个负离子，未减两氢。独立同位素氢原子不贡献重原子上的 GetTotalNumHs()，AddHs 的 light 排除同位素。主预测路径不接受同位素输入。请核实实际路径风险。
