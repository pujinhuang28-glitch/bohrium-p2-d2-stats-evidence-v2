---
name: stats-evidence-analyst
description: "统计分析与结果解读 Skill：读 /input 的 case.json、task.md 与数据表/数据库（CSV/TSV/JSON/XLSX/SQLite），自动清洗、先判设计再选检验，输出描述统计、效应量+95% CI、多重比较校正、图表、报告与独立审计。触发：任务要求组间/配对/重复测量/相关/回归比较、效应量与置信区间、output_contract 或数据质量，或问“差异多大、多确定、能否写进报告”。"
---

# 统计分析与结果解读 - Stats Evidence Analyst
**触发条件**：/input 含 `case.json` + `task.md` + 数据表/数据库（CSV/TSV/JSON/XLSX/SQLite），任务要求描述统计、组间/配对/重复测量比较、相关/回归、假设检验、效应量、95% CI、结果解释或 `output_contract`；或用户问“有没有差异、差异多大、多确定、能不能写进报告”。
**不适用**：实验设计、样本量估算、论文写作、因果识别、生存分析、混合模型、PDF/图片抽表。
**默认路径（按顺序，三条命令）**：
```bash
python /skills/weekly-skill/scripts/stat_inspect.py --input-dir /input --out /app/work/inspect.json
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output
python /skills/weekly-skill/scripts/stat_audit.py --output-dir /app/output --input-dir /input --rerun
```

- `/skills/weekly-skill` 是技能挂载点，`/input` 输入，`/app/work` 中间产物，`/app/output` 最终交付。
- 第 1 条只读，先看 `suggested_spec` 的 outcome/group/design 是否与 `task.md` 一致。不一致再写 `/app/work/spec.json` 用 `--spec`（见下）。
- 第 2 条退出码 `0=complete`、`2=partial`、`1=failed`；即使某字段不可用也会尽量写出 partial 与不确定性，不编造统计量。
- 第 3 条退出码 `0` 表示无 FAIL；`audit_report.json` 会回填到 `result.json.audit`。
- **只有这一条默认路径**；不要改脚本、手工重算或改 `result.json`。

## 内部流程（默认路径自动执行）

1. **发现输入**：读 `case.json`、`task.md`；发现 CSV/TSV/JSON/XLSX/SQLite；解析字典、单位、`output_contract`；SQLite 只读并保留声明类型。
2. **清洗**：缺失标记/数值哨兵/低于检出限/无法解析四类分开计数；全列归一化去重；不插补、不覆盖原文件。规则见 [references/missing_values.md](references/missing_values.md)。
3. **异常值**：分组内 Tukey 1.5×IQR 与 modified z（|z|>3.5）**标记**；默认 `flag` 保留并给排除敏感性；`--spec` 可改 `exclude`/`keep`。
4. **先判设计**：独立两组 / ≥3 组 / 配对（宽表两列或长表同一 id 两次）/ 重复测量（同一 id ≥3 次）/ 相关 / 分类关联 / 回归；见 [references/method_selection.md](references/method_selection.md)。
5. **假设检查**：Shapiro-Wilk（n<3 不做；n>5000 只报警；无 SciPy 退 D'Agostino-Pearson K²）、Levene/Brown-Forsythe；配对查差值正态性；**每个检验写明理由**。
6. **推断**：按设计与假设选择 Student/Welch t、Mann-Whitney U、one-way/Welch ANOVA、Kruskal-Wallis、配对 t、Wilcoxon、Friedman、相关或 OLS 回归；三组及以上**不许**把两两 t 当总体检验；成对比较用 Holm（同时报原始 p 与 p(Holm)）。
7. **效应量与区间**：Hedges' g（或 rank-biserial/Hodges-Lehmann）、η²/ω²、ε²、Cohen's d_z、matched-pairs rank-biserial、Kendall's W、R²、OR/RR、Cramér's V；每项给定义、方向与适用的 95% CI；配对用配对 d。
8. **解释与图表**：按数据形态选图；分组用箱线+个体点，分布用小倍数直方图，配对用斜率图+差值直方图，相关/回归用散点+OLS 线，分类关联用分组计数柱；拒绝均值柱、饼图、3D、双 Y 轴、rainbow。不写“p<0.05 证明有效”，相关/回归不写因果；给效应量、CI、n、不确定性与适用范围。
9. **报告与审计**：生成 `report.md`、`result.json` 与证据；`stat_audit.py` 复算并核对报告数字与同一 result 对象，`--rerun` 字节比较。

## 硬性行为清单

- 缺失/哨兵：`NA`、`NaN`、`-999`、`-9999`、`9999`、`<LOD`、`<0.01`、`nd`、`N.D.`、`--`、空串、`未检出`、`未测量` 分别归入 `missing_token` / `numeric_sentinel` / `below_detection_limit` / `invalid_text`；**不参与计算，不当 0**；逐列计数写入 `cleaning.missing_reasons`。
- n 很小：两组任一 n<5 或所有组 n<5 时**只报描述 + 明确写“无法检验”**；多组含 n<5 小组时改用分布无关检验并标注该组功效很低；数据不满足条件写“无法检验”而不是硬算。
- n 口径：报告同时写 `rows_input`、`rows_cleaned`（去重后）与 `primary_n`（实际纳入），表里的 n 与清洗/分析后的行数一致。
- p 格式：所有表与报告里的 p 保留 3 位有效数字或写 `<0.001`；n、效应量、CI 与 p 必须来自同一 `result.json`，审计会复算并核对。
- 相关/回归：先看散点与线性假设（二次项检验）；Pearson 报 r + 95% CI，Spearman 报 ρ；回归报系数 CI、R²、n、残差正态性、Breusch-Pagan、VIF；n<5 只报描述。
- 二分类 2×2：报 OR/RR + 95% CI（零格用 Haldane-Anscombe 0.5 校正并标注）；稀疏表用 Fisher 精确检验。
- 无 SciPy 也能跑：Shapiro 退 D'Agostino-Pearson K²；n<8 不可评估时改用分布无关检验；纯标准库近似 p 的实现方法写入结果与限制。
- 措辞：统计显著 ≠ 实际意义 ≠ 因果；CI 是估计量区间而非个体范围；“不显著”不等于“证明无差异”。

## 可选：用 `--spec` 修正自动配置

只有字段语义不清、多个组/结局候选或需指定配对列/预测变量/设计时才写 spec：

```json
{"outcome":"response","group":"group","design":"independent","alpha":0.05}
```

配对可用 `{"design":"paired","paired_columns":["pre","post"]}`；重复测量宽表用 `{"design":"repeated","repeated_columns":["t0","t1","t2"]}`；回归用 `{"design":"regression","outcome":"y","predictors":["x1","x2"]}`。长表（同一 id 重复）无需 spec，自动识别。完整字段见 `examples/spec_reference.md`。**能不改配置就不改**；改了必须记录在 `result.json.analysis` 与报告不确定性中。

```bash
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output --spec /app/work/spec.json
```

## 失败与降级

- **无 SciPy**：Shapiro-Wilk 退 D'Agostino-Pearson K²（n≥8）；n<8 且无法评估时用分布无关检验；结果中记录降级方法。
- **无 PyYAML**：数据字典走有限 YAML 子集解析；解析不到的单位保持 `not supplied`。
- **SQLite 打不开/表为空**：记录错误与候选表；无可用表时 `status=failed`，不编造数据。
- **样本量不足**：按上面的 n<5 规则只报描述，`status=partial`，写明原因；不静默删组。
- **组内方差为零/全组常数**：标记并改用分布无关方法；全组常数只做描述。
- **字段/单位不明**：不猜单位，在 `uncertainty` 中说明；必要时用 `--spec` 或人工确认。
- **输出合同字段未知**：保留字段并在 `contract_fill` 标记 fallback；不伪造值。

## 自检（全部退出码 0）

```bash
python /skills/weekly-skill/scripts/stat_core.py --self-test
python /skills/weekly-skill/scripts/stat_analysis.py --self-test
python /skills/weekly-skill/scripts/stat_inspect.py --self-test
python /skills/weekly-skill/scripts/run_analysis.py --self-test
python /skills/weekly-skill/scripts/stat_audit.py --self-test
python /skills/weekly-skill/scripts/stat_selftest.py
```

## 边界与限制

- 只做表格/数据库的观测数据与分组/配对/重复测量/相关/线性 OLS 回归；不做因果识别、非线性回归、生存分析、混合模型、多重插补或贝叶斯模型。
- 正态性检验小样本功效低、大样本过度敏感；不显著不等于假设成立，需结合图形与设计。
- 异常值规则是数据驱动的；`flag/exclude/keep` 会改变结论，报告显示敏感性。
- 多重性校正只覆盖主分析的成对比较；其它结局、相关和关联为探索性。
- 自动识别是启发式的；任务语义与列名不对应时必须用 `--spec` 并人工确认。
- 单位未给时不推断；缺失机制未知时可用个案分析可能有偏。

## 文件

- 本页；`references/missing_values.md`（缺失分型与小样本）；`references/method_selection.md`（设计/检验/效应量表）；`references/fields_and_outputs.md`（字段、spec、输出与退出码）。
- `scripts/stat_core.py`、`stat_analysis.py`、`stat_inspect.py`、`run_analysis.py`、`stat_audit.py`、`stat_selftest.py`。
- `examples/`：四份自造数据、最小调用说明、spec 参考、基线脚本与本地验证记录。
- 版本：`1.1.0`。
