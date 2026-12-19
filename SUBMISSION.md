# 统计分析与结果解读 · Submission

## 好任务

科研表进入统计之前，真正的困难往往不是“算不出 p 值”，而是：缺失值被当成 0 或整行删除却不说明；重复记录没有去重，样本量凭空变大；异常值未识别就进入均值；三组数据被塞进两样本 t；正态性和方差齐性从未检验；只有 p 值，没有效应量和置信区间；p=0.04 被写成“证明有效”；多重比较没有校正；换一台机器因为依赖/路径不同跑不起来；数据库字段是 μg 还是 mg、是字符串还是数值没人交代。

这道题要求把上述高频、可检查的动作做成可被 Agent 调用的 Skill，并在组织方的 3 个固定案例上产出可复核结果。它值得做，因为：

- **正确性可核验**：清洗规则、原始值、输入哈希、运行环境、随机种子、中间结果和最终数字都留档；结果表由程序从同一份数据生成。
- **统计流程完整**：先做假设检验，再按设计选择方法；多组不会错用两样本 t；配对结构单独处理；多重比较有校正；效应量与区间和设计匹配。
- **解释有边界**：区分统计显著与实际意义，不把 p 值当证明，不把置信区间误读为个体范围，明确标注缺失、异常值、小样本和自动识别带来的不确定性。
- **能复跑**：纯标准库为主、SciPy 可选；输出 `code/` 副本、环境、种子和审计报告；换机器仍可按命令复跑。

它不承担实验设计、样本量估算、论文写作、因果识别、复杂回归或数据库运维；这些不在本 Skill 的承诺范围内。

## 好作品

### 怎么用

默认路径只有三条命令（在 `/input` 输入、`/app/output` 输出）：

```bash
python /skills/weekly-skill/scripts/stat_inspect.py --input-dir /input --out /app/work/inspect.json
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output
python /skills/weekly-skill/scripts/stat_audit.py --output-dir /app/output --input-dir /input --rerun
```

- `stat_inspect.py` 只读体检：发现数据表、SQLite 多表、字段类型/单位、`output_contract` 字段，给出自动解析的 outcome/group/design 与 `suggested_spec`。
- `run_analysis.py` 端到端流水线：清洗（缺失/重复/异常/类型）→ 描述统计 → 正态性与方差齐性检验 → 按设计选择方法 → 效应量与 95% CI → Holm 成对比较 → SVG 图表 → 报告 → `result.json`。退出码 `0=complete`、`2=partial`、`1=failed`。
- `stat_audit.py` 独立审计：从 `clean_data.csv` 重算主分析、核对假设 p 值、图表 XML、报告内容、输入哈希、合同字段和代码文件；`--rerun` 会在临时目录重跑并逐字节比较确定性产物。结果写入 `audit_report.json/.md` 并回填 `result.json.audit`。

字段名/分组不符合任务语义时，用 `--spec` 显式指定；示例：

```json
{"outcome":"response","group":"group","design":"independent","alpha":0.05}
```

配对设计可用 `{"design":"paired","paired_columns":["pre","post"]}`。完整字段见 `examples/spec_reference.md`。

### 关键设计

| 题面类别 | 做法 | 产物 |
|---|---|---|
| 缺失值 | 识别空/NA/NaN/null/`-`/`?`/未检测等，以及数值哨兵 `-999` 等；按可用个案分析，不插补；数值型中的非数值文本计为缺失并记录 | `cleaning/cleaning_report.json`、`cleaning/row_map.csv`、字段表 |
| 异常值 | 分组内 Tukey 1.5×IQR + modified z 标记；默认保留并做排除敏感性；可配置 `exclude`/`keep` | `cleaning/outlier_flags.csv`、`analysis/sensitivity.json` |
| 重复记录 | 全列归一化后识别完全/近似重复；保留首次出现；删除行可追；主键冲突单列 | `cleaning/duplicate_groups.csv`、`cleaning/key_conflicts.json` |
| 统计假设 | 分组正态性、Levene（中位数中心化）、配对差值正态性；先检验后选法 | `result.json.assumptions`、`analysis/primary_inference.json` |
| 图表选择 | 分类×连续用箱线+个体点；分布用小倍数直方图；数值变量用相关热图；明确拒绝均值柱/饼图/3D/双 Y/rainbow | `figures/chart_selection.json`、`figures/*.svg`、图注 |
| 代码运行 | 纯标准库；可选 SciPy；固定种子；脚本副本/环境/复跑命令随输出保存 | `code/`、`provenance.json` |
| 数据库字段 | SQLite 只读读取表结构、声明类型、主键与 SQL；识别 `name/unit/description` 元数据表；字段表给分析类型、单位来源、缺失、唯一值 | `data/database_schema.json`、`data/fields.csv`、`result.json` |

### 统计口径

- 两组独立：正态且方差齐 -> Student t；正态但方差不齐 -> Welch t；否则 Mann-Whitney U。
- 三组及以上：正态且方差齐 -> one-way ANOVA；正态但方差不齐 -> Welch ANOVA；否则 Kruskal-Wallis；成对比较分别用 Student/Welch + Holm 或 Dunn + Holm。
- 配对：差值正态 -> paired t；否则 Wilcoxon 符号秩。
- 效应量：Hedges' g、rank-biserial、eta²/omega²、epsilon²、Cohen's d_z、matched-pairs rank-biserial、Cramér's V；每项给出定义、方向与 95% CI。
- 描述统计：n、缺失、均值、样本 SD、SEM、中位数、type-7 Q1/Q3、IQR、最小/最大、偏度、超额峰度、均值 95% CI；单位只取输入中明确给出的信息，未给写 `not supplied`。
- 结果解释：明确“统计显著不等于实际意义/因果”，CI 是估计量区间而非个体范围；自动识别、高缺失、主键冲突、异常值策略和未校正的探索性分析都会进入 `uncertainty` 与报告。

### 输入输出与边界

- 输入：`/input/case.json`、`/input/task.md`，以及 CSV/TSV/JSON/XLSX（旧 `.xls` 可选依赖 pandas+xlrd）、SQLite（可多表）；数据字典支持 JSON/YAML/CSV/Markdown 或 `case.json` 内嵌。
- 输出：`result.json`（含 `case_id` 与全部 `output_contract` 字段）、`report.md`、清洗表、字段/字典/数据库结构、描述与推断 JSON/CSV、SVG 图、图注、代码副本、原始快照与哈希、运行日志、可选审计报告。
- 不适用：因果推断、随机化推断、复杂回归、生存分析、混合模型、多重插补、贝叶斯模型；PDF/图片表格抽取；实验设计/样本量估算/论文写作。
- 失败处理：无 SciPy 时正态性退化为 D'Agostino-Pearson K²，n<8 且不可评估时改用分布无关方法；无可用表时写 `failed` 并保留原因；样本不足/全常数组/单位不明都显式记录，不编造。

## 好效果

> 以下只列本机实际运行过的验证，全部使用**自造示例**或本地公开数据；不包含平台分数、白板分数或未做过的检查。正式隐藏案例、白板对照和平台评分由评测方运行。

### 1) 三份自造数据 + 一个配对示例全流程跑通

命令（每份数据把 `--input-dir` 指向对应示例目录，输出到独立目录）：

```bash
python scripts/run_analysis.py --input-dir examples/regular --output-dir runs/regular
python scripts/run_analysis.py --input-dir examples/boundary --output-dir runs/boundary
python scripts/run_analysis.py --input-dir examples/missing_outlier --output-dir runs/missing_outlier
python scripts/run_analysis.py --input-dir examples/paired --output-dir runs/paired
python scripts/stat_audit.py --output-dir runs/<example> --input-dir examples/<example> --rerun
```

实际结果（来自运行生成的 `result.json` 与 `audit_report.json`）：

| 示例 | 输入→分析 | 主方法 / 假设 | 效应量（95% CI） | 审计 |
|---|---|---|---|---|
| regular | 54→54 行；无缺失/重复/异常 | one-way ANOVA；Shapiro 均未拒绝，Levene p=0.698 | eta² = 0.590 [0.475, 0.725]，p<0.001 | PASS 33 / FAIL 0 / WARN 0 |
| boundary | 18→18 行；小样本 n=5/6/7、有 ties、常数传感器列 | one-way ANOVA；Shapiro 均未拒绝，Levene p=0.655 | eta² = 0.717 [0.595, 0.888]，p<0.001 | PASS 33 / FAIL 0 / WARN 0 |
| missing_outlier | 46→45 行（删 1 条重复）；17 个缺失单元格，标记 6 个异常；主分析 n=42 | Kruskal-Wallis；至少一组拒绝正态，Levene p=0.367；异常值敏感性均显著 | epsilon² = 0.657 [0.534, 0.805]，p=1.4e-06 | PASS 32 / FAIL 0 / WARN 0 |
| paired | 14 对；差值 Shapiro p=0.626；标记 2 个配对差值异常 | paired t；效应量 d_z = -1.946 [-2.837, -1.055]，p<0.001 | 同上 | PASS 31 / FAIL 0 / WARN 0 |

补充：`missing_outlier` 的 `-999` 按缺失处理、空值/`NA` 不参与均值；`boundary` 的 `const_sensor` 常数列为常数协变量、未被当作结局；`paired` 明确输出配对斜率图与差值直方图，而不是两独立组 t。

### 2) 自测（真实跑过，全部退出码 0）

- `stat_core.py --self-test`：分布函数/尾概率与已知值、type-7 分位数、t/Welch、ANOVA、Levene、Mann-Whitney 精确 U、Holm、配对、卡方、缺失/哨兵、去重、字典解析。
- `stat_analysis.py --self-test`：三组独立分析、配对分析、箱线/直方图 SVG 解析。
- `stat_inspect.py --self-test`：自动识别 outcome/group/unit 与合同字段。
- `run_analysis.py --self-test`：端到端自造数据，检查 status、主问题、合同字段、图像、异常值、代码产物。
- `stat_audit.py --self-test`：审计算通过；篡改存储 p 值能被抓到；恢复后再次通过；`--rerun` 字节级比较通过。

### 3) 数据库/字段与真实数据形态验证

- SQLite：把 regular 数据写入真实 SQLite（`measurements` 表 + `field_metadata` 表）后运行；输出 `source_type=sqlite`，字段表给出 `TEXT`/`REAL` 声明类型，`database_schema.json` 给出表结构；审计 PASS 32。
- SQLite 脏数据：把 missing_outlier 数据写入 SQLite，数值列 `biomarker` 以 TEXT 存储；引擎解析为数值并标记 `stored_as_text_for_numeric=true`；n=42、Kruskal-Wallis p=1.4e-06；审计 PASS 31。
- `.xlsx`：将 regular 写成 xlsx 后运行成功（标准库 zip+XML，无 openpyxl 依赖）。
- 无 SciPy 降级：屏蔽 SciPy 后运行 regular/boundary，`shapiro_wilk` 自动改用 D'Agostino-Pearson；boundary 小样本改用 Kruskal-Wallis，流程不崩溃。
- 公开 UCI 数据形态（本地稳健性验证，非平台隐藏案例）：Iris（150 行，自动识别 petal_length × species；去重 1 行；Welch ANOVA eta²=0.942，p=1.6e-65；审计 PASS 32）；Wine（178 行，alcohol × class；one-way ANOVA eta²=0.607，p=3.3e-36；审计 PASS 32）；Concrete（1030 行，自动识别 age 14 个水平；去重 25 行；Kruskal-Wallis epsilon²=0.406，p=4.7e-79；审计 PASS 31）。这些数据只用于本地稳健性验证，不作为正式答案提交。

### 4) 与朴素脚本的本地示意对照（不是平台白板）

`examples/naive_baseline.py` 故意采用常见捷径：不去重、把空值/NA 当 0、`-999` 保留、不做假设检验、只做成对 t 且不校正、不给效应量/CI。在 `examples/missing_outlier` 上实际运行：

- 朴素脚本：n=46（未去重），T3 均值被 `-999` 与空值 0 拉到 **-35.09**；三组两两 p 约 0.038 / 0.496 / 0.485，没有任何效应量或 CI。
- 本 Skill：n=42（去重 1、有效缺失 3 个），T3 均值 33.76（含 250 异常值；敏感性分析排除后另算）；Kruskal-Wallis p=1.4e-06，epsilon²=0.657 [0.534, 0.805]，Holm 校正成对比较见 `analysis/pairwise.csv`。
- 该对照只说明“把脏数据直接喂给朴素脚本会怎样”，**不是平台基础 Agent 或白板分数**；公平的加载/不加载对照由评测方运行。

### 5) 提交包自检

- 赛题 `kit/selfcheck.py` 本地运行：**13 项检查，0 ERROR / 0 WARN**（`GITHUB_URL.txt` 已由主会话放置，本轮未创建/未修改）。完整记录见提交目录外的 `DONE-v2.md`。
- 包内只含文本文件；无 pdf/docx/pptx/png/jpg/xlsx、无软链接、无 `__pycache__`、无 `.git`、无令牌。
- 文件数、单文件大小、总体积均在赛题上限内（最终数字见 `DONE.md`）。
- 未提交、未 push GitHub；`GITHUB_URL.txt` 沿用主会话已有文件；正式平台测试未运行，不声称任何平台分数。

### 6) 已知限制（如实记录）

- 自动识别是启发式的；若任务语义与字段名不一致，应使用 `--spec` 并在报告中保留自动识别的不确定性。
- 主分析覆盖分组、配对、重复测量、相关与线性 OLS 回归；不做因果推断、生存分析、混合模型或非线性回归。
- 异常值只做分组内单变量标记（Tukey + modified z），不是错误模型；flag/exclude/keep 会改变结果，已提供敏感性。
- 正态性检验小样本功效低；无 SciPy 时用 D'Agostino-Pearson K² 近似；Levene 对偏态/离群敏感。
- 只对主分析的成对比较做 Holm 校正；其它结局/相关/关联是探索性，不做跨族校正。
- 旧 `.xls` 需要可选的 pandas+xlrd；未提供时该文件记入问题列表，不伪造解析结果。
- 多组总体检验在存在 n<5 的小组时改用分布无关检验，并把涉及该组的成对比较标为“只描述、不检验”；两组设计中任一组 n<5 或全部组均 n<5 时只报描述、不推断。

## 与评分维度的对应

> 以下证据均来自提交包内文件与本机实际运行（自造四例、SQLite/XLSX、UCI 形态、无 SciPy 子进程）；不声称任何平台分数。

### 实际效果（40 分：任务完成度 / 结果正确性 / 结果完整性 / 结果可核验性）
- **任务完成度**：默认三条命令即可完成体检→清洗→描述→假设→推断→效应量/CI→图表→报告→审计；四例全部 `status=complete`（regular/boundary/missing_outlier/paired），SQLite（含 TEXT 数值列）与 XLSX 输入的实际运行均通过。
- **结果正确性**：先判设计再选检验（独立两组 / 配对（宽表或长表同一 id 两次）/ ≥3 组 / 重复测量 / 相关 / 回归）；三组只做 ANOVA/Kruskal + Holm，不做两两 t 作为主检验；边界例（n=5/6/7、ties、常数列）与 `-999`/`<0.01` 缺失例均得到与假设检查一致的方法。
- **结果完整性与可核验性**：`result.json` 同时保留输入/清洗/字段/假设/推断/效应/CI/敏感性/图表/来源与 `output_contract` 字段；`report.md` 的主分析数字直接取自同一 `result.json`；`stat_audit.py` 从 `data/clean_data.csv` 复算并核对报告数字，四例审计为 PASS 33/33/32/31（0 FAIL / 0 WARN），`--rerun` 字节级一致。
- **七类情形**：缺失值（四类缺失分型）、异常值（分组 Tukey + modified z + 敏感性）、重复记录（全列归一化去重 + 行映射）、统计假设（Shapiro/Levene/差值正态性，含 n<3 与 n>5000 规则）、图表选择（箱线+个体点/小倍数直方图/散点+OLS/配对斜率/列联计数柱）、代码运行（纯标准库 + 可选 SciPy + 脚本副本/版本/种子）、数据库字段（SQLite 只读、声明类型、TEXT 数值解析、字段表与 schema）。

### 使用增益（25 分：质量增益 / 效率增益 / 增益可验证性）
- **质量增益**：同一份四例数据上，不加载 Skill 的基线脚本只算均值±SD 和未校正独立 t（`examples/baseline_agent.py`），假设检查 0/4、效应量+CI 0/4、多重比较校正 0/3；本 Skill 对应 4/4、4/4、3/3（见下节逐例数字）。
- **效率增益**：`stat_inspect.py` 只读体检 → `run_analysis.py` 一条命令生成 `result.json`/`report.md`/清洗表/推断 JSON/CSV/SVG 图/代码副本/来源 → `stat_audit.py` 独立审计；省去手工清洗、反复改方法、手工核对报告与结果的人工量。
- **增益可验证性**：`examples/baseline_agent.py` 与 `scripts/run_analysis.py` 对同一四例均可复跑；`examples/selftest_results.md` 记录实际输出；本包内不含平台预置答案或白板数字。

### 创新增益（15 分：新增能力 / 方法改进 / 创新证据）
- **新增能力**：设计识别不只看任务措辞——同一 id 出现两次的长表配对、同一 id 三个时点的重复测量（Friedman + Kendall's W + 配对 Wilcoxon/Holm）、线性 OLS 回归（系数 CI、R²、VIF、残差正态性、Breusch-Pagan）都在运行时自动识别并选择方法；缺失 token 分四类（缺失标记/数值哨兵/低于检出限/无法解析），任何一类都不当 0 或数值。
- **方法改进**：每个检验写入 `method_reason`；假设检查→方法选择链在 `assumptions` 中可追溯；效应量覆盖 Hedges' g、rank-biserial + Hodges-Lehmann、η²/ω²、ε²、Cohen's d_z、matched-pairs rank-biserial、Kendall's W、R²、OR/RR、Cramér's V，并为每项给出适用的 95% CI；成对比较同时报告原始 p 与 p(Holm)。
- **创新证据**：`scripts/stat_selftest.py` 的 80 项边界自测全部通过（含无 SciPy 子进程、n=5001 警告、全部指定缺失 token、长表配对/重复测量/回归/相关/关联、`n<5` 拒绝推断、报告-结果一致）；`missing_outlier` 例中基线 T3 均值被 `-999` 拉到 -35.09，本 Skill 清洗后为 33.76，并给出 Kruskal p=1.4e-06 与 ε²=0.657 [0.534, 0.805]。

### 可靠体验（10 分：调用与易用性 / 运行稳定性 / 异常处理）
- **调用与易用性**：`SKILL.md` 开头 8 行给触发条件与三条默认命令；字段表、检验选择表、缺失分类表移到 `references/`；只有默认三条命令和 `--spec` 可选路径，不要求手工改脚本或改 `result.json`。
- **运行稳定性**：全部算法只用 Python 标准库，SciPy 仅用于提升 Shapiro-Wilk；无 SciPy 子进程实测走 D'Agostino-Pearson K² 并完成流水线；固定随机种子；`--rerun` 字节比较通过；四例 + SQLite/XLSX/UCI 形态均跑通。
- **异常处理**：n<3 不做 Shapiro、n>5000 只警告；Levene 不可评估时写“无法评估”；两组任一 n<5 或所有组 n<5 只报描述并写“无法检验”；常数列/零方差列不强行做 t/ANOVA；缺失/高缺失/单位缺失/主键冲突/SQLite 失败/输入无表均分别记录；退出码 `0=complete`、`2=partial`、`1=failed`。

### 生态贡献（10 分：文档完整性 / 资源可复用性 / 分享推广价值）
- **文档完整性**：`SKILL.md`（≤220 行 / ≤9 KB）+ `references/missing_values.md`、`references/method_selection.md`、`references/fields_and_outputs.md` + `README.md` + `examples/spec_reference.md` + `examples/selftest_results.md`，依赖（仅标准库，SciPy 可选）、版本（1.1.0）、种子、路径与失败处理均写明。
- **资源可复用性**：`scripts/` 可直接拷入新环境；`examples/` 四份自造数据与 `baseline_agent.py` 可替换为同类数据；`run_analysis.py --input-dir ... --output-dir ...` 接受任意输入目录；`result.json` 保持 `output_contract` 字段与稳定别名。
- **分享推广价值**：沉淀了可审计的统计规范（缺失分型、先设计后检验、效应量+CI 绑定结论、报告数字同源审计、异常策略敏感性）与失败案例（基线把 `-999` 当数值、配对当独立组、未校正多重比较），可直接用于新课题或教学。

## 与基线对照

> 基线定义：**不加载本 Skill 的 Agent 直接算均值±SD 和 t 检验**。本地用 `examples/baseline_agent.py` 复现该行为：跳过非数值文本、保留 `-999`/`9999` 等哨兵和重复行、不做假设检查、只做独立两样本 t、不做多重比较校正、不给效应量/CI；配对例把 `pre`/`post` 当独立组。两列数字均来自本机实际运行（自造四例），不是平台白板或平台分数。

| 指标 | 基线（不加载 Skill） | 本 Skill | 口径 |
|---|---:|---:|---|
| 假设检查覆盖率 | 0/4 | 4/4 | 四例是否记录正态性（或差值正态性）/方差齐性检查；本 Skill 写入 `assumptions` 并据其选方法 |
| 效应量 + 95% CI 覆盖率 | 0/4 | 4/4 | 主分析是否至少给出一个与设计匹配的效应量及其 95% CI（回归为系数 CI） |
| 报告-结果一致率 | 0/4 | 4/4 | 主分析数字存于同一结构化 result 对象且能被独立审计复算/核对；基线无 result 对象与审计 |
| 多重比较校正 | 0/3 个多组案例 | 3/3 个多组案例 | 多组两两比较是否报告校正后 p；配对例 k=2 不适用 |

逐例真实数字：

| 例子 | 基线（直接均值±SD + 独立 t） | 本 Skill（`run_analysis.py`） |
|---|---|---|
| regular | 3 组均值 10.05 / 11.31 / 13.56；3 个未校正 t 的 p=0.00284 / 7.7e-10 / 1.0e-05 | 单因素 ANOVA p<0.001；η²=0.590 [0.475, 0.725]；Holm p=0.00284 / 2.3e-09 / 2.1e-05 |
| boundary | 3 组均值 1.80 / 3.17 / 5.86；未校正 p=0.057 / 0.000145 / 0.00288 | 单因素 ANOVA p<0.001；η²=0.717 [0.595, 0.888]；Holm p=0.057 / 0.000436 / 0.00575 |
| missing_outlier | n=44；T3 均值 **-35.09**（保留 `-999` 和重复行，跳过非数值）；未校正 p=7.1e-06 / 0.508 / 0.497 | n=42；T3 均值 **33.76**；Kruskal p=1.4e-06；ε²=0.657 [0.534, 0.805]；Holm p=0.00301 / 8.0e-07 / 0.0486 |
| paired | 把 pre/post 当独立组：均值 49.08 / 52.51，独立 t 的 p=0.128 | 配对 t p<0.001；d_z=-1.946 [-2.837, -1.055]；差值正态性 p=0.626 |

基线指标为 `0/4` 的“报告-结果一致率”按“主分析数字是否存在于结构化 result 对象并被独立审计复算”定义：基线只输出控制台 JSON、没有 result 对象/审计；本 Skill 四例审计分别为 PASS 33/33/32/31。基线数字由 `examples/baseline_agent.py` 实际运行得到，本 Skill 数字来自 `v2_runs/*/result.json`（本地运行产物，未放入提交包）。
