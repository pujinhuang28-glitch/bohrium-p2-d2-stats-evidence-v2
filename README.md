# Stats Evidence Analyst - README

`stats-evidence-analyst` is a small, auditable statistical-analysis Skill for
research tables.  It takes the task and data supplied under `/input`, performs
data-quality handling, checks statistical assumptions, selects a design-matched
test, reports effect sizes with 95% confidence intervals, writes a human-readable
report, and leaves enough machine-readable evidence for another person to
recompute the numbers.

The Skill is written for the official cases described by the challenge
(CSV/TSV/JSON/XLSX snapshots and actual SQLite databases) but also works on any
similarly structured table.  It is **not** a general-purpose causal-inference or
machine-learning package.

## Installation

Copy the submission directory to `/skills/weekly-skill` (the evaluator does
this) or run the scripts from their checkout.  No network access is required.

Requirements:

- Python 3.10 or newer (the engine was run locally with Python 3.11).
- No required third-party package; the analysis and SVG rendering use only the
  standard library.
- Optional: `scipy` 1.10 or newer for Shapiro-Wilk p-values.  Without SciPy the
  engine uses D'Agostino-Pearson K^2 (n>=8) and a distribution-free test when
  normality is not assessable.
- Optional: `PyYAML` for YAML data dictionaries (a limited built-in parser is
  used otherwise).
- Optional: `pandas` + `xlrd` for legacy `.xls` files; `.xlsx` is read with the
  standard library.

No output-contract field, unit, data value or statistical result is hard-coded
for any particular dataset.

## Quick start

The runtime contract is `/skills/weekly-skill`, `/input`, `/app/work` and
`/app/output`.  The shortest path is three commands:

```bash
python /skills/weekly-skill/scripts/stat_inspect.py --input-dir /input --out /app/work/inspect.json
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output
python /skills/weekly-skill/scripts/stat_audit.py --output-dir /app/output --input-dir /input --rerun
```

`stat_inspect.py` is read-only.  It prints the candidate tables, the chosen
table, field types, units, the resolved outcome/group/design and the
output-contract fields.  Add `--json` to print the complete inspection object.

If the automatic outcome/group/design does not match `task.md`, write a JSON
specification and pass it to the same pipeline command:

```bash
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output --spec /app/work/spec.json
```

The supported keys and defaults are listed in `examples/spec_reference.md`.
The resolved configuration is saved in `analysis/spec_resolved.json` and
`code/analysis_spec.json`, so a later run can reproduce it.

## Input contract

The following files are discovered automatically, not by a fixed filename:

- `/input/case.json`: `case_id`, `task`, `output_contract`, and optional
  `units`, `data_dictionary`, `analysis_spec`, `group`, `outcome`, `design`.
- `/input/task.md`: the task statement.
- Data: `.csv`, `.tsv`, `.txt`, `.tab`, `.json`, `.xlsx`, `.xlsm`, `.xls`
  (legacy `.xls` optional), `.db`, `.sqlite`, `.sqlite3`.  SQLite files may
  contain several tables; dictionary/metadata tables are not selected as the
  main data table when a data table is available.
- Dictionaries: JSON/YAML/CSV/Markdown files with names containing
  `dictionary`, `codebook`, `schema`, `metadata`, `fields` or `variable`.
  Field metadata can also be supplied inside `case.json` or in a SQLite table
  with `name`/`field`/`column` and `unit`/`units` columns.

Units are taken only from explicit metadata: a data dictionary, `case.json`, a
`unit`-like SQLite metadata table, or a unit written in the column header in
parentheses/brackets.  If none is present, the output says `not supplied`; the
engine never invents a unit.

The field table records the original name, normalized name, role, analysis
type, declared type, unit and unit source, missing count/rate, unique count,
sample values, and whether a numeric field was stored as text.  For SQLite this
includes the declared SQLite type (`TEXT`, `REAL`, `INTEGER`, ...).  See
`data/fields.csv` and `data/database_schema.json`.

## Data-quality rules

- **Missing data**: blanks, `NA`, `N/A`, `NaN`, `null`, `none`, `missing`,
  `unknown`, `-`, `--`, `nd`, `N.D.`, `?`, `未检测`, `未测`, `未测量`, `未检出`,
  `缺失` and similar tokens are `missing_token`.  `-999`, `-9999`, `-99999` and
  `9999` are `numeric_sentinel`; strings such as `<LOD` and `<0.01` are
  `below_detection_limit`; unparseable numeric text is `invalid_text`.  All four
  categories are counted separately per field in `cleaning_report.json` and are
  never converted to 0 or treated as numeric observations.  Numeric text that
  cannot be parsed becomes missing and is counted as invalid.  Analyses use
  available cases; **no imputation is performed**.
- **Duplicate records**: rows that agree in every column after Unicode/whitespace
  normalization and numeric rounding are treated as duplicates.  The first
  occurrence is kept by default; every dropped row appears in
  `cleaning/duplicate_groups.csv` and `cleaning/row_map.csv`.  Use
  `duplicate_policy: keep` to retain them.  Repeated IDs with conflicting values
  are not silently collapsed: they are listed in `cleaning/key_conflicts.json`.
- **Outliers**: within each primary group, Tukey 1.5 x IQR fences and a modified
  z score (|z| > 3.5) flag observations.  This is a **flag**, not an automatic
  deletion.  The default primary analysis keeps flagged values; a second
  analysis excludes them and is written to `analysis/sensitivity.json`.  The
  policy can be set to `exclude` or `keep` via `--spec`.
- **Sample-size / zero-variance checks**: n<5 in a two-group design, or all
  groups <5 in a multi-group design, means descriptive statistics only and the
  report explicitly says "cannot test"; all-constant groups are reported
  descriptively and no variance-based test is fabricated.  When a multi-group
  overall test includes a tiny group (n<5) it switches to a distribution-free
  overall test, flags the tiny group in `warnings`, and marks pairwise
  comparisons involving it as descriptive-only (not tested); the reason is
  recorded.  Groups with n<8 do not receive data-driven outlier flags; this is
  stated in the report.

All input files are copied byte-for-byte to `data/raw_snapshot/` and hashed in
`provenance.json`.  Original files are never modified.

## Analysis methods

| Structure | Assumption checks | Primary test | Effect size / interval |
|---|---|---|---|
| 2 independent groups | Shapiro-Wilk (or D'Agostino-Pearson fallback), Levene/Brown-Forsythe | Student t if normal + equal variance; Welch t if normal + unequal variance; Mann-Whitney otherwise | Hedges' g with large-sample CI, or rank-biserial with bootstrap CI + Hodges-Lehmann; mean-difference CI from the same t test |
| 3+ independent groups | same checks | one-way ANOVA if normal + equal variance; Welch ANOVA if normal + unequal variance; Kruskal-Wallis otherwise (never pairwise t as the primary test) | eta^2 / omega^2 with bootstrap CI; epsilon^2 with bootstrap CI; Holm-corrected pairwise tests (raw p and p(Holm)) |
| Paired observations (wide or long with the same id twice) | Shapiro-Wilk on paired differences | paired t if differences normal; Wilcoxon signed-rank otherwise | Cohen's d_z or matched-pairs rank-biserial, with CI; mean difference CI |
| Repeated measures (3+ conditions) | design identified from repeated ids/time or repeated columns; Friedman is distribution-free | Friedman with tie correction; post-hoc paired Wilcoxon + Holm | Kendall's W with bootstrap CI; matched-pairs rank-biserial |
| Two numeric variables | scatter + quadratic-term linearity check | exploratory correlation | Pearson r with Fisher-z CI; Spearman rho |
| Two categorical variables | expected-cell check | Pearson chi-square; Fisher exact for sparse 2x2 | Cramer's V with bootstrap CI; odds ratio and risk ratio with 95% CI |
| Linear regression | scatter + quadratic/residual checks; VIF; Breusch-Pagan | OLS with coefficient t CIs, R^2, overall F, n | coefficient CI, R^2/adj R^2, residual diagnostics (no causal claim) |

Key points:

- Assumptions are tested before choosing the primary method; the selected
  method, the p-values behind the decision and the reason are all recorded in
  `result.json.assumptions` and `analysis/primary_inference.json`.
- Multi-group pairwise p-values are Holm-adjusted within the primary family.
- `p < 0.05` is never described as proof.  Reports distinguish statistical
  significance from practical importance and state that observational
  associations are not causal proof.
- 95% CIs are described as intervals for the estimated quantity (mean
  difference, standardized effect, mean, etc.), **not** as individual reference
  ranges.
- For non-normal data the primary effect is a rank effect (rank-biserial or
  epsilon^2); a mean-difference interval, when shown, is labelled as a
  descriptive complement rather than the primary test.
- The all-outcomes table is exploratory; no cross-outcome multiplicity
  correction is applied.  The primary family is corrected.

## Charts

The runtime emits text SVG only (no binary images):

- group comparison: box plot with individual observations, deterministic jitter
  and n labels; all points are shown for small groups instead of mean-only bars;
- distribution: small-multiple histograms with shared bins;
- correlation: annotated Pearson heatmap with a fixed [-1, 1] diverging scale;
- paired design: slope plot and paired-difference histogram;
- repeated measures: per-condition box plots with individual points and small-multiple histograms;
- regression: outcome vs first predictor scatter with OLS line;
- categorical association: grouped count bars for the contingency table (no pie/3D);
- numeric-only/correlation design: distribution and scatter with an OLS line.

`figures/chart_selection.json` records the recommended chart types, reasons,
alternatives, avoided chart types (mean-only bars, pie, 3D, dual y-axis,
rainbow colormap) and the small-n rule.  `figures/captions.md` states n, the
error/interval definition and the test/correction used.

## Outputs

The main files under `/app/output` are:

```text
result.json                      # case_id + all output_contract fields + analysis
report.md                        # Chinese report with tables, interpretation, limits
data/clean_data.csv              # deduplicated analysis table (missing left empty)
data/raw_snapshot/               # byte-for-byte input snapshots
data/fields.csv                  # field/unit/type/missing/unique table
data/data_dictionary.json        # field metadata + units
data/database_schema.json        # SQLite tables, declared types, primary keys, SQL
cleaning/cleaning_report.json    # missing/duplicate/outlier/key-conflict/type summary
cleaning/row_map.csv             # original row -> kept/removed, with reason
cleaning/duplicate_groups.csv    # duplicate groups and kept row
cleaning/outlier_flags.csv       # primary-analysis outlier flags
cleaning/key_conflicts.json      # conflicting rows for repeated IDs
analysis/spec_resolved.json      # resolved outcome/group/design/alpha/seed
analysis/descriptive.json/.csv   # overall and by-group descriptive statistics
analysis/primary_inference.json  # full primary result: assumptions, test, effects, CIs, pairwise
analysis/all_group_tests.json    # exploratory overall tests for every numeric outcome
analysis/pairwise.csv            # pairwise table
analysis/correlations.json       # correlations with n, p, CI
analysis/associations.json       # categorical association tests
analysis/sensitivity.json        # outlier flag/exclude sensitivity
figures/*.svg                    # figures
figures/chart_selection.json     # chart rationale
figures/captions.md              # captions
code/*                           # scripts used, spec, requirements, environment, reproduce.sh
provenance.json                  # hashes, versions, seed, no network
logs/run_log.json                # steps, timing, warnings
logs/change_log.jsonl            # duplicate/outlier changes
audit_report.json/.md            # created by stat_audit.py
```

`result.json` always has `case_id` and `status` (`complete`, `partial` or
`failed`).  The following top-level keys are present when the corresponding
stage runs: `data`, `cleaning`, `fields`, `data_dictionary`, `database_schema`,
`descriptive`, `primary_analysis`, `assumptions`, `inference`, `effect_sizes`,
`confidence_intervals`, `sensitivity`, `correlations`, `associations`,
`all_group_tests`, `figures`, `charts`, `code_paths`, `report`,
`quality_checks`, `uncertainty`, `limitations`, `provenance`, `contract_fields`
and `contract_fill`.

Every `output_contract` field is written at the top level.  A direct or alias
mapping is recorded in `contract_fill`; if a required field has no exact
mapping, the result keeps a visible, structured fallback instead of omitting it.
Unknown types are coerced only where the contract says so.  `result.json` also
contains broad aliases (`database_fields`, `quality_report`, `cleaned_table`,
`assumption_checks`, ...) for common contract names.

## Reproducibility and audit

- `analysis_spec.json` contains the resolved configuration and fixed bootstrap
  seed (`20261213` by default).  There is no other randomness.
- `code/reproduce.sh` reruns the pipeline and audit from the copied scripts.
- `stat_audit.py` reads `data/clean_data.csv`, recomputes the primary
  descriptive and inferential values, checks the assumption p-values, validates
  SVG/XML, checks report content, input hashes, contract fields and code files.
  With `--rerun` it runs the pipeline into a temporary directory and
  byte-compares `clean_data.csv`, the analysis JSON files, `report.md` and all
  SVG files.  It writes `audit_report.json/.md` and backfills
  `result.json.audit`.
- The audit only audits what is present; it does not fabricate a pass if a
  recomputation is impossible.  A failed recomputation is a FAIL; missing input
  access is a WARN.

## Self-tests

Every script has a `--self-test` that needs no input data and writes only to a
temporary directory:

```bash
python /skills/weekly-skill/scripts/stat_core.py --self-test
python /skills/weekly-skill/scripts/stat_analysis.py --self-test
python /skills/weekly-skill/scripts/stat_inspect.py --self-test
python /skills/weekly-skill/scripts/run_analysis.py --self-test
python /skills/weekly-skill/scripts/stat_audit.py --self-test
python /skills/weekly-skill/scripts/stat_selftest.py
```

The core self-test compares distribution/tail functions to known values, checks
quantiles, t/Welch/ANOVA/Levene/Mann-Whitney/Holm/paired/chi-square/Friedman/OLS
routines and all missing-token/sentinel/below-detection classes.  The pipeline
self-test builds a small three-group table with a missing value, a duplicate and
an outlier and checks the resolved question, effect size, figures and contract
fields, plus long-paired/repeated/regression/small-n cases.  The audit self-test
tampers with a stored p-value and verifies that the audit catches it, then
restores and reruns the audit.  `stat_selftest.py` runs 80 end-to-end checks
covering the four examples and every hardened boundary, including a subprocess
run with SciPy imports blocked.

## Local validation (self-made examples only)

The full results and exact commands are recorded in
`examples/selftest_results.md`.  Summary of the actual local runs:

| Example | Rows | Method | Primary result | Audit |
|---|---|---|---|---|
| regular | 54 -> 54 | one-way ANOVA | eta^2 = 0.590, 95% CI [0.475, 0.725], p < 0.001 | PASS 33/FAIL 0/WARN 0 |
| boundary | 18 -> 18 | one-way ANOVA | eta^2 = 0.717, 95% CI [0.595, 0.888], p < 0.001 | PASS 33/FAIL 0/WARN 0 |
| missing_outlier | 46 -> 45 | Kruskal-Wallis | epsilon^2 = 0.657, 95% CI [0.534, 0.805], p = 1.4e-06 | PASS 32/FAIL 0/WARN 0 |
| paired | 14 pairs | paired t | Cohen's d_z = -1.946, 95% CI [-2.837, -1.055], p < 0.001 | PASS 31/FAIL 0/WARN 0 |

Additional local checks (not platform scores): SQLite input with declared
types, a SQLite table whose numeric field is stored as TEXT, an `.xlsx` input,
a dirty SQLite version of the missing/outlier example, a no-SciPy fallback run,
and a three-group real-data-like run with 14 age levels.  All completed without
crashing; the audits of the regular, boundary, dirty and paired examples pass
with `--rerun`.  The 14-level UCI-like Concrete validation (1030 raw rows, 25
duplicates removed, 14 age levels) also passed the independent audit.

## Known limits

- No causal identification, randomization inference, complex survey weights,
  survival analysis, mixed models, multiple imputation or Bayesian inference.
  Repeated measures use Friedman/Kendall's W rather than a parametric
  repeated-measures ANOVA with sphericity; regression is linear OLS only.
- The automatic field/group/outcome selection is heuristic; verify it against
  `task.md` and use `--spec` when needed.  The tool reports the uncertainty
  when a variable was not named in the task text.
- Outlier detection is univariate and data-driven; it is not an error model.
  Flag/exclude/keep can change results and is always shown in the sensitivity
  section.
- The default duplicate rule compares complete rows; rows that differ only in a
  field the researcher considers non-identifying would not be collapsed.  Use
  domain judgement and the row map.
- Multiple comparisons are corrected within the primary pairwise family; other
  outcomes and correlations are exploratory.  This is stated in the report.
- Normality tests have low power in small samples and high power in very large
  samples; a non-significant result does not prove normality.  The D'Agostino
  fallback is an approximation and is only used when SciPy is unavailable.
- Units are not guessed.  A missing unit is reported as `not supplied` and the
  conclusion is limited accordingly.
- The Skill does not parse PDFs or images, and does not write editable Office
  files.  Runtime outputs include SVG, JSON, CSV, Markdown and text code.
- Only text files are in the submission package; no binary is included.

## Files and version

- `SKILL.md`: concise entry point and runtime procedure (≤220 lines / ≤9 KB).
- `references/`: missing-value classification, method-selection and
  fields/output reference tables moved out of SKILL.md.
- `scripts/stat_core.py`: distributions, tests, effects, parsing, cleaning.
- `scripts/stat_analysis.py`: configuration, pipeline, SVG, report, result.
- `scripts/run_analysis.py`: one-command entry point.
- `scripts/stat_inspect.py`: read-only inspection.
- `scripts/stat_audit.py`: independent audit and optional rerun.
- `scripts/stat_selftest.py`: 80-check extended end-to-end self-test suite.
- `examples/`: four self-made example inputs, a minimal example, a spec
  reference, `baseline_agent.py` (unaided baseline), `naive_baseline.py` and
  validation notes.
- Version `1.1.0`.  `python scripts/stat_core.py --version` (and the other
  scripts) prints the version.  `code/environment.json` records the runtime
  actually used for a run.

Maintenance: keep the statistical functions and their self-tests together in
`stat_core.py`; if a new design is added, add its assumption check, effect-size
definition, CI method and a pipeline self-test before documenting it.  Do not
add dataset-specific answers or hard-coded statistics.
