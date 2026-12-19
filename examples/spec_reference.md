# `--spec` fields and defaults (example reference)

`run_analysis.py --spec FILE` accepts a JSON object.  All fields are optional;
the engine auto-resolves them from `case.json`, `task.md`, the column names and
the data dictionary.  Provide a spec only when you have checked the input and
the automatic choice is not what the task asks for.

This file is a reference for the self-made example data; it is not a platform
test case and it contains no precomputed answers.

## Minimal spec

For `examples/regular`:

```json
{
  "outcome": "response",
  "group": "group",
  "design": "independent"
}
```

For `examples/paired`:

```json
{
  "design": "paired",
  "paired_columns": ["pre", "post"]
}
```

Run it with:

```bash
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output --spec /app/work/spec.json
```

## Supported keys

| Key | Type | Meaning | Default |
|---|---|---|---|
| `outcome` / `outcome_column` / `outcome_col` | string | primary numeric outcome | task/column-name matching, then final numeric column |
| `group` / `group_column` / `group_col` | string | primary grouping column (independent design) | column-name matching with task text; at most 20 levels |
| `design` | string | `independent`, `paired`, `repeated`, `correlation`, `association`, `regression`, `descriptive` | inferred from structure/task |
| `paired_columns` / `paired` | array of 2 strings | columns measured on the same units (wide paired design) | task mentions "paired"; otherwise none |
| `repeated_columns` | array of 3+ strings | wide repeated-measures columns (e.g. `["t0","t1","t2"]`) | task mentions repeated measures / repeated ids with a time-like column |
| `predictors` | array of strings | predictors for linear OLS regression | task mentions regression/回归; otherwise named numeric columns, max 5 |
| `outcomes` | array of strings | numeric outcomes for the exploratory all-outcomes table | all numeric columns except group, IDs and constants |
| `alpha` | number | two-sided significance level | `0.05` |
| `seed` | integer | seed for bootstrap confidence intervals | `20261213` |
| `duplicate_policy` | string | `drop_exact` (drop normalized duplicates, keep first) or `keep` | `drop_exact` |
| `outlier_policy` | string | `flag` (keep, report sensitivity), `exclude` (primary excludes flagged), `keep` | `flag` |
| `multiple_comparison` | string | `holm` (the implemented correction for primary pairwise tests) | `holm` |
| `group_order` | array of strings | display/order of group levels | numeric ascending, else first appearance |
| `group_levels` | array of strings | restrict the primary analysis to these group levels (for a task that asks for a subset such as two named groups) | all levels |
| `exclude_columns` | array of strings | columns not considered as outcomes/groups | none |
| `units` | object | unit overrides, e.g. `{"response":"mg/L"}` | data dictionary / case.json / header |
| `missing_codes` | array | extra missing tokens in addition to the built-in list | built-in list |
| `data_source` / `data_table` | strings | select a file/table when SQLite or multi-file input has several candidates | task + row/column scoring |
| `primary` | object | nested form for `outcome`, `group`, `design`, `paired` | merged into the above |

## What the engine does with a spec

- It validates names against the actual columns; an unknown explicit column is
  recorded in `analysis.notes` and the engine falls back to automatic choice.
- It records the resolved configuration in `code/analysis_spec.json` and
  `analysis/spec_resolved.json`.
- It never changes the input files.  The same spec can be reused to reproduce
  the run with the generated `code/` copy.

## Design choices for the self-made examples

- `regular`: three independent groups, a normal-ish response with equal
  variances, a site column for a categorical association check.
- `boundary`: small groups, ties, a constant sensor column and no missing
  values; unit for `score` is supplied in the dictionary.
- `missing_outlier`: missing codes, a `-999` sentinel, an exact duplicate and a
  high outlier; the primary model uses available cases and flags outliers.
- `paired`: pre/post measurements on the same subjects; the engine checks the
  normality of differences and does not treat the columns as independent.
- Long-format data with a repeated id over 2 time levels (same id twice) is
  recognized as paired automatically; 3+ time levels are recognized as repeated
  measures and analyzed with Friedman/Kendall's W plus paired Wilcoxon/Holm.
- Regression is auto-detected only when the task asks for regression/预测; a
  spec can set `design: "regression"` with `outcome` and `predictors`.

These are local self-made examples only; platform cases are not included.
