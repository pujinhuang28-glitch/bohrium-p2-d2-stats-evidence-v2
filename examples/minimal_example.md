# Minimal call example (self-made data, not an official case)

This example uses the four files in `examples/regular/` as the input directory.
They are **self-made** data, not an official platform case and not a precomputed
answer.  The values below are illustrative only.

## Input

```text
case.json            case_id = selftest-regular, output_contract, units
task.md              compare `response` across `group`
data.csv             54 rows, 3 groups x 18, no missing values
data_dictionary.json field descriptions and units (mg/L, AU, %)
```

Put these files in `/input`, then run the default path:

```bash
python /skills/weekly-skill/scripts/stat_inspect.py --input-dir /input --out /app/work/inspect.json
python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output
python /skills/weekly-skill/scripts/stat_audit.py --output-dir /app/output --input-dir /input --rerun
```

`stat_inspect.py` reports:

```text
suggested_spec: {"outcome":"response","group":"group","design":"independent",
                 "paired_columns":[],"alpha":0.05,"outlier_policy":"flag",
                 "duplicate_policy":"drop_exact","multiple_comparison":"holm"}
```

## Illustrative output (example run; self-made data)

`run_analysis.py` prints:

```text
status=complete case_id=selftest-regular report=report.md result=result.json
```

Selected fields in `/app/output/result.json`:

```json
{
  "case_id": "selftest-regular",
  "status": "complete",
  "primary_question": {
    "outcome": "response",
    "group": "group",
    "design": "independent",
    "alpha": 0.05
  },
  "primary_analysis": {
    "method": "oneway_anova",
    "n_used": 54,
    "inference": {"method": "oneway_anova", "p": 1.300311403436497e-10},
    "effect_sizes": {
      "primary_effect": "eta_squared",
      "value": 0.5904418400128698,
      "ci95": [0.4748252028284376, 0.7250039637305324]
    }
  }
}
```

The corresponding generated files include:

```text
report.md
data/clean_data.csv
data/fields.csv
analysis/descriptive.json
analysis/primary_inference.json
analysis/pairwise.csv
figures/fig1_group_comparison.svg
figures/fig2_distributions.svg
figures/fig3_correlation_heatmap.svg
code/run_analysis.py
provenance.json
```

`stat_audit.py --rerun` reports `audit: PASS (PASS 33 / FAIL 0 / WARN 0)` for
this self-made example.  This is a local validation result, not a platform
score.

## What this example demonstrates

1. Task text says "compare `response` across `group`" and the engine resolves
   the primary question from the actual files.
2. Normality and Levene tests are recorded before the method is selected.
3. The engine reports an effect size and 95% CI, not only a p-value.
4. The output includes cleaning, fields, code, figures, report, `result.json`
   and a reproducible run record.

## When to use `--spec`

If `stat_inspect.py` resolves a different group or outcome than the task means,
create a spec such as:

```json
{"outcome": "response", "group": "group", "design": "independent", "alpha": 0.05}
```

and rerun with `--spec /app/work/spec.json`.  Do not edit scripts or
`result.json` by hand.
