# Local self-test and validation record

All data in the four `examples/*/` subdirectories are **self-made example data**.
Nothing in this file is an official hidden case, a platform whiteboard result or
a platform score.  The commands were actually executed on the local Windows
Python 3.11 environment described in `code/environment.json` of a run.

## 1. Example runs

For each example, the pipeline and audit were run into an output directory:

```bash
python scripts/run_analysis.py --input-dir examples/regular --output-dir runs/regular
python scripts/stat_audit.py --output-dir runs/regular --input-dir examples/regular --rerun
```

(the other examples use the same two commands with their own paths).  Results
from the actual `result.json` / `audit_report.json`:

| Example | Raw rows -> analysed | Cleaning summary | Primary method | Primary result | Audit |
|---|---:|---|---|---|---|
| regular | 54 -> 54 | no missing, duplicate or flagged outlier; Shapiro all p>0.05, Levene p=0.698 | one-way ANOVA | eta^2 = 0.590 [0.475, 0.725], p<0.001 | PASS 33 / FAIL 0 / WARN 0 |
| boundary | 18 -> 18 | 15 blank free-text notes; constant `const_sensor` kept as a numeric covariate, not an outcome; groups 5/6/7 with ties | one-way ANOVA | eta^2 = 0.717 [0.595, 0.888], p<0.001 | PASS 33 / FAIL 0 / WARN 0 |
| missing_outlier | 46 -> 45 | one duplicate removed; 17 missing cells; 6 flagged primary-outcome outliers; n=42 used | Kruskal-Wallis (normality rejected; Levene p=0.367) | epsilon^2 = 0.657 [0.534, 0.805], p=1.4e-06 | PASS 32 / FAIL 0 / WARN 0 |
| paired | 14 pairs | no duplicates/missing; 2 outlying paired differences flagged; difference Shapiro p=0.626 | paired t | Cohen's d_z = -1.946 [-2.837, -1.055], p<0.001 | PASS 31 / FAIL 0 / WARN 0 |

Additional facts from the generated outputs:

- `regular`: `result.json` has all 12 output-contract fields from its
  `case.json`; `contract_fill` shows direct/alias sources.
- `boundary`: 15 missing cells are the optional `note` text; `const_sensor` is
  not used as an outcome; unit for `score` is `points`, other units are
  `not supplied`.
- `missing_outlier`: the primary group means are T1 12.32, T2 15.27, T3 33.76
  mg/L; the T3 mean includes the 250.0 outlier and is used for illustration of
  sensitivity, not as a robust estimate.  The sensitivity analysis keeps the
  significance decision at alpha=0.05.  Pairwise Holm results and effect sizes
  are in `analysis/pairwise.csv`.
- `paired`: the report contains a paired measurement/difference table and a
  paired-slope figure; the columns are not treated as independent groups.
- Every example outputs SVG figures, a Chinese report, cleaning/field tables,
  analysis JSON/CSV, a code copy, provenance and a run log.

## 2. Script self-tests

| Script | Command | Result |
|---|---|---|
| `stat_core.py` | `--self-test` | `SELF-TEST OK stat_core 1.1.0`, exit 0 |
| `stat_analysis.py` | `--self-test` | `SELF-TEST OK stat_analysis 1.1.0`, exit 0 |
| `stat_inspect.py` | `--self-test` | `SELF-TEST OK stat_inspect 1.1.0`, exit 0 |
| `run_analysis.py` | `--self-test` | `SELF-TEST OK run_analysis 1.1.0`, exit 0 |
| `stat_audit.py` | `--self-test` | `SELF-TEST OK stat_audit 1.1.0`, exit 0 |
| `stat_selftest.py` | (no args or `--self-test`) | `SELFTEST OK stat_selftest 1.1.0 (80 checks)`, exit 0 |

The audit self-test does more than a smoke check: it tampers with the stored
primary p-value, confirms the audit changes to FAIL, restores the original and
re-runs the audit with `--rerun`, confirming PASS again.

## 3. Database, field and fallback checks

- **SQLite with declared types** (`selftest-sqlite`, a local development copy of
  the regular data): `measurements` table plus a `field_metadata` table with
  `name/unit/description`; result selected `measurements`, gave `TEXT`/`REAL`
  declared types in the field table and a full schema in
  `database_schema.json`; audit PASS 32.
- **SQLite dirty data with numeric-as-TEXT**: the `biomarker` column was
  declared `TEXT`, contained `NA`, `-999`, a blank, a duplicate and a high
  value; the engine parsed numeric strings, marked
  `stored_as_text_for_numeric=true`, kept 42 valid cases, flagged 6 outliers,
  and selected Kruskal-Wallis p=1.4e-06; audit PASS 31.
- **XLSX**: the regular data written as `.xlsx` was read successfully with the
  standard-library XLSX reader; audit not separately claimed for this run.
- **No SciPy**: with SciPy imports blocked in a local process (also embedded in
  `stat_selftest.py`), `shapiro_wilk` fell back to D'Agostino-Pearson K^2 for
  n>=8; the boundary small-sample run switched to Kruskal-Wallis and completed;
  the pipeline did not crash.
- **v2 hardened boundaries (`stat_selftest.py`, 80 checks)**: every required
  missing token (`NA`, `NaN`, `-999`, `-9999`, `9999`, `<LOD`, `<0.01`, `nd`,
  `N.D.`, `--`, empty, `未检出`, `未测量`) is classified and never treated as 0;
  independent 2-group ANOVA/Welch/Mann-Whitney selection; 3-group ANOVA and
  Kruskal + Holm; wide and long paired (same id twice); repeated measures with
  Friedman/Kendall's W; OLS regression with coefficient CI/R^2/VIF/BP; Pearson
  r + CI and Spearman rho with a linearity check; binary OR/RR + CI; n<5
  descriptive-only refusal; p-value formatting; report numbers matched against
  the stored result object; no-SciPy subprocess run.
- **Legacy `.xls`** is supported only when optional pandas+xlrd are available;
  that path was not asserted as verified in the submission environment.

## 4. Public UCI data shape checks (not hidden cases)

These are local robustness runs using public UCI Iris, Wine and Concrete data
(not the organizer's hidden cases; not included in the submission package and
not submitted as answers):

| Data | Rows | Resolved question | Cleaning | Method | Result | Audit |
|---|---:|---|---|---|---|---|
| Iris | 150 | petal_length x species | 1 duplicate removed -> 149 | Welch ANOVA (Levene p=4.9e-08) | eta^2=0.942, p=1.6e-65 | PASS 32 |
| Wine | 178 | alcohol x class | no duplicate | one-way ANOVA (Levene p=0.550) | eta^2=0.607, p=3.3e-36 | PASS 32 |
| Concrete | 1030 | compressive strength x age (14 levels) | 25 duplicates removed -> 1005 | Kruskal-Wallis | epsilon^2=0.406, p=4.7e-79 | PASS 31 |

The Concrete task has 14 distinct curing ages, including a group with n=2; the
engine permits n>=2 groups for distribution-free inference and records that
tiny group in the report.  A separate 2-level task on the same data is not
claimed.

## 5. Naive baseline illustration

`examples/naive_baseline.py` (not part of the Skill runtime) reads the dirty
example and replaces blanks/NA by 0, keeps `-999`, does not deduplicate, does
not check assumptions, and reports only pairwise p-values.  Actual output on
`examples/missing_outlier`:

- naive: n=46 (not deduplicated), T3 mean = -35.09, pairwise p-values
  0.0379 / 0.4956 / 0.4845 for T1-T2, T1-T3, T2-T3;
- Skill: n=42 after dedupe/missing, T3 mean = 33.76, Kruskal-Wallis p=1.4e-06,
  epsilon^2=0.657 [0.534, 0.805], Holm-corrected pairwise table, effect-size CIs.

`examples/baseline_agent.py` is the v2 unaided baseline used in `SUBMISSION.md`:
it skips non-numeric tokens (keeps `-999`/`9999` and duplicates), runs pooled
independent t tests, and reports no assumptions, effect sizes/CIs or
multiple-comparison correction.  On `missing_outlier` it gives n=44, T3 mean
-35.09 and unadjusted p=7.1e-06 / 0.508 / 0.497; on `paired` it treats pre/post
as independent groups (p=0.128).

This is an illustrative comparison of two local scripts on self-made data; it
is not the platform's base-Agent / whiteboard comparison.

## 6. Submission package self-check

`kit/selfcheck.py` on the final submission directory reported:

```text
13 checks, 0 ERROR, 0 WARN
```

At the time of that check the package had 35 text files, 0.49 MB total, largest
file 236 KB, no symlinks, no `__pycache__`, no `.git`, all UTF-8 and all Python
compiles.  `GITHUB_URL.txt` was already present from the main session and was
not created or modified by this v2 task.

## 7. Not claimed

- No platform hidden cases were available locally; no platform score or
  whiteboard number is claimed.
- No network access is used by the Skill; no external APIs.
- No Windows/Linux cross-platform compatibility test was run beyond the local
  Python execution; the code uses pathlib and standard-library modules only.
- The `.xls` optional path is not claimed as verified.  Repeated measures use
  Friedman/Kendall's W (not parametric repeated-measures ANOVA); regression is
  linear OLS only.
