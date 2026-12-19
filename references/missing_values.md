# Missing values, sentinels and censored values

Every cell that cannot be used as a numeric observation is classified into one
of four categories. None of them is ever converted to 0 or kept as a numeric
observation. Counts are written per field to
`cleaning/cleaning_report.json` (`missing_reasons`) and summarized in the
report.

| Category | Examples | Handling |
|---|---|---|
| `missing_token` | empty string, `NA`, `N/A`, `NaN`, `null`, `none`, `missing`, `unknown`, `-`, `--`, `---`, `?`, `.`, `nd`, `N.D.`, `未检测`, `未测`, `未测量`, `未检出`, `缺失`, `无` | missing; excluded from the analysis (available-case) |
| `numeric_sentinel` | `-999`, `-9999`, `-99999`, `9999` | missing for numeric fields; recorded separately from tokens |
| `below_detection_limit` | `<LOD`, `<LOQ`, `<DL`, `<0.01`, `<=0.01`, `≤0.01` | treated as missing/below limit, not as 0 or as the limit value; recorded separately |
| `invalid_text` | any other unparseable text in an otherwise numeric field | missing and counted as invalid; never coerced to 0 |

Rules:

- Missing tokens are recognized case-insensitively after NFKC normalization.
- A numeric column can contain missing tokens, sentinels, below-detection
  strings and a few invalid texts and still be typed as numeric; the numeric
  parse rate treats sentinels and below-detection strings as numeric-like so a
  few such cells do not turn the column into a categorical field.
- `missing_codes` in `case.json`/spec can add site-specific tokens; they are
  counted as `missing_token`.
- Analyses use available cases (complete-case per analysis); **no imputation**
  is performed.
- Missing counts are reported at input level (before dedupe) and analysis level
  (after dedupe); `cleaning/row_map.csv` and `cleaning/missing_examples` keep
  the original cell text and category.
- High-missing fields (>50% missing in the analysis table) are listed in
  `cleaning.high_missing_columns` and the report; no automatic deletion or
  filling is done.
- Numeric fields stored as TEXT in SQLite are parsed to numbers and flagged
  with `stored_as_text_for_numeric=true`; unparseable text follows the rules
  above.
- Empty values in `data/clean_data.csv` mean missing; the original values remain
  in `data/raw_snapshot/`.

Small-sample rule: n<5 in a two-group design, or all groups <5 in a multi-group
design, means descriptive statistics only and the report explicitly says
"无法检验（cannot test）". In a multi-group overall test with at least one
n<5 group, the engine uses a distribution-free overall test, flags the tiny
group in `warnings`, and marks pairwise comparisons involving it as
descriptive-only (not tested). n<3 is never given a Shapiro-Wilk p-value;
n>5000 produces a warning, not a hard failure.
