# Fields, outputs, spec and failure handling

## Input discovery

- `/input/case.json`: `case_id`, `task`, `output_contract`, optional `units`,
  `data_dictionary`, `analysis_spec`, `group`, `outcome`, `design`.
- `/input/task.md`: task statement; the engine matches column names and design
  words (paired, repeated, correlation, association, regression) against it.
- Data: CSV/TSV/TXT/TAB, JSON records, XLSX/XLSM (standard-library zip+XML),
  legacy XLS (optional pandas+xlrd), SQLite `.db/.sqlite/.sqlite3` (multi-table,
  read-only; declared types preserved). Metadata/dictionary tables are not
  selected as the main data table.
- Dictionaries: JSON/YAML/CSV/Markdown named dictionary/codebook/schema/
  metadata/fields/variable; units may also be in `case.json` or a SQLite
  `name/unit/description` table.
- Units are only taken from explicit metadata; otherwise `not supplied`.

## `--spec` keys

`outcome`, `group`, `design` (`independent`, `paired`, `repeated`,
`correlation`, `association`, `regression`, `descriptive`), `paired_columns`,
`repeated_columns`, `predictors`, `outcomes`, `alpha`, `seed`,
`duplicate_policy` (`drop_exact`/`keep`), `outlier_policy`
(`flag`/`exclude`/`keep`), `multiple_comparison` (`holm`), `group_order`,
`group_levels`, `exclude_columns`, `units`, `missing_codes`, `data_source`,
`data_table`, `primary` (nested form). Full examples: `examples/spec_reference.md`.

## Output files (under `/app/output`)

```text
result.json                     case_id + output_contract fields + analysis
report.md                       Chinese report with tables, interpretation, limits
data/clean_data.csv             deduplicated table; missing left empty
data/raw_snapshot/              byte-for-byte input snapshots
data/fields.csv                 field/role/type/unit/missing/unique/declared type
data/data_dictionary.json       field metadata + units
data/database_schema.json       SQLite tables, declared types, keys, SQL
cleaning/cleaning_report.json   missing classes/duplicates/outliers/key conflicts
cleaning/row_map.csv            original row -> kept/removed with reason
cleaning/duplicate_groups.csv   duplicate groups and kept row
cleaning/outlier_flags.csv      primary-analysis outlier flags
cleaning/key_conflicts.json     conflicting repeated IDs (unless long design)
analysis/spec_resolved.json     resolved configuration
analysis/descriptive.json/.csv  overall and by-group descriptive statistics
analysis/primary_inference.json full primary result: assumptions/test/effects/CIs
analysis/all_group_tests.json   exploratory tests for every numeric outcome
analysis/pairwise.csv           pairwise table with raw and Holm p
analysis/correlations.json      correlations with n, p, CI, linearity check
analysis/associations.json      categorical association tests and OR/RR/Cramer's V
analysis/sensitivity.json       outlier flag/exclude sensitivity
figures/*.svg                   pure-text SVG figures
figures/chart_selection.json    chart rationale and avoided chart types
figures/captions.md             captions with n / error definition / test
code/*                          scripts used, spec, environment, reproduce.sh
provenance.json                 hashes, versions, seed, no network
logs/run_log.json               steps, timing, warnings
logs/change_log.jsonl           duplicate/outlier changes
audit_report.json/.md           written by stat_audit.py
```

`result.json` always has `case_id` and `status` (`complete`/`partial`/`failed`),
and contains: `data`, `cleaning`, `fields`, `data_dictionary`,
`database_schema`, `descriptive`, `primary_analysis`, `assumptions`,
`inference`, `effect_sizes`, `confidence_intervals`, `sensitivity`,
`correlations`, `associations`, `all_group_tests`, `figures`, `charts`,
`code_paths`, `report`, `quality_checks`, `uncertainty`, `limitations`,
`provenance`, `sample_size` (rows_input/rows_cleaned/primary_n),
`contract_fields`, `contract_fill`. Every `output_contract` field is written at
top level with a `contract_fill` source record or a visible fallback.

## Exit codes and failure handling

- `run_analysis.py`: `0=complete`, `2=partial`, `1=failed`.
- No usable table -> `status=failed`; no fabricated statistics.
- No SciPy -> D'Agostino-Pearson K^2 (n>=8); if normality is not assessable,
  distribution-free test; the fallback is recorded.
- SQLite unreadable/empty -> record candidates and error; no data invented.
- n<5 rule -> descriptive only, status `partial`, "无法检验"; tiny groups in a
  multi-group overall test are flagged and a distribution-free test is used.
- All-constant groups -> descriptive only; no variance-based test fabricated.
- Units unknown -> `not supplied`; no unit guessing or conversion.
- Unknown output-contract field -> keep the field with a visible fallback in
  `contract_fill`; never fake values.
- `stat_audit.py`: `0` means no FAIL; `--rerun` reruns the full pipeline in a
  temp directory and byte-compares deterministic artifacts.
