# Design identification and test selection

**Determine the design first, then choose the test.** The resolved design and
reason are written to `result.json.primary_question` and
`analysis/spec_resolved.json`.

## 1. Design identification

| Design | How it is recognized | Primary analysis |
|---|---|---|
| Independent two groups | a categorical group with 2 levels | Student/Welch t or Mann-Whitney U |
| Independent 3+ groups | a categorical group with 3-20 levels | one-way/Welch ANOVA or Kruskal-Wallis; never pairwise t as the overall test |
| Paired two levels (wide) | two numeric columns named/flagged as paired, or a spec `paired_columns` | paired t or Wilcoxon signed-rank |
| Paired two levels (long) | same id appears twice, one row per level of a time/condition column | same as wide paired; complete pairs only |
| Repeated measures (3+ conditions) | same id appears at 3+ time/condition levels, or `repeated_columns` | Friedman + Kendall's W; paired Wilcoxon + Holm post-hoc |
| Correlation | task asks correlation/relationship between numeric variables | Pearson r (Fisher-z CI) + Spearman rho + quadratic linearity check |
| Association | two categorical variables and task asks association | chi-square; sparse 2x2 uses Fisher exact; OR/RR + CI |
| Regression | task asks regression/prediction; spec `predictors` | linear OLS with coefficient CIs, R^2, VIF, residual diagnostics |
| Descriptive | no usable group/pair/association structure | descriptive statistics and charts only |

## 2. Assumptions and tests

| Structure | Assumption checks | Test choice |
|---|---|---|
| Independent 2 groups | Shapiro-Wilk per group (n<3 not run; D'Agostino-Pearson K^2 fallback when SciPy is absent and n>=8), Levene/Brown-Forsythe (median-centered) | normal + equal variance -> Student t; normal + unequal -> Welch t; otherwise Mann-Whitney U |
| Independent 3+ groups | same checks; tiny-group rule | normal + equal -> one-way ANOVA; normal + unequal -> Welch ANOVA; otherwise Kruskal-Wallis |
| Paired | Shapiro-Wilk on paired differences | differences normal -> paired t; otherwise Wilcoxon signed-rank |
| Repeated measures | Friedman is distribution-free; sphericity is not assumed | Friedman; post-hoc paired Wilcoxon with Holm |
| Correlation | scatter + quadratic-term test (`b2 = 0`) | Pearson r with Fisher-z CI; Spearman rho; n<5 descriptive only |
| Regression | scatter + quadratic check; residual normality; Breusch-Pagan; VIF | OLS; coefficient t CIs; overall F; R^2/adj R^2 |
| Association | expected-cell check | Pearson chi-square; Fisher exact for sparse 2x2 |

Every test records `method_reason`: design, normality assessment, Levene result
and selected method. If n<3 no Shapiro test is run. If n>5000 Shapiro-Wilk only
warns (no hard failure). If normality cannot be assessed, a distribution-free
test is used. Groups with n<5 are descriptive-only in pairwise comparisons
(marked "not tested"); the overall multi-group test uses a distribution-free
method and flags them. If data do not meet the conditions, write "cannot test"
and report descriptive statistics; do not force a test.

## 3. Effect sizes and 95% CIs

| Situation | Effect size | Interval |
|---|---|---|
| 2 independent groups, t | Hedges' g (Cohen's d also stored) | normal large-sample CI |
| 2 independent groups, rank | rank-biserial; Hodges-Lehmann shift | percentile bootstrap CI |
| 3+ groups, ANOVA | eta^2 and omega^2 | percentile bootstrap CI |
| 3+ groups, Kruskal | epsilon^2; pairwise rank-biserial | percentile bootstrap CI |
| Paired | Cohen's d_z or matched-pairs rank-biserial | normal large-sample CI or bootstrap CI |
| Repeated measures | Kendall's W; pairwise matched-pairs rank-biserial | bootstrap CI |
| Correlation | Pearson r + CI; Spearman rho | Fisher z CI for r |
| Regression | R^2 / adjusted R^2; coefficients | t-based coefficient CIs |
| 2x2 association | odds ratio, risk ratio, Cramer's V | Woolf/Katz log CIs; bootstrap CI for V |

All CIs are estimator intervals, not individual reference ranges. Zero-cell 2x2
tables use the Haldane-Anscombe 0.5 correction and record it. If an effect
interval cannot be computed, the field is `null` and the limitation is stated;
nothing is fabricated.

## 4. Multiple comparisons and interpretation

- Pairwise comparisons in the primary family report both raw `p` and `p_holm`
  (Holm step-down). Never report only raw p. Multi-group primary tests are not
  a family of two-sample t tests.
- Correlation/regression/association are association models, not causal proof.
- Do not write "p<0.05 proves efficacy". Report effect size, CI, n, uncertainty
  and scope. A non-significant result is not proof of no difference.
- p-values in tables/report use 3 significant digits or `<0.001`; n must equal
  the cleaned/analyzed row count used for that analysis and is stated together
  with rows_input and rows_cleaned. Report numbers come from the same
  `result.json`; `stat_audit.py` recomputes and checks them.
- No SciPy: Shapiro-Wilk falls back to D'Agostino-Pearson K^2 (n>=8); n<8 with
  no SciPy means normality is not assessable and a distribution-free method is
  used. All other tests use pure standard-library approximations, whose methods
  are recorded in the result.
