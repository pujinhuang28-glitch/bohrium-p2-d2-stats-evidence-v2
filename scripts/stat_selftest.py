#!/usr/bin/env python3
"""stat_selftest.py - extended end-to-end self-test suite for the Skill.

Covers the four self-made examples plus one or more synthetic cases for every
hardened statistical behaviour: missing/sentinel/below-detection classification,
design identification (independent 2 groups, 3+ groups, wide/long paired,
repeated measures), assumption checks, effect sizes with CIs, Holm correction,
small-n refusal, correlation linearity, OLS regression diagnostics, binary
OR/RR, p-value formatting, report/result consistency and the no-SciPy fallback.

Pure standard library. Run:
    python stat_selftest.py
    python stat_selftest.py --self-test
    python stat_selftest.py --version
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import stat_analysis as analysis  # noqa: E402
import stat_audit as audit  # noqa: E402
import stat_core as core  # noqa: E402

VERSION = "1.1.0"


def _write_case(root: Path, header: Sequence[str], rows: Sequence[Sequence[Any]],
                task: str, case_id: str) -> None:
    root.mkdir(parents=True, exist_ok=True)
    with open(root / "data.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(list(header))
        w.writerows(rows)
    (root / "task.md").write_text(task, encoding="utf-8")
    (root / "case.json").write_text(json.dumps({
        "case_id": case_id, "task": task,
        "output_contract": {"statistics": {"type": "object"}, "status": {"type": "string"},
                            "uncertainty": {"type": "array"}},
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def run_suite() -> int:
    failures: List[str] = []
    count = 0

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal count
        count += 1
        if not cond:
            failures.append(name + ((": " + detail) if detail else ""))

    rng = random.Random(20261219)
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)

        # 0. the four self-made example directories shipped with the Skill
        expected_examples = {
            "regular": "oneway_anova",
            "boundary": "oneway_anova",
            "missing_outlier": "kruskal_wallis",
            "paired": "paired_t",
        }
        for ex, expected_method in expected_examples.items():
            inp = HERE.parent / "examples" / ex
            out = tmp / "out" / ("example_" + ex)
            res = analysis.run_pipeline(str(inp), str(out), quiet=True)
            rep = audit.audit_outputs(str(out), str(inp), rerun=False)
            check("example_status:" + ex, res.get("status") == "complete", str(res.get("status")))
            check("example_method:" + ex, res["primary_analysis"].get("method") == expected_method,
                  str(res["primary_analysis"].get("method")))
            check("example_effect_ci:" + ex,
                  (res["primary_analysis"].get("effect_sizes") or {}).get("value") is not None
                  and (res["primary_analysis"].get("effect_sizes") or {}).get("ci95") is not None)
            check("example_audit:" + ex, rep.get("overall") == "PASS",
                  json.dumps(rep.get("counts"), ensure_ascii=False))

        def case(name: str, header: Sequence[str], rows: Sequence[Sequence[Any]],
                 task: str) -> Dict[str, Any]:
            inp = tmp / "in" / name
            out = tmp / "out" / name
            _write_case(inp, header, rows, task, "selftest-" + name)
            res = analysis.run_pipeline(str(inp), str(out), quiet=True)
            rep = audit.audit_outputs(str(out), str(inp), rerun=False)
            check("audit:" + name, rep.get("overall") == "PASS",
                  json.dumps(rep.get("counts"), ensure_ascii=False))
            res["_out_dir"] = str(out)
            res["_report"] = (out / "report.md").read_text(encoding="utf-8")
            return res

        # 1. missing tokens / sentinels / below-detection classification
        tokens = ["NA", "NaN", "-999", "-9999", "9999", "<LOD", "<0.01",
                  "nd", "N.D.", "--", "", "未检出", "未测量"]
        rows: List[List[Any]] = []
        valid_vals: List[float] = []
        for i in range(1, 16):
            g = "Control" if i <= 8 else "Treated"
            v = 10.0 + i * 0.2 + (2.0 if g == "Treated" else 0.0) + rng.gauss(0, 0.2)
            valid_vals.append(v)
            rows.append(["S%02d" % i, g, "%.3f" % v])
        for i, tok in enumerate(tokens):
            rows.append(["M%02d" % i, "Control" if i % 2 == 0 else "Treated", tok])
        res = case("dirty_tokens", ["subject_id", "group", "value"], rows,
                   "Compare value across group; classify all missing/sentinel/below-detection "
                   "entries and never treat them as 0.")
        reasons = res["cleaning"]["missing_reasons"]["value"]
        check("missing_token_counts", reasons.get("missing_token") == 8, json.dumps(reasons))
        check("numeric_sentinel_counts", reasons.get("numeric_sentinel") == 3, json.dumps(reasons))
        check("below_detection_counts", reasons.get("below_detection_limit") == 2, json.dumps(reasons))
        check("invalid_text_counts", reasons.get("invalid_text") == 0, json.dumps(reasons))
        check("tokens_not_analyzed_n", res["descriptive"]["overall"]["value"]["n"] == 15)
        check("tokens_not_zero_filled",
              abs(res["descriptive"]["overall"]["value"]["mean"] - sum(valid_vals) / len(valid_vals)) < 1e-3)
        check("report_missing_rule", "不会当 0 或数值" in res["_report"])

        # 2. independent two groups with unequal variance -> Welch t
        a = [9.5, 9.8, 9.9, 10.0, 10.0, 10.1, 10.1, 10.2, 10.3, 10.4, 10.5]
        b = [4.0, 8.0, 12.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0, 40.0, 44.0]
        rows = ([["A%02d" % i, "A", v] for i, v in enumerate(a)] +
                [["B%02d" % i, "B", v] for i, v in enumerate(b)])
        res = case("welch", ["id", "group", "value"], rows,
                   "Compare value across group; check normality and variance homogeneity.")
        check("welch_selected", res["primary_analysis"]["method"] == "welch_t",
              str(res["primary_analysis"]["method"]))
        check("welch_reason_recorded", bool(res["primary_analysis"].get("method_reason")))
        check("welch_levene_recorded", (res["assumptions"].get("levene") or {}).get("p") is not None)

        # 3. three normal groups -> ANOVA + Holm pairwise (never pairwise t only)
        rows = []
        for gi, g in enumerate(("A", "B", "C")):
            for i in range(12):
                v = 10.0 + gi * 2.5 + rng.gauss(0, 0.6)
                rows.append(["%s%02d" % (g, i), g, "%.3f" % v])
        res = case("three_group", ["id", "group", "value"], rows,
                   "Compare value across group (three groups); effect size, CI and Holm pairwise.")
        p = res["primary_analysis"]
        check("three_group_not_t", p["method"] in ("oneway_anova", "welch_anova", "kruskal_wallis"),
              str(p["method"]))
        pw = p.get("pairwise") or []
        check("three_group_pairwise_holm", len(pw) == 3 and all(r.get("p_holm") is not None for r in pw))
        check("holm_not_less_than_raw",
              all(r["p_holm"] >= r["p"] - 1e-12 for r in pw),
              json.dumps([(r.get("p"), r.get("p_holm")) for r in pw]))
        check("report_shows_holm", "p(Holm)" in res["_report"])
        check("anova_omega_recorded",
              (p.get("effect_sizes") or {}).get("omega_squared") is not None)

        # 4. non-normal three groups -> Kruskal-Wallis + epsilon^2 + Dunn/Holm
        skewed = [0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 2.0, 3.5, 6.0, 10.0, 18.0, 30.0]
        rows = []
        for gi, g in enumerate(("A", "B", "C")):
            for i, base in enumerate(skewed):
                v = base + gi * 1.5
                rows.append(["%s%02d" % (g, i), g, "%.3f" % v])
        res = case("kruskal", ["id", "group", "value"], rows,
                   "Compare value across group; non-normal data.")
        p = res["primary_analysis"]
        check("kruskal_selected", p["method"] == "kruskal_wallis", str(p["method"]))
        check("kruskal_effect_ci", (p.get("effect_sizes") or {}).get("value") is not None
              and (p.get("effect_sizes") or {}).get("ci95") is not None)
        check("kruskal_dunn_holm",
              all(r.get("p_holm") is not None for r in p.get("pairwise") or []))

        # 5. n<5: descriptive only, explicit "cannot test"
        rows = ([["A%d" % i, "A", 10 + i] for i in range(4)] +
                [["B%d" % i, "B", 12 + i] for i in range(4)])
        res = case("small_n4", ["id", "group", "value"], rows, "Compare value across group.")
        check("small_n_no_inference",
              res["primary_analysis"]["method"] == "insufficient"
              and not res["primary_analysis"]["inference"].get("available"))
        check("small_n_status_partial", res["status"] == "partial")
        check("small_n_report_says_cannot_test", "无法检验" in res["_report"])

        # 6. wide paired
        rows = []
        for i in range(12):
            pre = 20 + i * 0.5 + rng.gauss(0, 0.5)
            post = pre + 1.2 + rng.gauss(0, 0.4)
            rows.append(["P%02d" % i, "%.3f" % pre, "%.3f" % post])
        res = case("paired_wide", ["id", "pre", "post"], rows,
                   "Compare pre and post on the same subjects (paired design).")
        check("paired_wide_design", res["primary_question"]["design"] == "paired")
        check("paired_wide_effect_ci",
              (res["primary_analysis"].get("effect_sizes") or {}).get("ci95") is not None)
        check("paired_wide_n", res["primary_analysis"].get("n_pairs") == 12)

        # 7. long paired: same id twice
        rows = []
        for i in range(12):
            base = 30 + i * 0.4
            pre = base + rng.gauss(0, 0.4)
            post = pre + 1.5 + rng.gauss(0, 0.35)
            rows.append(["L%02d" % i, "pre", "%.3f" % pre])
            rows.append(["L%02d" % i, "post", "%.3f" % post])
        res = case("paired_long", ["subject_id", "time", "value"], rows,
                   "Compare pre and post in a paired design on the same subjects.")
        p = res["primary_analysis"]
        check("paired_long_design", res["primary_question"]["design"] == "paired")
        check("paired_long_detected", p.get("source") == "long" and p.get("n_pairs") == 12,
              str(p.get("source")) + "/" + str(p.get("method")))

        # 8. repeated measures (3 timepoints, same id measured 3 times)
        rows = []
        for i in range(10):
            for j, t in enumerate(("T0", "T1", "T2")):
                v = 20 + i * 0.25 + j * 1.1 + rng.gauss(0, 0.3)
                rows.append(["R%02d" % i, t, "%.3f" % v])
        res = case("repeated", ["subject_id", "timepoint", "value"], rows,
                   "Repeated measures of value at three timepoints on the same subjects.")
        p = res["primary_analysis"]
        check("repeated_design", res["primary_question"]["design"] == "repeated")
        check("repeated_friedman", p.get("method") == "friedman")
        check("repeated_kendall_w", (p.get("effect_sizes") or {}).get("primary_effect") == "kendall_w")
        check("repeated_pairwise_holm",
              len(p.get("pairwise") or []) == 3 and all(r.get("p_holm") is not None for r in p["pairwise"]))

        # 9. regression
        rows = []
        for i in range(30):
            x1 = rng.uniform(1, 10)
            x2 = rng.uniform(0, 5)
            y = 3.0 + 1.5 * x1 - 0.8 * x2 + rng.gauss(0, 0.6)
            rows.append(["%.3f" % x1, "%.3f" % x2, "%.3f" % y])
        res = case("regression", ["x1", "x2", "y"], rows,
                   "Fit a linear regression of y on x1 and x2; report coefficient CIs, R2 and diagnostics.")
        p = res["primary_analysis"]
        check("regression_design", res["primary_question"]["design"] == "regression")
        check("regression_method", p.get("method") == "ols_regression")
        terms = (p.get("coefficients") or {}).get("terms") or []
        check("regression_coef_ci", len(terms) == 2 and
              all(t.get("ci95") and t["ci95"][0] is not None for t in terms))
        check("regression_r2_n", p.get("r_squared") is not None and p.get("n_used") == 30)
        check("regression_vif", bool(p.get("vif")))
        check("regression_residual_bp",
              (p.get("assumptions") or {}).get("residual_normality") is not None
              and (p.get("assumptions") or {}).get("heteroscedasticity_bp") is not None)

        # 10. correlation with linearity check
        rows = []
        for i in range(12):
            x = i + 0.5
            y = 2.0 * x + rng.gauss(0, 1.0)
            rows.append(["C%02d" % i, "%.3f" % x, "%.3f" % y])
        res = case("correlation", ["id", "x", "y"], rows,
                   "Explore the correlation between x and y; report r with CI and Spearman rho.")
        pairs = (res.get("correlations") or {}).get("pairs") or []
        check("correlation_design", res["primary_question"]["design"] == "correlation")
        check("correlation_linearity", bool(pairs) and (pairs[0].get("linearity") or {}).get("available"))
        check("correlation_r_ci", bool(pairs) and pairs[0].get("pearson_ci95") is not None)
        check("correlation_spearman", bool(pairs) and pairs[0].get("spearman_rho") is not None)

        # 11. correlation n<5: descriptive coefficient only, no p
        rows = [["C%d" % i, str(i + 1), str(2 * (i + 1) + (i % 2))] for i in range(4)]
        res = case("correlation_n4", ["id", "x", "y"], rows,
                   "Explore the correlation between x and y.")
        pairs = (res.get("correlations") or {}).get("pairs") or []
        check("correlation_small_n_no_p",
              bool(pairs) and pairs[0].get("inference_available") is False
              and pairs[0].get("pearson_p") is None)

        # 12. binary association: OR/RR with CI
        rows = ([["A%02d" % i, "Exposed", "yes" if i < 18 else "no"] for i in range(30)] +
                [["B%02d" % i, "Unexposed", "yes" if i < 8 else "no"] for i in range(30)])
        res = case("association", ["id", "exposure", "event"], rows,
                   "Association between exposure and event; report odds ratio and risk ratio with CI.")
        p = res["primary_analysis"]
        eff = p.get("effect_sizes") or {}
        check("association_design", res["primary_question"]["design"] == "association")
        check("association_or_rr_ci", eff.get("value") is not None
              and eff.get("ci95") is not None and eff.get("risk_ratio_ci95") is not None)
        check("association_effect_positive", abs(eff.get("value") - 4.125) < 1e-9,
              str(eff.get("value")))

        # 13. Shapiro n<3 and n>5000 warning-only
        check("shapiro_n_lt_3", core.shapiro_wilk([1.0, 2.0]).get("available") is False)
        big = [((i * 37) % 101) - 50.0 + 0.001 * i for i in range(5001)]
        sw_big = core.shapiro_wilk(big)
        check("shapiro_n_gt_5000_warning",
              bool(sw_big.get("warning")) and sw_big.get("available"), str(sw_big)[:120])

        # 14. p-value formatting
        check("p_format_3sig", analysis._fmt_p_frac(0.012345) == "0.0123"
              and analysis._fmt_p_frac(0.123456) == "0.123"
              and analysis._fmt_p_frac(0.0009) == "<0.001"
              and analysis._fmt_p_frac(0.000123) == "<0.001")

        # 15. all required missing tokens are classified and never numeric
        expected = {"NA": "missing_token", "NaN": "missing_token", "nd": "missing_token",
                    "N.D.": "missing_token", "--": "missing_token", "": "missing_token",
                    "未检出": "missing_token", "未测量": "missing_token",
                    "-999": "numeric_sentinel", "-9999": "numeric_sentinel",
                    "9999": "numeric_sentinel", "<LOD": "below_detection_limit",
                    "<0.01": "below_detection_limit"}
        check("all_missing_tokens_classified",
              all(core.classify_missing(k) == v and core.parse_number(k) is None
                  for k, v in expected.items()),
              json.dumps({k: core.classify_missing(k) for k in expected}))

        # 16. no-SciPy fallback (subprocess with a meta-path import blocker)
        inp = tmp / "in" / "noscipy"
        out = tmp / "out" / "noscipy"
        rows = []
        for g in ("A", "B", "C"):
            for i in range(12):
                rows.append(["%s%02d" % (g, i), g, "%.3f" % (10 + (ord(g) - 65) * 2 + i * 0.2 + (i % 3) * 0.1)])
        _write_case(inp, ["id", "group", "value"], rows,
                    "Compare value across group; check normality and variance homogeneity.",
                    "selftest-noscipy")
        child = r'''
import sys, importlib.abc, json
class Block(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "scipy" or fullname.startswith("scipy."):
            raise ImportError("scipy blocked for self-test")
        return None
sys.meta_path.insert(0, Block())
sys.path.insert(0, r"%s")
import stat_analysis
res = stat_analysis.run_pipeline(r"%s", r"%s", quiet=True)
n = (res.get("assumptions") or {}).get("normality") or []
p = (res.get("primary_analysis") or {}).get("inference") or {}
print(json.dumps({"status": res.get("status"),
                  "test": n[0].get("test") if n else None,
                  "impl": n[0].get("impl") if n else None,
                  "p": p.get("p")}))
''' % (str(HERE), str(inp), str(out))
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run([sys.executable, "-X", "utf8", "-c", child],
                              capture_output=True, text=True, env=env, timeout=120)
        ok = proc.returncode == 0
        payload: Dict[str, Any] = {}
        if ok:
            try:
                payload = json.loads(proc.stdout.strip().splitlines()[-1])
            except Exception:
                ok = False
        check("no_scipy_runs", ok and payload.get("status") in ("complete", "partial"),
              (proc.stderr or proc.stdout)[-200:])
        check("no_scipy_method_documented",
              payload.get("test") in ("dagostino_pearson", "shapiro_wilk") and payload.get("p") is not None,
              json.dumps(payload))

        # 17. design identification from the data structure (no explicit task words)
        rows = []
        for i in range(10):
            rows.append(["D%02d" % i, "pre", "%.3f" % (10 + i * 0.3 + rng.gauss(0, 0.2))])
            rows.append(["D%02d" % i, "post", "%.3f" % (11.5 + i * 0.3 + rng.gauss(0, 0.2))])
        res = case("long_time_hint", ["subject_id", "time", "value"], rows,
                   "Compare value at two measurement occasions.")
        check("design_from_structure", res["primary_question"]["design"] == "paired"
              and res["primary_analysis"].get("source") == "long",
              str(res["primary_question"]["design"]))

    if failures:
        print("SELFTEST FAIL stat_selftest %s (%d failures / %d checks)" % (VERSION, len(failures), count))
        for f in failures:
            print("  - " + f)
        return 1
    print("SELFTEST OK stat_selftest %s (%d checks)" % (VERSION, count))
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Extended end-to-end self-test suite for stats-evidence-analyst")
    ap.add_argument("--self-test", action="store_true",
                    help="run the extended self-test suite (same as running without arguments)")
    ap.add_argument("--version", action="store_true", help="print version and exit")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    return run_suite()


if __name__ == "__main__":
    sys.exit(main())
