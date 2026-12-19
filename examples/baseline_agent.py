#!/usr/bin/env python3
"""baseline_agent.py - local "Agent without the Skill" baseline (NOT runtime).

The baseline mimics a direct, unaided analysis: read the CSV, parse numbers
(non-numeric cells skipped, but numeric sentinels such as -999 are kept and
duplicates are not removed), compute group means and SDs, and run independent
two-sample t tests (pooled variance, t distribution) without assumption checks,
effect sizes, confidence intervals or multiple-comparison correction.  For the
paired example it incorrectly compares `pre` and `post` as two independent
groups, which is exactly the design error the Skill avoids.

Run:
    python baseline_agent.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path

VERSION = "1.1.0"
HERE = Path(__file__).resolve().parent


def _betacf(a, b, x):
    maxit, eps, fpmin = 250, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_two_sided_p(t, df):
    if df <= 0:
        return None
    x = df / (df + t * t)
    return _betainc(df / 2.0, 0.5, x)


def _num(s):
    if s is None:
        return None
    t = str(s).strip()
    if t == "" or t.casefold() in ("na", "n/a", "nan", "null", "none", "missing", "-", "?"):
        return None
    try:
        return float(t)
    except ValueError:
        return None


def pooled_t(a, b):
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return None, None
    m1, m2 = statistics.mean(a), statistics.mean(b)
    v1, v2 = statistics.variance(a), statistics.variance(b)
    sp = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
    se = math.sqrt(sp * (1.0 / n1 + 1.0 / n2)) if sp > 0 else 0.0
    if se == 0:
        return (0.0, 1.0) if m1 == m2 else (float("inf"), 0.0)
    t = (m1 - m2) / se
    return t, t_two_sided_p(t, n1 + n2 - 2)


def _load(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def run_group(rows, group, outcome):
    levels = []
    for r in rows:
        g = str(r.get(group, "")).strip()
        if g not in levels:
            levels.append(g)
    data = {g: [] for g in levels}
    for r in rows:
        v = _num(r.get(outcome))
        if v is not None:
            data[str(r.get(group, "")).strip()].append(v)
    stats = {g: {"n": len(v), "mean": statistics.mean(v) if v else None,
                 "sd": statistics.stdev(v) if len(v) > 1 else None} for g, v in data.items()}
    pairwise = []
    for i in range(len(levels)):
        for j in range(i + 1, len(levels)):
            a, b = data[levels[i]], data[levels[j]]
            t, p = pooled_t(a, b)
            pairwise.append({"group1": levels[i], "group2": levels[j], "n1": len(a), "n2": len(b),
                             "mean1": statistics.mean(a) if a else None,
                             "mean2": statistics.mean(b) if b else None,
                             "mean_diff": (statistics.mean(a) - statistics.mean(b)) if a and b else None,
                             "t": t, "p_two_sided": p})
    return {"n_input": len(rows), "n_numeric_used": sum(len(v) for v in data.values()),
            "groups": stats, "pairwise": pairwise,
            "assumption_checks": False, "effect_size_ci": False,
            "multiple_comparison_corrected": False, "design": "independent"}


def run_paired_as_independent(rows, col1, col2):
    a = [v for v in (_num(r.get(col1)) for r in rows) if v is not None]
    b = [v for v in (_num(r.get(col2)) for r in rows) if v is not None]
    t, p = pooled_t(a, b)
    return {"n_input": len(rows), "n_numeric_used": len(a) + len(b),
            "groups": {col1: {"n": len(a), "mean": statistics.mean(a) if a else None,
                              "sd": statistics.stdev(a) if len(a) > 1 else None},
                       col2: {"n": len(b), "mean": statistics.mean(b) if b else None,
                              "sd": statistics.stdev(b) if len(b) > 1 else None}},
            "pairwise": [{"group1": col1, "group2": col2, "n1": len(a), "n2": len(b),
                          "mean1": statistics.mean(a), "mean2": statistics.mean(b),
                          "mean_diff": statistics.mean(a) - statistics.mean(b),
                          "t": t, "p_two_sided": p}],
            "assumption_checks": False, "effect_size_ci": False,
            "multiple_comparison_corrected": False,
            "design": "independent (WRONG for paired data)"}


def main(argv=None):
    ap = argparse.ArgumentParser(description="Local unaided baseline (not part of the Skill runtime)")
    ap.add_argument("--examples-dir", default=str(HERE))
    ap.add_argument("--version", action="store_true")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    base = Path(args.examples_dir)
    cases = {
        "regular": ("group", "response"),
        "boundary": ("batch", "score"),
        "missing_outlier": ("treatment", "biomarker"),
    }
    out = {"tool": "baseline_agent", "version": VERSION, "note": (
        "Unaided baseline: numeric tokens parsed directly (non-numeric skipped, sentinels kept), "
        "no dedupe, means/SDs and pooled two-sample t tests only. No assumption checks, no effect "
        "sizes/CIs, no multiple-comparison correction; paired data compared as independent groups.")}
    for name, (group, outcome) in cases.items():
        rows = _load(base / name / "data.csv")
        out[name] = run_group(rows, group, outcome)
    rows = _load(base / "paired" / "data.csv")
    out["paired"] = run_paired_as_independent(rows, "pre", "post")
    out["metrics"] = {
        "assumption_check_coverage": "0/4",
        "effect_size_and_ci_coverage": "0/4",
        "report_result_consistency": "0/4 (no structured result object / independent audit)",
        "multiple_comparison_correction": "0/3 multi-group cases",
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
