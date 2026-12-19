#!/usr/bin/env python3
"""naive_baseline.py - deliberately naive comparison script (NOT part of the Skill runtime).

It illustrates a common shortcut: no duplicate removal, blanks/NA replaced by
zero, no outlier handling, pairwise t tests only, no assumption checks, no
effect sizes and no confidence intervals.  Use it only to compare against the
Skill on the self-made examples.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
import tempfile
from pathlib import Path

VERSION = "1.0.0"


def _num(s):
    if s is None:
        return 0.0
    t = str(s).strip()
    if t.casefold() in ("", "na", "n/a", "nan", "null", "none", "missing", "-", "?"):
        return 0.0
    try:
        return float(t)
    except ValueError:
        return 0.0


def _t_p(a, b):
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return None
    m1, m2 = statistics.mean(a), statistics.mean(b)
    v1, v2 = statistics.variance(a), statistics.variance(b)
    sp = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2) if n1 + n2 > 2 else 0.0
    se = math.sqrt(sp * (1 / n1 + 1 / n2)) if sp > 0 else 0.0
    if se == 0:
        return 1.0 if m1 == m2 else 0.0
    t = (m1 - m2) / se
    # Normal approximation only; the naive script does not use a t distribution.
    return math.erfc(abs(t) / math.sqrt(2.0))


def run(data, group, outcome):
    with open(data, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    levels = []
    for r in rows:
        g = str(r.get(group, "")).strip()
        if g not in levels:
            levels.append(g)
    groups = {g: [] for g in levels}
    for r in rows:
        g = str(r.get(group, "")).strip()
        groups[g].append(_num(r.get(outcome)))
    pairwise = []
    for i in range(len(levels)):
        for j in range(i + 1, len(levels)):
            a, b = groups[levels[i]], groups[levels[j]]
            pairwise.append({"group1": levels[i], "group2": levels[j],
                             "n1": len(a), "n2": len(b),
                             "mean1": statistics.mean(a), "mean2": statistics.mean(b),
                             "p_two_sided_normal_approx": _t_p(a, b)})
    return {
        "tool": "naive_baseline", "version": VERSION,
        "n_input": len(rows), "n_after_cleaning": len(rows),
        "group": group, "outcome": outcome, "levels": levels,
        "group_n": {g: len(v) for g, v in groups.items()},
        "pairwise": pairwise,
        "notes": ["no duplicate removal", "missing and non-numeric values replaced by 0",
                  "no outlier handling", "no normality/variance checks", "no multiple-comparison correction",
                  "no effect size", "no confidence interval"],
    }


def _self_test():
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "d.csv"
        p.write_text("group,y\nA,1\nA,2\nA,3\nB,4\nB,5\nB,6\n", encoding="utf-8")
        r = run(str(p), "group", "y")
        if r["n_input"] != 6 or len(r["pairwise"]) != 1 or r["pairwise"][0]["p_two_sided_normal_approx"] is None:
            print("SELF-TEST FAIL naive_baseline")
            return 1
    print("SELF-TEST OK naive_baseline %s" % VERSION)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="Naive comparison baseline (not part of the Skill runtime)")
    ap.add_argument("--data", help="CSV data file")
    ap.add_argument("--group", help="group column")
    ap.add_argument("--outcome", help="numeric outcome column")
    ap.add_argument("--self-test", action="store_true", help="run built-in test and exit")
    ap.add_argument("--version", action="store_true", help="print version and exit")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    if args.self_test:
        return _self_test()
    if not (args.data and args.group and args.outcome):
        ap.print_help()
        return 0
    print(json.dumps(run(args.data, args.group, args.outcome), ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
