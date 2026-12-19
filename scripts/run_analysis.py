#!/usr/bin/env python3
"""run_analysis.py - one-command entry point for the statistics Skill.

Default:
    python run_analysis.py --input-dir /input --output-dir /app/output

Exit codes: 0 = complete, 2 = partial, 1 = failed.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

import stat_analysis as analysis
import stat_core as core

VERSION = "1.1.0"


def run(input_dir: str = "/input", output_dir: str = "/app/output",
        spec: str | None = None, case_file: str | None = None,
        task_file: str | None = None, quiet: bool = False) -> int:
    result = analysis.run_pipeline(input_dir=input_dir, output_dir=output_dir,
                                   spec_path=spec, case_file=case_file,
                                   task_file=task_file, quiet=quiet)
    status = result.get("status")
    print("status=%s case_id=%s report=report.md result=result.json" % (
        status, result.get("case_id")))
    if status == "complete":
        return 0
    if status == "partial":
        return 2
    return 1


def _self_test() -> int:
    failures = []
    with tempfile.TemporaryDirectory() as td:
        root = Path(td) / "input"
        out = Path(td) / "output"
        root.mkdir(parents=True, exist_ok=True)
        header = ["id", "group", "value", "other", "site"]
        rows = []
        rid = 1
        for gi, g in enumerate(("A", "B", "C")):
            for i in range(14):
                v = 10.0 + gi * 2.0 + (i % 5) * 0.6 + (0.07 * i)
                rows.append([rid, g, "%.3f" % v, "%.3f" % (5.0 + (i % 4) * 0.5), "S1" if gi % 2 == 0 else "S2"])
                rid += 1
        # Missing, duplicate and a clear high outlier
        rows[0][2] = ""
        rows[1][2] = "NA"
        rows.append(list(rows[2]))
        rows[5][2] = "65.0"
        with open(root / "data.csv", "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
        (root / "task.md").write_text(
            "# Task\n\nCompare `value` across `group` (A, B, C). Check normality and variance homogeneity, "
            "choose an appropriate test, report effect size with 95% confidence interval and Holm-corrected "
            "pairwise comparisons. Also describe missing values, outliers and duplicate records.",
            encoding="utf-8")
        (root / "case.json").write_text(json.dumps({
            "case_id": "selftest-run-analysis",
            "task": "Compare value across group; report assumptions, effect size and 95% CI.",
            "output_contract": {
                "statistics": {"type": "object"},
                "figures": {"type": "array"},
                "code_files": {"type": "array"},
                "status": {"type": "string"},
                "uncertainty": {"type": "array"},
            },
            "units": {"value": "mg/L"},
        }, ensure_ascii=False), encoding="utf-8")
        (root / "data_dictionary.json").write_text(json.dumps({
            "fields": [
                {"name": "value", "unit": "mg/L", "description": "measured concentration"},
                {"name": "group", "description": "experimental group"},
                {"name": "other", "unit": "unitless"},
            ]
        }, ensure_ascii=False), encoding="utf-8")
        rc = run(str(root), str(out), quiet=True)
        if rc not in (0, 2):
            failures.append("pipeline exit=%d" % rc)
        result_path = out / "result.json"
        if not result_path.exists():
            failures.append("result.json missing")
        else:
            result = json.loads(result_path.read_text(encoding="utf-8"))
            if result.get("status") != "complete":
                failures.append("status=%s" % result.get("status"))
            if result.get("primary_question", {}).get("outcome") != "value":
                failures.append("primary outcome not resolved")
            if result.get("primary_question", {}).get("group") != "group":
                failures.append("primary group not resolved")
            if not (result.get("primary_analysis", {}).get("inference", {}) or {}).get("available"):
                failures.append("primary inference unavailable")
            if result.get("contract_fill", {}).get("status") not in ("direct:status", "direct"):
                pass
            for f in ("report.md", "data/clean_data.csv", "figures/chart_selection.json",
                      "analysis/primary_inference.json", "code/run_analysis.py"):
                if not (out / f).exists():
                    failures.append("missing artifact: " + f)
            if result.get("contract_fields") and not all(k in result for k in result["contract_fields"]):
                failures.append("contract fields not all present")
            sf = result.get("sensitivity", {})
            if sf.get("n_flagged", 0) < 1:
                failures.append("outlier not flagged")
        # quick check no binary files are written as required deliverables
        if (out / "figures").exists():
            for p in (out / "figures").iterdir():
                if p.suffix.lower() not in (".svg", ".md", ".json"):
                    failures.append("unexpected figure extension: " + p.name)
    if failures:
        print("SELF-TEST FAIL run_analysis %s" % VERSION)
        for f in failures:
            print("  - " + f)
        return 1
    print("SELF-TEST OK run_analysis %s" % VERSION)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Run the reproducible statistical analysis pipeline (descriptive, assumptions, inference, effects, CIs, SVG figures, report, result.json).")
    ap.add_argument("--input-dir", default="/input", help="input directory containing case.json, task.md and data")
    ap.add_argument("--output-dir", default="/app/output", help="output directory for result.json and artifacts")
    ap.add_argument("--spec", default=None, help="optional JSON specification overriding auto-detected group/outcome/design")
    ap.add_argument("--case-file", default=None, help="optional explicit path to case.json")
    ap.add_argument("--task-file", default=None, help="optional explicit path to task.md")
    ap.add_argument("--quiet", action="store_true", help="suppress progress messages")
    ap.add_argument("--self-test", action="store_true", help="run built-in end-to-end test and exit")
    ap.add_argument("--version", action="store_true", help="print version and exit")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    if args.self_test:
        return _self_test()
    return run(args.input_dir, args.output_dir, args.spec, args.case_file, args.task_file, args.quiet)


if __name__ == "__main__":
    sys.exit(main())
