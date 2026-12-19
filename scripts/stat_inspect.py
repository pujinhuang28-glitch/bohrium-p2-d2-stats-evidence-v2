#!/usr/bin/env python3
"""stat_inspect.py - read-only inspection of /input before running the analysis.

It reports the input files, candidate tables, chosen table, data dictionary,
column types/units and the automatically resolved primary group/outcome/design.
Use the output to decide whether an explicit --spec is needed.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

import stat_analysis as analysis
import stat_core as core

VERSION = "1.1.0"


def inspect_case(input_dir: str, case_file: str | None = None, task_file: str | None = None,
                 spec_path: str | None = None) -> dict:
    prep = analysis.prepare(input_dir, spec_path, case_file, task_file)
    out = {
        "input_dir": str(input_dir),
        "ok": bool(prep.get("ok")),
        "reason": prep.get("reason"),
        "case_meta": prep.get("case_meta"),
        "task_meta": prep.get("task_meta"),
        "case_id": (prep.get("case") or {}).get("case_id"),
        "task_excerpt": (prep.get("task") or "")[:800],
        "output_contract": (prep.get("case") or {}).get("output_contract"),
        "files": prep.get("candidates", {}).get("files", []),
        "tables": [],
        "database_info": prep.get("candidates", {}).get("sqlite_infos", []),
        "problems": prep.get("candidates", {}).get("problems", []),
        "selection": prep.get("selection"),
        "dictionary": prep.get("dictionary", {}),
    }
    for c in prep.get("candidates", {}).get("candidates", []):
        cols = c.get("columns") or []
        rows = c.get("raw_rows") or []
        out["tables"].append({
            "source_name": c.get("source_name"), "table": c.get("table"),
            "rows": len(rows), "columns": cols,
            "declared_types": c.get("declared_types", {}),
            "sqlite": bool(c.get("sqlite")),
        })
    if prep.get("ok"):
        out["chosen_table"] = {
            "source_name": prep["candidate"].get("source_name"),
            "table": prep["candidate"].get("table"),
            "rows": len(prep["clean"]["parsed_rows"]),
            "rows_after_dedupe": len(prep["clean"]["rows"]),
        }
        out["fields"] = prep.get("fields", [])
        cfg = prep.get("config", {})
        out["resolved"] = {k: v for k, v in cfg.items() if k != "task_blob"}
        out["suggested_spec"] = {
            "outcome": cfg.get("outcome"),
            "group": cfg.get("group"),
            "design": cfg.get("design"),
            "paired_columns": cfg.get("paired_columns"),
            "repeated_columns": cfg.get("repeated_columns"),
            "predictors": cfg.get("predictors"),
            "alpha": cfg.get("alpha"),
            "outlier_policy": cfg.get("outlier_policy"),
            "duplicate_policy": cfg.get("duplicate_policy"),
            "multiple_comparison": cfg.get("multiple_comparison"),
        }
        out["warnings"] = cfg.get("notes", [])
        out["notes"] = [
            "Check units and field roles before relying on the report.",
            "If group/outcome are wrong, write a JSON spec (group, outcome, design, paired_columns) and pass --spec.",
        ]
        out["output_contract_fields"] = analysis.contract_field_names(
            (prep.get("case") or {}).get("output_contract") or {})
    else:
        out["fields"] = []
        out["resolved"] = {}
        out["suggested_spec"] = {}
    return out


def _self_test() -> int:
    failures = []
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "data.csv").write_text(
            "group,x,y\nA,1,2\nA,2,4\nA,3,6\nB,4,8\nB,5,10\nB,6,12\nC,7,14\nC,8,16\nC,9,18\n",
            encoding="utf-8")
        (root / "task.md").write_text("Compare x across group; report effect size and 95% CI.", encoding="utf-8")
        (root / "case.json").write_text(json.dumps({
            "case_id": "inspect-test",
            "output_contract": {"statistics": {"type": "object"}, "status": {"type": "string"}},
            "units": {"x": "cm"},
        }), encoding="utf-8")
        res = inspect_case(str(root))
        if not res.get("ok"):
            failures.append("inspect failed")
        if res.get("suggested_spec", {}).get("outcome") != "x":
            failures.append("outcome not x: %s" % res.get("suggested_spec"))
        if res.get("suggested_spec", {}).get("group") != "group":
            failures.append("group not group: %s" % res.get("suggested_spec"))
        if not res.get("fields") or next((f for f in res["fields"] if f.get("name") == "x"), {}).get("unit") != "cm":
            failures.append("unit not resolved")
    if failures:
        print("SELF-TEST FAIL stat_inspect %s" % VERSION)
        for f in failures:
            print("  - " + f)
        return 1
    print("SELF-TEST OK stat_inspect %s" % VERSION)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Read-only inspection of stats input and suggested analysis specification")
    ap.add_argument("--input-dir", default="/input", help="input directory")
    ap.add_argument("--case-file", default=None, help="optional explicit path to case.json")
    ap.add_argument("--task-file", default=None, help="optional explicit path to task.md")
    ap.add_argument("--spec", default=None, help="optional JSON specification (for suggested configuration)")
    ap.add_argument("--out", default=None, help="optional path to write the inspection JSON")
    ap.add_argument("--json", action="store_true", help="print the complete inspection JSON to stdout")
    ap.add_argument("--self-test", action="store_true", help="run built-in test and exit")
    ap.add_argument("--version", action="store_true", help="print version and exit")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    if args.self_test:
        return _self_test()
    res = inspect_case(args.input_dir, args.case_file, args.task_file, args.spec)
    if args.out:
        core.write_json(args.out, res)
    if args.json:
        print(json.dumps(res, ensure_ascii=False, indent=2, allow_nan=False))
        return 0 if res.get("ok") else 1
    print("input_dir: %s" % res.get("input_dir"))
    print("ok: %s  case_id: %s" % (res.get("ok"), res.get("case_id")))
    print("files: %d  tables: %d" % (len(res.get("files", [])), len(res.get("tables", []))))
    for t in res.get("tables", []):
        print("  - %s / %s  rows=%d  columns=%s" % (
            t.get("source_name"), t.get("table"), t.get("rows"), ", ".join(t.get("columns", []))))
    if res.get("chosen_table"):
        print("chosen: %s" % json.dumps(res["chosen_table"], ensure_ascii=False))
    if res.get("suggested_spec"):
        print("suggested_spec: %s" % json.dumps(res["suggested_spec"], ensure_ascii=False))
        print("resolved design: %s" % res.get("resolved", {}).get("design"))
    for f in res.get("fields", []):
        print("  field %-24s role=%-16s type=%-11s unit=%s missing=%s" % (
            f.get("name"), f.get("role"), f.get("analysis_type"),
            f.get("unit") or "not supplied", f.get("n_missing")))
    for w in res.get("warnings", []):
        print("warning: %s" % w)
    if args.out:
        print("wrote %s" % args.out)
    return 0 if res.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
