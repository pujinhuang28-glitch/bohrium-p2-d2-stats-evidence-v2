#!/usr/bin/env python3
"""stat_audit.py - independent audit of the output directory.

It re-reads the cleaned table, recomputes the primary descriptive and
inferential results with the same deterministic engine, validates figures,
report numbers, input hashes, contract fields and (optionally) reruns the whole
pipeline into a temporary directory and compares deterministic artifacts.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import stat_analysis as analysis
import stat_core as core

VERSION = "1.1.0"


def _close(a: Any, b: Any, tol: float = 1e-6, atol: float = 1e-9) -> bool:
    if a is None or b is None:
        return a is None and b is None
    try:
        fa, fb = float(a), float(b)
    except (TypeError, ValueError):
        return a == b
    if math.isnan(fa) or math.isnan(fb):
        return math.isnan(fa) and math.isnan(fb)
    return abs(fa - fb) <= max(atol, tol * max(1.0, abs(fa), abs(fb)))


def _read_clean_rows(out_dir: Path, result: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], List[str]]:
    table = core.read_csv_table(out_dir / "data" / "clean_data.csv")
    if table.get("error"):
        raise ValueError("clean_data.csv unreadable: " + table["error"])
    cols = table["columns"]
    fields = {f["name"]: f for f in result.get("fields", [])}
    rows = []
    for raw in table["raw_rows"]:
        row = {}
        for c in cols:
            meta = fields.get(c, {})
            if meta.get("analysis_type") == "numeric":
                row[c] = core.parse_number(raw.get(c))
            else:
                v = raw.get(c)
                row[c] = None if core.is_missing_token(v) else str(v).strip()
        rows.append(row)
    return rows, cols


def _expected_primary(result: Dict[str, Any]) -> Dict[str, Any]:
    return result.get("primary_analysis", {}) or {}


def _recompute_primary(result: Dict[str, Any], rows: List[Dict[str, Any]]) -> Tuple[Optional[Dict[str, Any]], List[str]]:
    pq = result.get("primary_question", {}) or {}
    cfg = result.get("analysis", {}) or {}
    design = pq.get("design") or cfg.get("design")
    alpha = float(cfg.get("alpha", core.ALPHA))
    seed = int(cfg.get("seed", core.DEFAULT_SEED))
    policy = cfg.get("outlier_policy", "flag")
    flags = (result.get("cleaning") or {}).get("outlier_flags") or []
    flagged_idx = {int(f.get("row", 0)) - 1 for f in flags if f.get("row")}
    if design == "independent" and pq.get("outcome") and pq.get("group"):
        use_rows = rows
        if policy == "exclude" and flagged_idx:
            use_rows = [r for i, r in enumerate(rows) if i not in flagged_idx]
        res = analysis.analyze_group(use_rows, pq["outcome"], pq["group"],
                                     cfg.get("group_order") or [], alpha, seed, detailed=True)
        return res, []
    if design == "paired" and cfg.get("paired_long"):
        struct = cfg["paired_long"]
        use_rows = rows
        if policy == "exclude" and flagged_idx:
            flag_ids = {str(f.get("pair_id")) for f in flags if f.get("pair_id")}
            idc = struct["id"]
            use_rows = [r for r in rows if str(r.get(idc)) not in flag_ids]
        res = analysis.analyze_paired_long(use_rows, struct, alpha, seed)
        return res, []
    if design == "paired" and len(cfg.get("paired_columns") or []) >= 2:
        use_rows = rows
        if policy == "exclude" and flagged_idx:
            use_rows = [r for i, r in enumerate(rows) if i not in flagged_idx]
        c1, c2 = cfg["paired_columns"][:2]
        res = analysis.analyze_paired(use_rows, c1, c2, alpha, seed)
        return res, []
    if design == "repeated":
        if cfg.get("repeated_long"):
            res = analysis.analyze_repeated_long(rows, cfg["repeated_long"], alpha, seed)
        else:
            res = analysis.analyze_repeated_wide(rows, cfg.get("repeated_columns") or [], alpha, seed)
        return res, []
    if design == "regression":
        res = analysis.analyze_regression(rows, pq.get("outcome"), cfg.get("predictors") or [], alpha)
        return res, []
    if design == "association":
        a = (result.get("primary_analysis") or {}).get("association") or {}
        if a.get("var1") and a.get("var2"):
            pairs = [(str(r.get(a["var1"])), str(r.get(a["var2"]))) for r in rows
                     if r.get(a["var1"]) is not None and r.get(a["var2"]) is not None]
            res = core.chi_square_test(pairs, alpha, n_boot=1)
            return {"mode": "association", "n_used": res.get("n"),
                    "inference": {"available": True, "p": res.get("p"),
                                  "statistic": res.get("statistic"),
                                  "df": res.get("df"), "method": res.get("method")},
                    "effect_sizes": res.get("effect_sizes") or {},
                    "association": {"var1": a.get("var1"), "var2": a.get("var2"),
                                    "levels1": res.get("levels1"), "levels2": res.get("levels2")}}, []
    if design == "correlation":
        c = (result.get("primary_analysis") or {}).get("correlation") or {}
        if c:
            x = [r.get(c.get("x")) for r in rows]
            y = [r.get(c.get("y")) for r in rows]
            n = sum(1 for u, v in zip(x, y)
                    if isinstance(u, (int, float)) and isinstance(v, (int, float)))
            pr = core.pearson_corr(x, y, alpha)
            return {"mode": "correlation", "n_used": n,
                    "correlation": {"x": c.get("x"), "y": c.get("y"),
                                    "pearson_r": pr.get("r"),
                                    "pearson_p": pr.get("p"),
                                    "pearson_ci95": pr.get("ci95")}}, []
    return None, []


def _add(checks: List[Dict[str, Any]], name: str, status: str, detail: str = "") -> None:
    checks.append({"check": name, "status": status, "detail": detail})


def _compare_primary(expected: Dict[str, Any], recomputed: Optional[Dict[str, Any]],
                     checks: List[Dict[str, Any]]) -> None:
    if expected.get("mode") == "correlation":
        exp = expected.get("correlation") or {}
        rec = (recomputed or {}).get("correlation") or {}
        ok = _close(exp.get("pearson_r"), rec.get("pearson_r"))
        _add(checks, "recompute_primary_correlation", "PASS" if ok else "FAIL",
             "expected r=%s, recomputed r=%s" % (exp.get("pearson_r"), rec.get("pearson_r")))
        return
    if expected.get("mode") == "association":
        exp_inf = expected.get("inference", {}) or {}
        rec_inf = (recomputed or {}).get("inference", {}) or {}
        ok = _close(exp_inf.get("p"), rec_inf.get("p")) and _close(
            exp_inf.get("statistic"), rec_inf.get("statistic"))
        _add(checks, "recompute_association_p", "PASS" if ok else "FAIL",
             "expected p=%s statistic=%s, recomputed p=%s statistic=%s" % (
                 exp_inf.get("p"), exp_inf.get("statistic"), rec_inf.get("p"), rec_inf.get("statistic")))
        exp_eff = expected.get("effect_sizes", {}) or {}
        rec_eff = (recomputed or {}).get("effect_sizes", {}) or {}
        for key in ("odds_ratio", "risk_ratio"):
            ok = _close(exp_eff.get(key), rec_eff.get(key))
            _add(checks, "recompute_association_%s" % key, "PASS" if ok else "FAIL",
                 "expected %s, recomputed %s" % (exp_eff.get(key), rec_eff.get(key)))
        return
    if recomputed is None:
        _add(checks, "recompute_primary", "WARN", "no primary inference to recompute")
        return
    exp_inf = expected.get("inference", {}) or {}
    rec_inf = recomputed.get("inference", {}) or {}
    for nkey in ("n_used", "n_pairs", "n_blocks", "n"):
        if expected.get(nkey) is not None or recomputed.get(nkey) is not None:
            ok = _close(expected.get(nkey), recomputed.get(nkey))
            _add(checks, "recompute_primary_%s" % nkey, "PASS" if ok else "FAIL",
                 "expected %s, recomputed %s" % (expected.get(nkey), recomputed.get(nkey)))
    ok_method = expected.get("method") == recomputed.get("method")
    _add(checks, "recompute_primary_method", "PASS" if ok_method else "FAIL",
         "expected %s, recomputed %s" % (expected.get("method"), recomputed.get("method")))
    for key in ("statistic", "p", "df", "df1", "df2"):
        if key in exp_inf or key in rec_inf:
            ok = _close(exp_inf.get(key), rec_inf.get(key))
            _add(checks, "recompute_primary_%s" % key, "PASS" if ok else "FAIL",
                 "expected %s, recomputed %s" % (exp_inf.get(key), rec_inf.get(key)))
    exp_eff = expected.get("effect_sizes", {}) or {}
    rec_eff = recomputed.get("effect_sizes", {}) or {}
    for key, label in (("value", "effect"), ("ci95", "effect_ci")):
        ev, rv = exp_eff.get(key), rec_eff.get(key)
        if isinstance(ev, list) or isinstance(rv, list):
            ok = bool(ev and rv and len(ev) == len(rv) and all(_close(a, b) for a, b in zip(ev, rv)))
        else:
            ok = _close(ev, rv)
        _add(checks, "recompute_primary_%s" % label, "PASS" if ok else "FAIL",
             "expected %s, recomputed %s" % (ev, rv))
    # assumptions
    exp_ass = expected.get("assumptions", {}) or {}
    rec_ass = recomputed.get("assumptions", {}) or {}
    exp_norm = exp_ass.get("normality") or []
    rec_norm = rec_ass.get("normality") or []
    if exp_norm and rec_norm:
        ok = len(exp_norm) == len(rec_norm) and all(
            _close(a.get("p"), b.get("p")) for a, b in zip(exp_norm, rec_norm))
        _add(checks, "recompute_normality_p", "PASS" if ok else "FAIL",
             "group normality p expected %s, recomputed %s" % (
                 [a.get("p") for a in exp_norm], [b.get("p") for b in rec_norm]))
    exp_lev = exp_ass.get("levene", {}) or {}
    rec_lev = rec_ass.get("levene", {}) or {}
    if exp_lev:
        ok = _close(exp_lev.get("p"), rec_lev.get("p"))
        _add(checks, "recompute_levene_p", "PASS" if ok else "FAIL",
             "expected %s, recomputed %s" % (exp_lev.get("p"), rec_lev.get("p")))
    exp_nd = exp_ass.get("normality_of_differences")
    rec_nd = rec_ass.get("normality_of_differences")
    if exp_nd or rec_nd:
        ok = _close((exp_nd or {}).get("p"), (rec_nd or {}).get("p"))
        _add(checks, "recompute_paired_normality_p", "PASS" if ok else "FAIL",
             "expected %s, recomputed %s" % ((exp_nd or {}).get("p"), (rec_nd or {}).get("p")))
    exp_rn = exp_ass.get("residual_normality")
    rec_rn = rec_ass.get("residual_normality")
    if exp_rn or rec_rn:
        ok = _close((exp_rn or {}).get("p"), (rec_rn or {}).get("p"))
        _add(checks, "recompute_residual_normality_p", "PASS" if ok else "FAIL",
             "expected %s, recomputed %s" % ((exp_rn or {}).get("p"), (rec_rn or {}).get("p")))
    exp_bp = exp_ass.get("heteroscedasticity_bp")
    rec_bp = rec_ass.get("heteroscedasticity_bp")
    if exp_bp or rec_bp:
        ok = _close((exp_bp or {}).get("p"), (rec_bp or {}).get("p"))
        _add(checks, "recompute_breusch_pagan_p", "PASS" if ok else "FAIL",
             "expected %s, recomputed %s" % ((exp_bp or {}).get("p"), (rec_bp or {}).get("p")))


def _rerun(input_dir: str, out_dir: Path, spec_path: Optional[Path]) -> Dict[str, Any]:
    from run_analysis import run as run_analysis_main
    with tempfile.TemporaryDirectory() as td:
        target = Path(td) / "rerun"
        rc = run_analysis_main(input_dir, str(target), str(spec_path) if spec_path else None,
                               quiet=True)
        comparisons = {}
        rels = [
            "data/clean_data.csv", "analysis/descriptive.json",
            "analysis/primary_inference.json", "analysis/all_group_tests.json",
            "analysis/correlations.json", "analysis/sensitivity.json", "report.md",
        ]
        for rel in rels:
            a, b = out_dir / rel, target / rel
            if a.exists() and b.exists():
                comparisons[rel] = a.read_bytes() == b.read_bytes()
            elif not a.exists() and not b.exists():
                comparisons[rel] = True
            else:
                comparisons[rel] = False
        fig_dir = out_dir / "figures"
        if fig_dir.exists():
            for p in sorted(fig_dir.glob("*.svg")):
                q = target / "figures" / p.name
                comparisons["figures/" + p.name] = q.exists() and p.read_bytes() == q.read_bytes()
        return {"exit_code": rc, "comparisons": comparisons,
                "ok": rc in (0, 2) and all(comparisons.values())}


def audit_outputs(output_dir: str | Path, input_dir: Optional[str] = None,
                  rerun: bool = False) -> Dict[str, Any]:
    out_dir = Path(output_dir)
    checks: List[Dict[str, Any]] = []
    result_path = out_dir / "result.json"
    if not result_path.exists():
        _add(checks, "result.json", "FAIL", "missing")
        return {"overall": "FAIL", "checks": checks, "counts": {"PASS": 0, "FAIL": 1, "WARN": 0}}
    try:
        result = json.loads(result_path.read_text(encoding="utf-8"))
    except Exception as exc:
        _add(checks, "result.json_parse", "FAIL", str(exc))
        return {"overall": "FAIL", "checks": checks, "counts": {"PASS": 0, "FAIL": 1, "WARN": 0}}
    _add(checks, "result.json_parse", "PASS")
    status = result.get("status")
    _add(checks, "status", "PASS" if status in ("complete", "partial", "failed") else "FAIL",
         "status=%s" % status)
    _add(checks, "case_id", "PASS" if result.get("case_id") else "FAIL",
         "case_id=%s" % result.get("case_id"))
    # contract
    contract_fields = result.get("contract_fields", []) or []
    missing_c = [f for f in contract_fields if f not in result]
    _add(checks, "output_contract_fields", "PASS" if not missing_c else "FAIL",
         "fields=%d missing=%s" % (len(contract_fields), missing_c))
    # required files
    required = ["report.md", "data/clean_data.csv", "cleaning/cleaning_report.json",
                "analysis/descriptive.json", "analysis/primary_inference.json",
                "analysis/correlations.json", "figures/chart_selection.json",
                "figures/captions.md", "code/run_analysis.py", "provenance.json"]
    miss = [r for r in required if not (out_dir / r).exists()]
    _add(checks, "required_files", "PASS" if not miss else "FAIL", "missing=%s" % miss)
    # clean table / rows
    rows: List[Dict[str, Any]] = []
    try:
        rows, _cols = _read_clean_rows(out_dir, result)
        _add(checks, "clean_data_readable", "PASS", "rows=%d" % len(rows))
    except Exception as exc:
        _add(checks, "clean_data_readable", "FAIL", str(exc))
    data = result.get("data", {}) or {}
    cleaning = result.get("cleaning", {}) or {}
    _add(checks, "rows_analyzed_matches_csv", "PASS" if len(rows) == data.get("rows_analyzed") else "FAIL",
         "result=%s csv=%s" % (data.get("rows_analyzed"), len(rows)))
    _add(checks, "row_conservation", "PASS" if data.get("rows_input", 0) - cleaning.get("duplicates_removed", 0) == data.get("rows_analyzed") else "FAIL",
         "input=%s removed=%s analyzed=%s" % (data.get("rows_input"), cleaning.get("duplicates_removed"), data.get("rows_analyzed")))
    # recompute primary
    recomputed = None
    try:
        recomputed, _ = _recompute_primary(result, rows)
        _compare_primary(result.get("primary_analysis", {}) or {}, recomputed, checks)
    except Exception as exc:
        _add(checks, "recompute_primary", "FAIL", str(exc))
    primary_obj = result.get("primary_analysis", {}) or {}
    design = (result.get("primary_question") or {}).get("design")
    inf_obj = primary_obj.get("inference", {}) or {}
    inf_available = bool(inf_obj.get("available"))
    if recomputed is not None:
        rn = recomputed.get("n_used", recomputed.get("n_pairs", recomputed.get("n_blocks",
                                                                           recomputed.get("n"))))
        pn = (result.get("sample_size") or {}).get("primary_n")
        ok = _close(pn, rn)
        _add(checks, "primary_n_matches_recomputed", "PASS" if ok else "FAIL",
             "result sample_size.primary_n=%s, recomputed=%s" % (pn, rn))
    ass = result.get("assumptions", {}) or {}
    need_ass = design in ("independent", "paired", "repeated", "regression")
    ass_ok = (not need_ass) or bool(ass) or (not inf_available)
    _add(checks, "assumption_checks_recorded", "PASS" if ass_ok else "FAIL",
         "design=%s assumptions_keys=%s" % (design, sorted(ass.keys())[:6]))
    eff = result.get("effect_sizes", {}) or {}
    ci = eff.get("ci95")
    if design in ("independent", "paired", "repeated", "regression", "association"):
        if design == "regression":
            coefs = ((primary_obj.get("coefficients") or {}).get("terms") or [])
            eff_ok = (eff.get("value") is not None and bool(coefs) and
                      all(t.get("ci95") and t["ci95"][0] is not None for t in coefs))
        else:
            eff_ok = (eff.get("value") is not None and bool(ci) and len(ci) >= 2 and
                      ci[0] is not None and ci[1] is not None)
        if not inf_available:
            eff_ok = True
        _add(checks, "effect_size_with_ci", "PASS" if eff_ok else "FAIL",
             "effect=%s value=%s ci=%s" % (eff.get("primary_effect"), eff.get("value"), ci))
    elif design == "correlation":
        c = primary_obj.get("correlation") or {}
        ok = ((not c) or (c.get("pearson_ci95") and c["pearson_ci95"][0] is not None)
              or c.get("inference_available") is False)
        _add(checks, "effect_size_with_ci", "PASS" if ok else "FAIL",
             "correlation CI=%s" % (c.get("pearson_ci95"),))
    # recompute primary outcome descriptive
    try:
        pq = result.get("primary_question", {}) or {}
        outcome = pq.get("outcome")
        if outcome and rows:
            vals = [r.get(outcome) for r in rows if isinstance(r.get(outcome), (int, float))]
            st = core.describe_numeric(vals)
            exp = ((result.get("descriptive") or {}).get("overall") or {}).get(outcome, {})
            ok = all(_close(st.get(k), exp.get(k)) for k in ("mean", "sd", "median", "q1", "q3"))
            _add(checks, "recompute_descriptive", "PASS" if ok else "FAIL",
                 "mean/sd/median expected (%s,%s,%s) recomputed (%s,%s,%s)" % (
                     exp.get("mean"), exp.get("sd"), exp.get("median"),
                     st.get("mean"), st.get("sd"), st.get("median")))
    except Exception as exc:
        _add(checks, "recompute_descriptive", "FAIL", str(exc))
    # missing counts from clean csv
    try:
        miss_ok = True
        for c, m in (cleaning.get("missing") or {}).items():
            actual = sum(1 for r in rows if r.get(c) is None)
            if actual != m.get("analysis_missing_count"):
                miss_ok = False
                break
        _add(checks, "recompute_missing_counts", "PASS" if miss_ok else "FAIL")
    except Exception as exc:
        _add(checks, "recompute_missing_counts", "FAIL", str(exc))
    # missing classification conservation (input-level counts)
    try:
        cls_ok = True
        for c, m in (cleaning.get("missing") or {}).items():
            reasons = m.get("missing_reasons") or {}
            if reasons and sum(reasons.values()) != m.get("input_missing_count", 0):
                cls_ok = False
                break
        _add(checks, "missing_classification_counts", "PASS" if cls_ok else "FAIL")
    except Exception as exc:
        _add(checks, "missing_classification_counts", "FAIL", str(exc))
    # figures
    fig_ok = True
    fig_detail = []
    for f in result.get("figures", []) or []:
        p = out_dir / f.get("path", "")
        if not p.exists():
            fig_ok = False
            fig_detail.append(f.get("path") + " missing")
            continue
        try:
            import xml.etree.ElementTree as ET
            root = ET.parse(p).getroot()
            txt = "".join(root.itertext())
            if f.get("n") is not None and str(f.get("n")) not in txt:
                fig_detail.append(f.get("path") + " n missing in text")
                fig_ok = False
        except Exception as exc:
            fig_ok = False
            fig_detail.append(f.get("path") + " invalid SVG: " + str(exc))
    _add(checks, "figures_valid", "PASS" if fig_ok else "FAIL", "; ".join(fig_detail[:3]))
    # report
    report_path = out_dir / "report.md"
    if report_path.exists():
        report = report_path.read_text(encoding="utf-8")
        checks_rep = [
            ("report_contains_case_id", str(result.get("case_id")) in report),
            ("report_contains_outcome", not result.get("primary_question", {}).get("outcome") or
             str(result.get("primary_question", {}).get("outcome")) in report),
            ("report_mentions_ci", "CI" in report),
            ("report_no_prohibited_claim",
             all(p not in report for p in ("p<0.05证明", "p < 0.05 证明", "证明有效", "证明了"))),
        ]
        for name, ok in checks_rep:
            _add(checks, name, "PASS" if ok else "FAIL")
        # report numbers must come from the same stored result object
        needles = []
        if inf_available and inf_obj.get("p") is not None:
            needles.append(analysis._fmt_p(inf_obj.get("p")))
        if eff.get("value") is not None:
            needles.append(analysis._fmt_num(eff.get("value"), 3))
        pn = (result.get("sample_size") or {}).get("primary_n")
        if pn is not None and design in ("independent", "paired", "repeated", "regression", "association"):
            needles.append("n=%s" % pn)
        missing_needles = [x for x in needles if x not in report]
        _add(checks, "report_numbers_match_result", "PASS" if not missing_needles else "FAIL",
             "missing in report: %s" % missing_needles)
    else:
        _add(checks, "report_exists", "FAIL")
    # hashes
    input_dir = input_dir or (result.get("provenance") or {}).get("input_dir")
    if input_dir and Path(input_dir).is_dir():
        hashes = (result.get("provenance") or {}).get("input_hashes") or {}
        bad = []
        for rel, h in hashes.items():
            p = Path(input_dir) / rel
            if not p.exists() or core.sha256_file(p) != h:
                bad.append(rel)
        _add(checks, "input_hashes_unchanged", "PASS" if not bad else "FAIL", "changed=%s" % bad[:5])
    else:
        _add(checks, "input_hashes_unchanged", "WARN", "input directory not available")
    # code files
    code_missing = [p for p in (result.get("code_paths") or []) if not (out_dir / p).exists()]
    _add(checks, "code_files_exist", "PASS" if not code_missing else "FAIL", "missing=%s" % code_missing[:5])
    # rerun
    rerun_info = None
    if rerun:
        if input_dir and Path(input_dir).is_dir():
            spec_path = out_dir / "code" / "analysis_spec.json"
            try:
                rerun_info = _rerun(input_dir, out_dir, spec_path)
                bad = [k for k, v in rerun_info["comparisons"].items() if not v]
                _add(checks, "deterministic_rerun", "PASS" if rerun_info["ok"] else "FAIL",
                     "exit=%s mismatched=%s" % (rerun_info["exit_code"], bad[:5]))
            except Exception as exc:
                _add(checks, "deterministic_rerun", "FAIL", str(exc))
        else:
            _add(checks, "deterministic_rerun", "WARN", "input directory not available")
    # summarize
    counts = {"PASS": sum(1 for c in checks if c["status"] == "PASS"),
              "FAIL": sum(1 for c in checks if c["status"] == "FAIL"),
              "WARN": sum(1 for c in checks if c["status"] == "WARN")}
    report_obj = {
        "audit_version": VERSION,
        "output_dir": str(out_dir),
        "input_dir": str(input_dir) if input_dir else None,
        "overall": "PASS" if counts["FAIL"] == 0 else "FAIL",
        "counts": counts,
        "checks": checks,
        "rerun": rerun_info,
        "note": "The audit recomputes the primary analysis from data/clean_data.csv and validates the stored artifacts; rerun is optional and byte-compares deterministic artifacts.",
    }
    core.write_json(out_dir / "audit_report.json", report_obj)
    lines = ["# 独立审计报告", "",
             "- 输出目录：`%s`" % out_dir,
             "- 总体：**%s**（PASS %d / FAIL %d / WARN %d）" % (report_obj["overall"], counts["PASS"], counts["FAIL"], counts["WARN"]),
             "", "| 检查 | 结果 | 说明 |", "|---|---|---|"]
    for c in checks:
        lines.append("| %s | %s | %s |" % (c["check"], c["status"], str(c["detail"]).replace("|", "/")))
    lines.append("")
    lines.append("说明：审计只读取现有输出并复算主分析；`--rerun` 会在临时目录中重跑完整流水线并比较确定性产物。")
    (out_dir / "audit_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    # backfill result.json audit summary
    try:
        result["audit"] = {"status": report_obj["overall"], "counts": counts,
                           "report": "audit_report.json", "rerun": bool(rerun)}
        core.write_json(out_dir / "result.json", result)
    except Exception:
        pass
    return report_obj


def _self_test() -> int:
    failures = []
    with tempfile.TemporaryDirectory() as td:
        root = Path(td) / "input"
        out = Path(td) / "output"
        root.mkdir(parents=True, exist_ok=True)
        rows = []
        rid = 1
        for gi, g in enumerate(("A", "B", "C")):
            for i in range(12):
                rows.append([rid, g, "%.3f" % (10 + gi * 2 + (i % 4) * 0.5 + 0.1 * i),
                             "%.3f" % (5 + (i % 3) * 0.4), "S1" if gi % 2 == 0 else "S2"])
                rid += 1
        rows[3][2] = ""
        rows.append(list(rows[4]))
        rows[7][2] = "70.0"
        import csv as _csv
        with open(root / "data.csv", "w", encoding="utf-8", newline="") as fh:
            w = _csv.writer(fh)
            w.writerow(["id", "group", "value", "other", "site"])
            w.writerows(rows)
        (root / "task.md").write_text("Compare value across group with effect size and 95% CI.", encoding="utf-8")
        (root / "case.json").write_text(json.dumps({
            "case_id": "selftest-audit",
            "output_contract": {"statistics": {"type": "object"}, "status": {"type": "string"},
                                "figures": {"type": "array"}, "uncertainty": {"type": "array"}},
            "units": {"value": "mg/L"},
        }), encoding="utf-8")
        result = analysis.run_pipeline(str(root), str(out), quiet=True)
        rep = audit_outputs(out, str(root), rerun=False)
        if rep["overall"] != "PASS":
            failures.append("initial audit failed: " + json.dumps(rep["counts"]))
        # tamper a stored p-value and check detection
        rp = out / "result.json"
        original = rp.read_text(encoding="utf-8")
        data = json.loads(original)
        if (data.get("primary_analysis", {}).get("inference", {}) or {}).get("available"):
            p = data["primary_analysis"]["inference"].get("p")
            data["primary_analysis"]["inference"]["p"] = (p + 0.1) if p is not None else 0.5
            rp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
            rep2 = audit_outputs(out, str(root), rerun=False)
            if rep2["overall"] != "FAIL":
                failures.append("tampered p was not detected")
            rp.write_text(original, encoding="utf-8")
            rep3 = audit_outputs(out, str(root), rerun=False)
            if rep3["overall"] != "PASS":
                failures.append("restored result did not pass")
        # rerun check
        rep4 = audit_outputs(out, str(root), rerun=True)
        if rep4["overall"] != "PASS":
            failures.append("rerun audit failed: " + json.dumps(rep4["counts"]))
            rr = rep4.get("rerun", {}) or {}
            if rr.get("comparisons"):
                failures.extend(["rerun mismatch " + k for k, v in rr["comparisons"].items() if not v])
    if failures:
        print("SELF-TEST FAIL stat_audit %s" % VERSION)
        for f in failures:
            print("  - " + f)
        return 1
    print("SELF-TEST OK stat_audit %s" % VERSION)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Independent audit of a stats Skill output directory")
    ap.add_argument("--output-dir", default="/app/output", help="output directory to audit")
    ap.add_argument("--input-dir", default=None, help="input directory (defaults to provenance.input_dir)")
    ap.add_argument("--rerun", action="store_true", help="rerun the pipeline in a temp directory and byte-compare deterministic artifacts")
    ap.add_argument("--json", action="store_true", help="print the full audit JSON")
    ap.add_argument("--self-test", action="store_true", help="run built-in test and exit")
    ap.add_argument("--version", action="store_true", help="print version and exit")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    if args.self_test:
        return _self_test()
    rep = audit_outputs(args.output_dir, args.input_dir, rerun=args.rerun)
    if args.json:
        print(json.dumps(rep, ensure_ascii=False, indent=2, allow_nan=False))
    else:
        print("audit: %s (PASS %d / FAIL %d / WARN %d)" % (
            rep["overall"], rep["counts"]["PASS"], rep["counts"]["FAIL"], rep["counts"]["WARN"]))
        for c in rep["checks"]:
            if c["status"] != "PASS":
                print("  %s %s: %s" % (c["status"], c["check"], c["detail"]))
        print("wrote audit_report.json / audit_report.md")
    return 1 if rep["counts"]["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())
