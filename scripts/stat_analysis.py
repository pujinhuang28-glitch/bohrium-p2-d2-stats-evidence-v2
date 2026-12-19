#!/usr/bin/env python3
"""stat_analysis.py - analysis orchestration, SVG figures, report and result.json.

This module is intentionally self-contained apart from stat_core.py.  It uses
only the Python standard library.  SciPy is optional (Shapiro-Wilk only).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
import os
import platform
import random
import re
import shutil
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import stat_core as core

VERSION = "1.1.0"
FIG_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
              "#D55E00", "#F0E442", "#000000", "#8C564B", "#17BECF",
              "#7F7F7F", "#BCBD22"]
MARKERS = ["circle", "square", "triangle", "diamond", "cross", "star",
           "circle", "square", "triangle", "diamond", "cross", "star"]


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

def _slug(text: Any) -> str:
    s = core.normalize_name(text)
    return s[:60] if s else "item"


def _is_id_like(name: str, values: Sequence[Any]) -> bool:
    n = core.normalize_name(name)
    if n in ("id", "index", "row", "row_id", "record_id", "sample_id", "subject_id",
             "case_id", "no", "number", "编号", "序号", "subject", "patient",
             "patient_id", "participant", "participant_id", "unit_id", "block_id",
             "pair_id", "repeat_id", "受试者", "受试者编号"):
        return True
    if n.endswith("_id") and len(values) > 2:
        return True
    # A column with every value unique and integer-ish is likely an identifier.
    if values and len(values) == len(set(str(v) for v in values)):
        ints = 0
        for v in values:
            if isinstance(v, float) and v.is_integer():
                ints += 1
            elif isinstance(v, int):
                ints += 1
        if ints == len(values) and len(values) > 20:
            return True
    return False


def _unique_count(values: Sequence[Any]) -> int:
    return len({str(v) for v in values if v is not None})


def _clean_values(rows: Sequence[Dict[str, Any]], col: str) -> List[Any]:
    return [r.get(col) for r in rows]


def _num_values(rows: Sequence[Dict[str, Any]], col: str) -> List[float]:
    out = []
    for r in rows:
        v = r.get(col)
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            if not (math.isnan(float(v)) or math.isinf(float(v))):
                out.append(float(v))
    return out


def _fmt_p(p: Optional[float]) -> str:
    """Format a p value with at most 3 significant digits (or <0.001)."""
    if p is None:
        return "NA"
    if p < 0.001:
        return "p < 0.001"
    if p > 0.999:
        return "p > 0.999"
    return "p = " + format(float(p), ".3g")


def _fmt_p_frac(p: Optional[float]) -> str:
    """Table-cell p value: 3 significant digits or <0.001."""
    if p is None:
        return "NA"
    if p < 0.001:
        return "<0.001"
    if p > 0.999:
        return ">0.999"
    return format(float(p), ".3g")


def _fmt_num(x: Any, digits: int = 3) -> str:
    return core.fmt_num(x, digits)


def _fmt_ci(ci: Sequence[Any], digits: int = 3) -> str:
    if not ci or len(ci) < 2 or ci[0] is None or ci[1] is None:
        return "NA"
    return "[%s, %s]" % (_fmt_num(ci[0], digits), _fmt_num(ci[1], digits))


def _read_json(path: Path, default: Any = None) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return default


# ---------------------------------------------------------------------------
# input preparation and analysis configuration
# ---------------------------------------------------------------------------

def _merge_spec(case: Dict[str, Any], spec: Dict[str, Any]) -> Dict[str, Any]:
    merged: Dict[str, Any] = {}
    for source in (case.get("analysis_spec"), case.get("analysis"), case.get("spec"), spec):
        if isinstance(source, dict):
            for k, v in source.items():
                if isinstance(v, dict) and isinstance(merged.get(k), dict):
                    merged[k].update(v)
                else:
                    merged[k] = v
    return merged


def _synonym_hits(task_blob: str, col: str) -> int:
    n = core.normalize_name(col)
    synonyms = {
        "class": ["cultivar", "cultivars", "variety", "varieties", "wine class", "wine type"],
        "species": ["iris species", "species"],
        "age": ["curing age", "curing days", "age", "days"],
        "petal_length": ["petal length"],
        "petal_width": ["petal width"],
        "sepal_length": ["sepal length"],
        "sepal_width": ["sepal width"],
        "alcohol": ["alcohol", "alcohol content"],
        "malic_acid": ["malic acid"],
        "ash": ["ash"],
        "alcalinity_of_ash": ["alcalinity", "alkalinity of ash"],
        "magnesium": ["magnesium"],
        "total_phenols": ["total phenols"],
        "flavanoids": ["flavanoids", "flavonoids"],
        "nonflavanoid_phenols": ["nonflavanoid phenols", "non-flavonoid phenols"],
        "proanthocyanins": ["proanthocyanins"],
        "color_intensity": ["color intensity", "colour intensity"],
        "hue": ["hue"],
        "od280_od315_of_diluted_wines": ["od280", "od315", "diluted wines"],
        "proline": ["proline"],
        "cement": ["cement"],
        "blast_furnace_slag": ["blast furnace slag", "slag"],
        "fly_ash": ["fly ash"],
        "water": ["water"],
        "superplasticizer": ["superplasticizer"],
        "coarse_aggregate": ["coarse aggregate"],
        "fine_aggregate": ["fine aggregate"],
        "concrete_compressive_strength": ["compressive strength", "concrete strength", "strength"],
        "strength": ["compressive strength", "strength"],
    }
    hits = 0
    for key, alts in synonyms.items():
        if key == n or key in n:
            for alt in alts:
                if core.normalize_name(alt) in task_blob:
                    hits += 1
    return hits


def _column_variants(col: str) -> List[str]:
    base, _ = core.extract_header_unit(col)
    variants = {core.normalize_name(col), core.normalize_name(base)}
    for v in list(variants):
        if v.endswith("s") and len(v) > 3:
            variants.add(v[:-1])
    return sorted(v for v in variants if v)


def re_short_ok(v: str) -> bool:
    # Kept for clarity; all non-empty variants are valid, while matching
    # short variants uses word-boundary logic in _mention_score.
    return bool(v)


def _mention_score(task_blob: str, col: str) -> Tuple[int, bool]:
    hits = 0
    mentioned = False
    for v in _column_variants(col):
        if not v:
            continue
        if len(v) <= 2:
            found = re.search(r"(?<![a-z0-9])%s(?![a-z0-9])" % re.escape(v), task_blob) is not None
        else:
            found = v in task_blob
        if found:
            hits += 1
            mentioned = True
    hits += _synonym_hits(task_blob, col)
    return (hits, mentioned)


def _task_blob(case: Dict[str, Any], task: str) -> str:
    parts = [task or ""]
    for key in ("task", "prompt", "title", "description", "question", "instruction"):
        v = case.get(key) if isinstance(case, dict) else None
        if isinstance(v, str):
            parts.append(v)
    return core.normalize_name(" ".join(parts))


_TIME_HINTS = (
    "time", "visit", "phase", "period", "session", "occasion", "day", "week", "month",
    "timepoint", "pre_post", "before_after", "stage", "condition", "treatment",
    "时间", "时点", "阶段", "访视", "前后", "处理", "疗程",
)
_PAIRED_WORDS = (
    "paired", "配对", "before_after", "pre_post", "treatment_effect", "same_flower",
    "same_flowers", "same_subject", "same_subjects", "within_subject", "within_subjects",
    "the_same", "crossover", "cross_over", "matched_pairs", "matched_pair",
)
_REPEATED_WORDS = (
    "repeated", "repeated_measures", "repeated_measure", "longitudinal", "timepoint",
    "timepoints", "within_subject", "within_subjects", "多次测量", "重复测量", "重复观测",
    "随访", "纵向",
)
_REGRESSION_WORDS = (
    "regression", "regress", "linear_model", "linear_regression", "predict",
    "prediction", "predictor", "predictors", "回归", "线性模型", "预测", "解释变量",
    "响应变量",
)


def _ordered_levels(values: Sequence[Any]) -> List[str]:
    seen: Dict[str, Any] = {}
    for v in values:
        k = _group_key(v)
        if k not in seen:
            seen[k] = v
    if seen and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in seen.values()):
        return [k for k, _ in sorted(seen.items(), key=lambda kv: float(kv[1]))]
    return list(seen.keys())


def _detect_long_structure(rows: Sequence[Dict[str, Any]], columns: Sequence[str],
                           outcome: str, task_words: str,
                           explicit_design: Optional[str]) -> Optional[Dict[str, Any]]:
    """Detect a long-format paired/repeated structure (same id measured 2+ times)."""
    id_candidates = []
    for c in columns:
        if c == outcome:
            continue
        vals = [r.get(c) for r in rows if r.get(c) is not None]
        if not vals:
            continue
        if _is_id_like(c, vals):
            id_candidates.append(c)
    if not id_candidates:
        return None
    time_candidates = []
    for c in columns:
        if c == outcome or c in id_candidates:
            continue
        vals = [r.get(c) for r in rows if r.get(c) is not None]
        nlev = _unique_count(vals)
        if 2 <= nlev <= 10:
            time_candidates.append(c)
    if not time_candidates:
        return None
    word_hit = any(w in task_words for w in (_PAIRED_WORDS + _REPEATED_WORDS))
    design_hit = str(explicit_design or "").lower() in ("paired", "repeated")
    best: Optional[Tuple[float, Dict[str, Any]]] = None
    for id_col in id_candidates:
        for time_col in time_candidates:
            buckets: Dict[str, Dict[str, Any]] = {}
            ok = True
            for r in rows:
                idv, tv = r.get(id_col), r.get(time_col)
                if idv is None or tv is None:
                    ok = False
                    break
                key = str(idv)
                lev = _group_key(tv)
                per = buckets.setdefault(key, {})
                if lev in per:
                    ok = False
                    break
                per[lev] = r.get(outcome)
            if not ok or len(buckets) < 3:
                continue
            level_sets = {tuple(sorted(d.keys())) for d in buckets.values()}
            if len(level_sets) != 1:
                continue
            levels = _ordered_levels([r.get(time_col) for r in rows if r.get(time_col) is not None])
            levels = [lv for lv in levels if lv in next(iter(level_sets))]
            if not (2 <= len(levels) <= 10) or len(levels) != len(next(iter(level_sets))):
                continue
            time_hint = any(h in core.normalize_name(time_col) for h in _TIME_HINTS)
            if not (time_hint or word_hit or design_hit):
                continue
            score = (5.0 if time_hint else 0.0) + (3.0 if word_hit else 0.0) + \
                (2.0 if core.normalize_name(id_col) in ("subject_id", "patient_id", "id") else 0.0) + \
                (1.0 if 2 <= len(levels) <= 6 else 0.0)
            struct = {"id": id_col, "time": time_col, "levels": levels,
                      "outcome": outcome, "n_blocks": len(buckets),
                      "rows_per_block": len(levels), "balanced": True}
            if best is None or score > best[0]:
                best = (score, struct)
    return best[1] if best else None


def _resolve_spec(clean: Dict[str, Any], field_meta: Dict[str, Dict[str, Any]],
                  task_blob: str, case: Dict[str, Any], spec: Dict[str, Any]) -> Dict[str, Any]:
    columns = clean["columns"]
    kinds = clean["kinds"]
    rows = clean["parsed_rows"]
    excluded = {str(x) for x in (spec.get("exclude_columns") or case.get("exclude_columns") or [])}
    alpha = float(spec.get("alpha", case.get("alpha", core.ALPHA)))
    seed = int(spec.get("seed", case.get("seed", core.DEFAULT_SEED)))
    duplicate_policy = str(spec.get("duplicate_policy", case.get("duplicate_policy", "drop_exact")))
    outlier_policy = str(spec.get("outlier_policy", case.get("outlier_policy", "flag")))
    notes: List[str] = []

    numeric: List[str] = []
    categorical: List[str] = []
    for c in columns:
        if c in excluded:
            continue
        vals = _clean_values(rows, c)
        nonmissing = [v for v in vals if v is not None]
        if not nonmissing:
            continue
        if _is_id_like(c, nonmissing):
            continue
        k = kinds.get(c)
        if k == "numeric" and _unique_count(nonmissing) > 1:
            numeric.append(c)
        elif k == "categorical" or (
                k == "numeric" and 2 <= _unique_count(nonmissing) <= 20):
            categorical.append(c)
        # date columns are kept in the dictionary but are not primary inferential targets

    def valid_col(name: Any) -> Optional[str]:
        if not name:
            return None
        for c in columns:
            if c == name or core.normalize_name(c) == core.normalize_name(name):
                return c
        return None

    # explicit overrides
    explicit_group = spec.get("group") or spec.get("group_column") or spec.get("group_col")
    explicit_outcome = spec.get("outcome") or spec.get("outcome_column") or spec.get("outcome_col")
    primary = spec.get("primary") if isinstance(spec.get("primary"), dict) else {}
    explicit_group = explicit_group or primary.get("group")
    explicit_outcome = explicit_outcome or primary.get("outcome")
    explicit_design = spec.get("design") or primary.get("design")
    explicit_paired = spec.get("paired_columns") or spec.get("paired") or primary.get("paired_columns")
    if isinstance(explicit_paired, str):
        explicit_paired = [explicit_paired]

    # paired columns from a spec or task wording
    paired_cols: List[str] = []
    if isinstance(explicit_paired, (list, tuple)):
        for c in explicit_paired:
            vc = valid_col(c)
            if vc and kinds.get(vc) == "numeric":
                paired_cols.append(vc)
    task_text_raw = " ".join(str(x) for x in (case.get("task", ""), case.get("prompt", "")))
    task_blob_words = task_blob + " " + core.normalize_name(task_text_raw)
    paired_words = (any(w in task_blob_words for w in _PAIRED_WORDS) or
                    (re.search(r"(?<![a-z0-9])before(?![a-z0-9])", task_blob_words) is not None and
                     re.search(r"(?<![a-z0-9])after(?![a-z0-9])", task_blob_words) is not None))
    if not paired_cols and paired_words:
        mentioned_numeric = [c for c in numeric if _mention_score(task_blob, c)[0] > 0]
        if len(mentioned_numeric) >= 2:
            paired_cols = mentioned_numeric[:2]
        elif len(numeric) == 2:
            paired_cols = list(numeric)

    # choose group
    group_scores = []
    group_hints = ("group", "class", "species", "cultivar", "treatment", "condition",
                   "category", "type", "sex", "gender", "arm", "batch", "site", "label",
                   "target", "age", "variety", "grade", "stage")
    for c in categorical + [x for x in numeric if x not in categorical]:
        vals = [v for v in _clean_values(rows, c) if v is not None]
        if not vals or len(vals) < 3:
            continue
        nlev = _unique_count(vals)
        if nlev < 2 or nlev > 20:
            continue
        if c in paired_cols or c == explicit_outcome:
            continue
        nm = core.normalize_name(c)
        score = 0.0
        mention, _ = _mention_score(task_blob, c)
        score += min(mention, 3) * 5.0
        if any(h in nm for h in group_hints) or nm in ("class", "species"):
            score += 5.0
        if nm in ("group", "treatment", "batch", "arm", "condition", "cohort", "species", "class", "cultivar"):
            score += 8.0
        if nm in ("site", "center", "centre", "hospital", "lab"):
            score -= 2.0
        if kinds.get(c) == "categorical":
            score += 2.5
        if 2 <= nlev <= 10:
            score += 2.0
        if nlev == 2:
            score += 0.5
        if _is_id_like(c, vals):
            score -= 100.0
        # numeric group candidates are plausible only for small, discrete levels:
        # non-integer continuous variables with many distinct values are not groups
        if kinds.get(c) == "numeric":
            try:
                fvals = [float(v) for v in vals]
                integer_like = all(abs(v - round(v)) < 1e-9 for v in fvals)
            except (TypeError, ValueError):
                integer_like = False
            if not integer_like and nlev > 5:
                continue
            if nlev > 10:
                score -= 10.0
        group_scores.append((score, c))
    group_col = None
    if explicit_group:
        group_col = valid_col(explicit_group)
        if group_col is None:
            notes.append("explicit group column not found: %s; falling back to automatic choice" % explicit_group)
    if not group_col and group_scores:
        group_scores.sort(key=lambda t: (-t[0], columns.index(t[1])))
        group_col = group_scores[0][1]
        if group_scores[0][0] < 2.0:
            group_col = None

    # choose primary outcome
    primary_score = []
    outcome_hints = ("target", "response", "outcome", "endpoint", "result", "score",
                     "value", "measurement", "reading", "strength", "concentration",
                     "alcohol", "petal_length", "petal_width", "yield", "rate")
    for c in numeric:
        if c == group_col:
            continue
        nm = core.normalize_name(c)
        mention, _ = _mention_score(task_blob, c)
        score = min(mention, 3) * 6.0
        if any(h in nm for h in outcome_hints):
            score += 3.0
        if nm in ("concrete_compressive_strength", "compressive_strength", "strength"):
            score += 4.0
        if nm == "petal_length":
            score += 2.0
        if nm in ("alcohol",):
            score += 1.5
        if nm.endswith("_id") or nm in ("id", "index", "row"):
            score -= 100.0
        primary_score.append((score, c))
    outcome_col = None
    if explicit_outcome:
        outcome_col = valid_col(explicit_outcome)
        if outcome_col is None:
            notes.append("explicit outcome column not found: %s; falling back to automatic choice" % explicit_outcome)
        elif kinds.get(outcome_col) != "numeric":
            notes.append("explicit outcome column is not numeric: %s" % explicit_outcome)
            outcome_col = None
    if not outcome_col and primary_score:
        primary_score.sort(key=lambda t: (-t[0], -columns.index(t[1])))
        # if no task signal at all, prefer an outcome-like name; otherwise last
        if primary_score[0][0] > 0:
            outcome_col = primary_score[0][1]
        else:
            outcome_col = numeric[-1] if numeric else None
    if outcome_col is None and numeric:
        outcome_col = numeric[-1]

    # design selection: identify the design first, then choose the test later.
    long_struct = _detect_long_structure(rows, columns, outcome_col, task_blob_words,
                                         explicit_design) if outcome_col else None
    explicit_repeated = spec.get("repeated_columns") or primary.get("repeated_columns")
    if isinstance(explicit_repeated, str):
        explicit_repeated = [explicit_repeated]
    repeated_cols: List[str] = []
    if isinstance(explicit_repeated, (list, tuple)):
        for c in explicit_repeated:
            vc = valid_col(c)
            if vc and kinds.get(vc) == "numeric" and vc not in repeated_cols:
                repeated_cols.append(vc)
    repeated_words = any(w in task_blob_words for w in _REPEATED_WORDS)
    regression_words = any(w in task_blob_words for w in _REGRESSION_WORDS)
    explicit_predictors = spec.get("predictors") or spec.get("regression_predictors") or primary.get("predictors")
    if isinstance(explicit_predictors, str):
        explicit_predictors = [explicit_predictors]
    paired_long: Optional[Dict[str, Any]] = None
    repeated_long: Optional[Dict[str, Any]] = None
    predictors: List[str] = []
    cat_cols_all = [c for c in columns if kinds.get(c) == "categorical" and _unique_count(
        [v for v in _clean_values(rows, c) if v is not None]) >= 2]
    association_words = any(w in task_blob_words for w in ("association", "associat", "关联", "related"))
    design = str(explicit_design).lower() if explicit_design else ""
    if design not in ("independent", "paired", "repeated", "correlation", "association",
                      "regression", "descriptive"):
        design = ""
        if long_struct:
            design = "paired" if len(long_struct["levels"]) == 2 else "repeated"
        elif paired_cols:
            design = "paired"
        elif regression_words and outcome_col and len(numeric) >= 2:
            design = "regression"
        elif association_words and len(cat_cols_all) >= 2 and (not numeric or not group_col):
            design = "association"
        elif group_col and outcome_col is None and len(cat_cols_all) >= 2:
            # two categorical variables and no numeric outcome: analyze as association
            design = "association"
        elif group_col:
            design = "independent"
            corr_words = any(w in task_blob for w in ("correlat", "relationship", "相关", "关联"))
            group_hinted = any(h in core.normalize_name(group_col) for h in group_hints)
            if (corr_words and outcome_col and len(numeric) >= 2 and not explicit_group
                    and not group_hinted):
                # a continuous/integer-like numeric column was only a weak group
                # candidate; the task explicitly asks for a correlation
                design = "correlation"
                group_col = None
        elif repeated_cols or repeated_words:
            design = "repeated"
        elif any(w in task_blob for w in ("correlat", "relationship", "association", "相关", "关联")):
            design = "correlation"
        else:
            design = "descriptive"
    if design in ("paired", "repeated") and long_struct:
        if len(long_struct["levels"]) == 2 and design == "paired":
            paired_long = long_struct
        elif len(long_struct["levels"]) >= 3 and design == "repeated":
            repeated_long = long_struct
        elif len(long_struct["levels"]) == 2 and design == "repeated":
            design = "paired"
            paired_long = long_struct
    if design == "paired" and paired_long is None and len(paired_cols) < 2:
        if len(numeric) >= 2:
            mentioned_numeric = [c for c in numeric if _mention_score(task_blob, c)[0] > 0]
            paired_cols = (mentioned_numeric[:2] if len(mentioned_numeric) >= 2 else numeric[:2])
        else:
            notes.append("paired design requested but fewer than two numeric columns exist")
            design = "descriptive"
    if design == "repeated" and repeated_long is None:
        if len(repeated_cols) < 3:
            mentioned_numeric = [c for c in numeric if _mention_score(task_blob, c)[0] > 0]
            if len(mentioned_numeric) >= 3:
                repeated_cols = mentioned_numeric[:8]
        if len(repeated_cols) < 3:
            notes.append("repeated-measures design requested but fewer than 3 repeated columns "
                         "(and no balanced long-format id x time structure) were found")
            design = "descriptive"
    if design == "regression":
        if isinstance(explicit_predictors, (list, tuple)):
            for c in explicit_predictors:
                vc = valid_col(c)
                if vc and kinds.get(vc) == "numeric" and vc != outcome_col and vc not in predictors:
                    predictors.append(vc)
        if not predictors:
            mentioned_numeric = [c for c in numeric if c != outcome_col
                                 and _mention_score(task_blob, c)[0] > 0]
            if mentioned_numeric:
                predictors = mentioned_numeric[:5]
            else:
                predictors = [c for c in numeric if c != outcome_col and c != group_col][:5]
        if not predictors or not outcome_col:
            notes.append("regression design requested but no numeric predictor/outcome could be resolved")
            design = "descriptive"
    if design == "association":
        cat_cols = [c for c in columns if kinds.get(c) == "categorical" and _unique_count(
            [v for v in _clean_values(rows, c) if v is not None]) >= 2]
        if len(cat_cols) < 2:
            notes.append("association design requested but fewer than two categorical columns exist")
            design = "descriptive"
    if long_struct and design == "independent" and explicit_design:
        notes.append("Repeated ids over %s were detected, but the explicit spec requested an independent design; "
                     "verify the design assumption." % long_struct["time"])

    # outcomes to report
    selected_outcomes: List[str] = []
    spec_outcomes = spec.get("outcomes")
    if isinstance(spec_outcomes, str):
        spec_outcomes = [spec_outcomes]
    if isinstance(spec_outcomes, (list, tuple)) and spec_outcomes:
        for c in spec_outcomes:
            vc = valid_col(c)
            if vc and kinds.get(vc) == "numeric" and vc not in selected_outcomes:
                selected_outcomes.append(vc)
    else:
        for c in numeric:
            if c == group_col:
                continue
            if c not in selected_outcomes:
                selected_outcomes.append(c)
    if outcome_col and outcome_col not in selected_outcomes:
        selected_outcomes.insert(0, outcome_col)
    # keep the primary first and limit size for pathologically wide tables
    if selected_outcomes:
        rest = [c for c in selected_outcomes if c != outcome_col]
        rest = rest[:19]
        selected_outcomes = [outcome_col] + rest if outcome_col else rest
    group_order: List[str] = []
    group_levels_used: List[str] = []
    if group_col:
        vals = [v for v in _clean_values(rows, group_col) if v is not None]
        if vals and all(isinstance(v, (int, float)) for v in vals):
            uniq = sorted(set(vals), key=lambda x: float(x))
            group_order = [str(int(v)) if isinstance(v, float) and v.is_integer() else str(v)
                           for v in uniq]
        else:
            seen = set()
            group_order = []
            for v in vals:
                key = str(v)
                if key not in seen:
                    seen.add(key)
                    group_order.append(key)
        spec_order = spec.get("group_order")
        if isinstance(spec_order, (list, tuple)) and spec_order:
            wanted = [str(x) for x in spec_order]
            group_order = [g for g in wanted if g in group_order] + \
                [g for g in group_order if g not in wanted]
        spec_levels = spec.get("group_levels")
        if isinstance(spec_levels, (list, tuple)) and spec_levels:
            wanted_levels = [str(x) for x in spec_levels]
            filtered = [g for g in group_order if g in wanted_levels]
            if filtered:
                group_order = filtered
                group_levels_used = list(filtered)
                notes.append("Group levels restricted by spec: " + ", ".join(filtered))
    units = {c: (field_meta.get(c, {}).get("unit") or None) for c in columns}
    if paired_long or repeated_long:
        group_col = None
    if paired_long and outcome_col:
        paired_cols = ["%s (%s)" % (outcome_col, paired_long["levels"][0]),
                       "%s (%s)" % (outcome_col, paired_long["levels"][1])]
    return {
        "group": group_col,
        "outcome": outcome_col,
        "outcomes": selected_outcomes,
        "paired_columns": paired_cols,
        "paired_long": paired_long,
        "repeated_long": repeated_long,
        "repeated_columns": repeated_cols,
        "predictors": predictors,
        "design": design,
        "group_order": group_order,
        "group_levels": group_levels_used,
        "alpha": alpha,
        "seed": seed,
        "duplicate_policy": duplicate_policy,
        "outlier_policy": outlier_policy,
        "multiple_comparison": "holm" if design in ("independent", "repeated") else "not_applicable",
        "units": units,
        "notes": notes,
        "task_blob": task_blob,
    }


def _build_fields(clean: Dict[str, Any], field_meta: Dict[str, Dict[str, Any]],
                  config: Dict[str, Any], candidate: Optional[Dict[str, Any]]) -> List[Dict[str, Any]]:
    fields = []
    rows = clean["parsed_rows"]
    n = len(rows)
    declared = clean.get("declared_types", {})
    for c in clean["columns"]:
        vals = _clean_values(rows, c)
        nonmissing = [v for v in vals if v is not None]
        missing = sum(1 for v in vals if v is None)
        if c == config.get("group"):
            role = "group"
        elif c == config.get("outcome"):
            role = "primary_outcome"
        elif c in (config.get("outcomes") or []):
            role = "numeric_outcome"
        elif c in (config.get("paired_columns") or []):
            role = "paired_endpoint"
        elif c in (config.get("predictors") or []):
            role = "predictor"
        elif c in (config.get("repeated_columns") or []):
            role = "repeated_endpoint"
        elif c == (config.get("paired_long") or {}).get("id") or \
                c == (config.get("repeated_long") or {}).get("id"):
            role = "subject_id"
        elif c == (config.get("paired_long") or {}).get("time") or \
                c == (config.get("repeated_long") or {}).get("time"):
            role = "within_subject_factor"
        elif core.normalize_name(c).endswith("_id") or core.normalize_name(c) in ("id", "row_id"):
            role = "id"
        elif clean["kinds"].get(c) == "date":
            role = "date"
        elif clean["kinds"].get(c) == "numeric":
            role = "numeric_covariate"
        else:
            role = "categorical"
        meta = field_meta.get(c, {})
        fields.append({
            "name": c,
            "normalized_name": core.normalize_name(c),
            "role": role,
            "analysis_type": clean["kinds"].get(c),
            "declared_type": declared.get(c) or meta.get("declared_type"),
            "sqlite_declared_type": (candidate or {}).get("declared_types", {}).get(c),
            "unit": meta.get("unit"),
            "unit_source": meta.get("unit_source"),
            "description": meta.get("description"),
            "n_nonmissing": len(nonmissing),
            "n_missing": missing,
            "missing_rate": (missing / n if n else None),
            "n_unique": _unique_count(nonmissing),
            "stored_as_text_for_numeric": bool(
                clean["kinds"].get(c) == "numeric" and
                "TEXT" in str(declared.get(c) or "").upper()),
            "sample_values": [str(v) for v in nonmissing[:3]],
        })
    return fields


def prepare(input_dir: str | Path, spec_path: Optional[str | Path] = None,
            case_file: Optional[str | Path] = None,
            task_file: Optional[str | Path] = None) -> Dict[str, Any]:
    spec_raw: Dict[str, Any] = {}
    if spec_path:
        p = Path(spec_path)
        if p.exists():
            try:
                text, _enc = core.read_text_auto(p)
                spec_raw = json.loads(text.lstrip("\ufeff"))
                if not isinstance(spec_raw, dict):
                    spec_raw = {}
            except Exception:
                spec_raw = {}
        else:
            spec_raw = {}
    found = core.discover_case_task(input_dir, case_file, task_file)
    case = found.get("case") or {}
    task = found.get("task") or ""
    candidates = core.load_data_candidates(input_dir)
    spec = _merge_spec(case, spec_raw)
    chosen, selection = core.choose_table(candidates["candidates"], task, case, spec)
    dictionary = core.collect_dictionary(input_dir, case, sqlite_infos=candidates.get("sqlite_infos"))
    # Read dictionary-like tables inside SQLite files (field / unit / description).
    for cand in candidates["candidates"]:
        if cand.get("sqlite"):
            cols = {core.normalize_name(c): c for c in cand.get("columns", [])}
            name_col = next((cols[k] for k in ("name", "field", "column", "variable") if k in cols), None)
            unit_col = next((cols[k] for k in ("unit", "units", "canonical_unit") if k in cols), None)
            if name_col and unit_col:
                for r in cand.get("raw_rows", []):
                    nm = r.get(name_col)
                    if nm:
                        dictionary.setdefault(core.normalize_name(nm), {})
                        dictionary[core.normalize_name(nm)].update({
                            "name": str(nm), "unit": r.get(unit_col),
                            "description": r.get(cols.get("description", "")) if cols.get("description") else None,
                        })
    # units / dictionary provided directly in case.json or spec
    for container in (case, spec):
        if isinstance(container.get("units"), dict):
            for k, v in container["units"].items():
                dictionary.setdefault(core.normalize_name(k), {})
                dictionary[core.normalize_name(k)].update({"name": str(k), "unit": v})
        for key in ("data_dictionary", "dictionary", "fields", "columns", "variables"):
            if key in container:
                entries = core._maybe_list_fields(container[key]) if key in ("fields", "columns", "variables") \
                    else core._recursive_dictionary(container[key])
                for e in entries:
                    if not isinstance(e, dict):
                        continue
                    nm = e.get("name") or e.get("field") or e.get("column") or e.get("variable")
                    if not nm:
                        continue
                    nd = dictionary.setdefault(core.normalize_name(nm), {})
                    for k in ("unit", "description", "type", "missing_codes"):
                        if e.get(k) not in (None, "", []):
                            nd[k] = e.get(k)
    if chosen is None or not chosen.get("columns"):
        return {"ok": False, "reason": "no usable data table found", "case": case, "task": task,
                "candidate": None, "candidates": candidates, "spec": spec,
                "selection": selection, "dictionary": dictionary,
                "found": found, "case_meta": found.get("case_meta"),
                "task_meta": found.get("task_meta")}
    field_meta = core.fields_from_dictionary(chosen["columns"], dictionary)
    for c in chosen["columns"]:
        if c not in field_meta:
            field_meta[c] = {"unit": None, "unit_source": "not_supplied",
                             "description": None, "declared_type": None, "display_name": c}
    missing_codes = []
    for src in (case, spec):
        mc = src.get("missing_codes") if isinstance(src, dict) else None
        if isinstance(mc, (list, tuple)):
            missing_codes.extend(mc)
        for fm in (src.get("fields") or src.get("data_dictionary") or {}).values() if isinstance(
                src.get("fields") or src.get("data_dictionary"), dict) else []:
            if isinstance(fm, dict) and fm.get("missing_codes"):
                missing_codes.extend(fm["missing_codes"] if isinstance(fm["missing_codes"], list) else [fm["missing_codes"]])
    duplicate_policy = str(spec.get("duplicate_policy", case.get("duplicate_policy", "drop_exact")))
    clean = core.clean_and_parse(chosen, field_meta, duplicate_policy=duplicate_policy,
                                missing_codes=missing_codes)
    task_blob = _task_blob(case, task)
    config = _resolve_spec(clean, field_meta, task_blob, case, spec)
    fields = _build_fields(clean, field_meta, config, chosen)
    return {
        "ok": True, "case": case, "task": task, "found": found,
        "case_meta": found.get("case_meta"), "task_meta": found.get("task_meta"),
        "candidates": candidates, "candidate": chosen, "selection": selection,
        "dictionary": dictionary, "field_meta": field_meta, "clean": clean,
        "fields": fields, "config": config, "spec_raw": spec_raw, "spec": spec,
        "input_dir": str(input_dir),
    }


# ---------------------------------------------------------------------------
# grouping and outlier diagnostics
# ---------------------------------------------------------------------------

def _group_key(value: Any) -> str:
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value)


def make_groups(rows: Sequence[Dict[str, Any]], outcome: str, group_col: str,
                group_order: Sequence[str]) -> List[Dict[str, Any]]:
    buckets: Dict[str, List[float]] = {g: [] for g in group_order}
    idx: Dict[str, List[int]] = {g: [] for g in group_order}
    allowed = set(group_order) if group_order else None
    for i, r in enumerate(rows):
        gv = r.get(group_col)
        ov = r.get(outcome)
        if gv is None or ov is None:
            continue
        k = _group_key(gv)
        if allowed is not None and k not in allowed:
            continue
        if k not in buckets:
            buckets[k] = []
            idx[k] = []
        buckets[k].append(float(ov))
        idx[k].append(i)
    out = []
    labels = list(group_order) + [k for k in buckets if k not in group_order]
    for g in labels:
        vals = buckets.get(g, [])
        if vals:
            out.append({"label": g, "values": vals, "row_indices": idx.get(g, [])})
    return out


def detect_outliers(values: Sequence[float], min_n: int = 8) -> Dict[str, Any]:
    if len(values) < min_n:
        return {"n": len(values), "tukey_flags": [], "modified_z_flags": [], "flags": [],
                "fences": [None, None], "skipped": True, "reason": "n<8; outlier diagnostics skipped"}
    q1, q3 = core.quantile(values, 0.25), core.quantile(values, 0.75)
    iqr = q3 - q1
    lo, hi = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    tflags = [i for i, v in enumerate(values) if v < lo or v > hi]
    med = core.median(values)
    mad = core.median([abs(v - med) for v in values])
    mflags = []
    if mad and mad > 0:
        mflags = [i for i, v in enumerate(values) if abs(0.6745 * (v - med) / mad) > 3.5]
    return {"n": len(values), "tukey_flags": tflags, "modified_z_flags": mflags,
            "flags": sorted(set(tflags) | set(mflags)), "fences": [lo, hi],
            "skipped": False, "reason": None}


def collect_outliers(rows: Sequence[Dict[str, Any]], outcome: str, group_col: str,
                     group_order: Sequence[str]) -> List[Dict[str, Any]]:
    flags: List[Dict[str, Any]] = []
    groups = make_groups(rows, outcome, group_col, group_order)
    for g in groups:
        vals = g["values"]
        det = detect_outliers(vals)
        for local_i in det["flags"]:
            row_i = g["row_indices"][local_i]
            flags.append({
                "row": row_i + 1, "column": outcome, "group": g["label"],
                "value": vals[local_i], "tukey_low": det["fences"][0],
                "tukey_high": det["fences"][1], "modified_z": (
                    (0.6745 * (vals[local_i] - core.median(vals)) /
                     core.median([abs(v - core.median(vals)) for v in vals]))
                    if core.median([abs(v - core.median(vals)) for v in vals]) else None),
                "flag_reason": "Tukey fence and/or modified z>3.5",
            })
    return flags


def collect_outliers_overall(rows: Sequence[Dict[str, Any]], columns: Sequence[str]) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    summary: Dict[str, Any] = {}
    examples: List[Dict[str, Any]] = []
    for c in columns:
        vals = _num_values(rows, c)
        det = detect_outliers(vals)
        summary[c] = {"n": det["n"], "n_flagged": len(det["flags"]),
                      "tukey_n": len(det["tukey_flags"]),
                      "modified_z_n": len(det["modified_z_flags"]),
                      "fences": det["fences"], "skipped": det.get("skipped", False)}
        if not det.get("skipped"):
            for local_i in det["flags"][:20]:
                examples.append({"column": c, "value": vals[local_i],
                                 "tukey_low": det["fences"][0], "tukey_high": det["fences"][1]})
    return examples, summary


# ---------------------------------------------------------------------------
# assumption checks and inference
# ---------------------------------------------------------------------------

def _normality(groups: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    out = []
    for g in groups:
        res = core.shapiro_wilk(g["values"])
        out.append({"group": g["label"], "n": len(g["values"]),
                    "test": res.get("method"), "available": bool(res.get("available")),
                    "statistic": res.get("statistic"), "p": res.get("p"),
                    "reason": res.get("reason"), "warning": res.get("warning"),
                    "impl": res.get("impl")})
    return out


def _all_normal(norm: Sequence[Dict[str, Any]], alpha: float) -> Tuple[Optional[bool], bool]:
    assessable = all(n["available"] for n in norm)
    if not assessable:
        return None, False
    return all((n["p"] is not None and n["p"] >= alpha) for n in norm), True


def _levene(groups: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    return core.levene_test([g["values"] for g in groups])


def _method_label(m: str) -> str:
    return {
        "student_t": "Student t-test (pooled variance)",
        "welch_t": "Welch t-test",
        "mann_whitney": "Mann-Whitney U test",
        "oneway_anova": "one-way ANOVA",
        "welch_anova": "Welch ANOVA",
        "kruskal_wallis": "Kruskal-Wallis test",
        "paired_t": "paired t-test",
        "wilcoxon": "Wilcoxon signed-rank test",
        "friedman": "Friedman test (repeated measures)",
        "ols_regression": "ordinary least squares regression",
        "insufficient": "insufficient data for inference (cannot test)",
        "pearson_chi_square": "Pearson chi-square test",
        "fisher_exact_2x2": "Fisher exact test",
    }.get(m, m)


def _pairwise_tests(groups: Sequence[Dict[str, Any]], method_family: str,
                    alpha: float, seed: int, bootstrap: bool = False) -> List[Dict[str, Any]]:
    out = []
    labels = [g["label"] for g in groups]
    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            a, b = groups[i]["values"], groups[j]["values"]
            row: Dict[str, Any] = {
                "group1": labels[i], "group2": labels[j],
                "n1": len(a), "n2": len(b),
                "mean1": core.mean(a), "mean2": core.mean(b),
                "median1": core.median(a), "median2": core.median(b),
            }
            if method_family in ("student_t", "welch_t"):
                res = core.student_t_test(a, b, alpha) if method_family == "student_t" \
                    else core.welch_t_test(a, b, alpha)
                if not res.get("available"):
                    row.update({"available": False, "reason": res.get("reason")})
                    out.append(row)
                    continue
                row.update({
                    "available": True, "method": res["method"], "diff": res.get("diff"),
                    "se": res.get("se"), "statistic": res.get("statistic"),
                    "df": res.get("df"), "p": res.get("p"),
                    "ci95": res.get("ci95"),
                    "hedges_g": core.hedges_g_ci(a, b, alpha).get("hedges_g"),
                    "hedges_g_ci95": core.hedges_g_ci(a, b, alpha).get("ci95"),
                })
                row["effect_size"] = row["hedges_g"]
                row["effect_size_ci95"] = row["hedges_g_ci95"]
            else:
                res = core.mann_whitney_u(a, b, alpha, bootstrap_ci=bootstrap, n_boot=500,
                                           seed=seed + i * 101 + j)
                row.update({
                    "available": bool(res.get("available")),
                    "method": res.get("method"), "statistic": res.get("statistic"),
                    "p": res.get("p"), "rank_biserial": res.get("rank_biserial"),
                    "rank_biserial_ci95": res.get("rank_biserial_ci95"),
                    "probability_of_superiority": res.get("probability_of_superiority"),
                })
                row["effect_size"] = row["rank_biserial"]
                row["effect_size_ci95"] = row.get("rank_biserial_ci95")
            out.append(row)
    if out:
        pvals = [r.get("p") for r in out]
        adjusted = core.holm_adjust(pvals)
        for r, pa in zip(out, adjusted):
            r["p_holm"] = pa
            r["p_adjust_method"] = "holm"
            r["significant_holm"] = bool(pa is not None and pa < alpha)
    return out


def _filter_tiny_pairwise(rows: List[Dict[str, Any]], alpha: float, min_n: int = 5) -> None:
    """Mark pairwise rows involving n<min_n groups as descriptive-only and recompute Holm."""
    eligible = []
    for row in rows:
        n1, n2 = row.get("n1"), row.get("n2")
        if (n1 is not None and n1 < min_n) or (n2 is not None and n2 < min_n):
            row["available"] = False
            row["reason"] = "n<5 group: descriptive only; no pairwise inference"
            row["method"] = "not tested (n<5 descriptive only)"
            row["p"] = None
            row["p_holm"] = None
            row["significant_holm"] = False
            row.pop("effect_size", None)
            row.pop("effect_size_ci95", None)
        elif row.get("available", True):
            eligible.append(row)
    adj = core.holm_adjust([r.get("p") for r in eligible])
    for row, pa in zip(eligible, adj):
        row["p_holm"] = pa
        row["significant_holm"] = bool(pa is not None and pa < alpha)


def analyze_group(rows: Sequence[Dict[str, Any]], outcome: str, group_col: str,
                  group_order: Sequence[str], alpha: float = core.ALPHA,
                  seed: int = core.DEFAULT_SEED, detailed: bool = True) -> Dict[str, Any]:
    groups = make_groups(rows, outcome, group_col, group_order)
    k = len(groups)
    n_used = sum(len(g["values"]) for g in groups)
    out: Dict[str, Any] = {
        "mode": "independent", "outcome": outcome, "group": group_col,
        "n_used": n_used, "k": k, "group_order": [g["label"] for g in groups],
        "groups": [{"label": g["label"], "n": len(g["values"]),
                    "values": g["values"] if detailed else None} for g in groups],
        "descriptive": {g["label"]: core.describe_numeric(g["values"]) for g in groups},
        "assumptions": {}, "inference": {}, "method": None, "method_reason": "",
        "warnings": [], "effect_sizes": {}, "pairwise": [],
    }
    if k < 2 or n_used < 5:
        out["method"] = "insufficient"
        out["method_reason"] = ("fewer than two groups or n<5 (small-sample rule): descriptive statistics only; "
                                "cannot test")
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        return out
    n_min = min(len(g["values"]) for g in groups)
    small_groups = [g["label"] for g in groups if len(g["values"]) < 5]
    if (k == 2 and n_min < 5) or (k >= 3 and all(len(g["values"]) < 5 for g in groups)):
        out["method"] = "insufficient"
        out["method_reason"] = ("small-sample rule (n<5 in a two-group design, or all groups <5): "
                                "descriptive statistics only; cannot test")
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        return out
    if any(len(set(g["values"])) < 2 for g in groups) and all(len(set(g["values"])) < 2 for g in groups):
        out["method"] = "insufficient"
        out["method_reason"] = "all groups are constant; no variance to test"
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        return out
    norm = _normality(groups)
    all_normal, assessable = _all_normal(norm, alpha)
    lev = _levene(groups)
    equal_var = bool(lev.get("available") and lev.get("p") is not None and lev["p"] >= alpha)
    out["assumptions"] = {
        "normality": norm, "normality_alpha": alpha,
        "all_groups_normal": all_normal if assessable else None,
        "normality_assessable": assessable,
        "levene": lev, "equal_variance": equal_var if lev.get("available") else None,
        "homogeneity_alpha": alpha,
        "notes": [],
    }
    if any(n["available"] and n["p"] is not None and n["p"] < alpha for n in norm):
        out["assumptions"]["notes"].append(
            "At least one group rejects normality at alpha=%.3g; a distribution-free test is selected." % alpha)
    if lev.get("available") and lev.get("p") is not None and lev["p"] < alpha:
        out["assumptions"]["notes"].append(
            "Levene test rejects equal variances at alpha=%.3g; a heteroscedastic-robust test is selected." % alpha)
    if not assessable:
        out["assumptions"]["notes"].append(
            "Normality could not be assessed for all groups (small n and no SciPy); a distribution-free test is used safely.")

    zero_var_groups = [g["label"] for g in groups if len(set(g["values"])) < 2]
    if zero_var_groups:
        out["warnings"].append("Zero within-group variance in: " + ", ".join(zero_var_groups))
    if small_groups:
        out["warnings"].append(
            "Groups with n<5: %s; pairwise comparisons involving these groups have very low power "
            "and should not be interpreted as confirmatory." % ", ".join(small_groups))
        out["assumptions"]["notes"].append(
            "At least one group has n<5; a distribution-free test is used for the overall comparison "
            "and tiny-group pairwise results are flagged as low-power.")

    method = "insufficient"
    if k == 2:
        if assessable and all_normal and equal_var and not zero_var_groups:
            method = "student_t"
        elif assessable and all_normal and not equal_var and not zero_var_groups:
            method = "welch_t"
        else:
            method = "mann_whitney"
    else:
        if small_groups:
            method = "kruskal_wallis"
        elif assessable and all_normal and equal_var and not zero_var_groups:
            method = "oneway_anova"
        elif assessable and all_normal and not equal_var and not zero_var_groups:
            method = "welch_anova"
        else:
            method = "kruskal_wallis"
    out["method"] = method
    out["method_reason"] = (
        "Design: independent groups (k=%d).%s Normality: %s; Levene homogeneity: %s. Selected %s."
        % (k,
           (" Tiny groups (n<5): %s." % ", ".join(small_groups)) if small_groups else "",
           "all groups compatible with normality" if assessable and all_normal else
           ("normality rejected/uncertain" if assessable else "not assessable"),
           ("equal variances" if equal_var else ("unequal variances" if lev.get("available") else "not assessable")),
           _method_label(method))
    )
    inf: Dict[str, Any] = {"available": True, "method": method, "method_label": _method_label(method)}
    effect: Dict[str, Any] = {}
    if method in ("student_t", "welch_t"):
        a, b = groups[0]["values"], groups[1]["values"]
        res = core.student_t_test(a, b, alpha) if method == "student_t" else core.welch_t_test(a, b, alpha)
        inf.update(res)
        hg = core.hedges_g_ci(a, b, alpha)
        effect = {"primary_effect": "hedges_g", "value": hg.get("hedges_g"),
                  "ci95": hg.get("ci95"), "cohens_d": hg.get("cohens_d"),
                  "definition": "Hedges g for group1 minus group2; positive means group1 has the larger mean.",
                  "method": "Hedges g with normal large-sample CI", "direction": "group1 - group2"}
        out["effect_sizes"] = effect
        out["confidence_intervals"] = {
            "mean_difference": inf.get("ci95"), "mean_difference_estimate": inf.get("diff"),
            "group_means": {g["label"]: core.describe_numeric(g["values"])["mean_ci95"] for g in groups},
            "note": "95% CI for the difference in means (same test as the primary test); not an individual reference range.",
        }
        p = inf.get("p")
        out["inference"] = inf
    elif method == "mann_whitney":
        a, b = groups[0]["values"], groups[1]["values"]
        res = core.mann_whitney_u(a, b, alpha, bootstrap_ci=True,
                                  n_boot=500 if detailed else 100, seed=seed)
        inf.update(res)
        inf["method_label"] = _method_label("mann_whitney")
        effect = {"primary_effect": "rank_biserial", "value": res.get("rank_biserial"),
                  "ci95": res.get("rank_biserial_ci95"),
                  "probability_of_superiority": res.get("probability_of_superiority"),
                  "hodges_lehmann": res.get("hodges_lehmann"),
                  "hodges_lehmann_ci95": res.get("hodges_lehmann_ci95"),
                  "hodges_lehmann_method": res.get("hodges_lehmann_method"),
                  "definition": "Rank-biserial correlation (group1 - group2); 0 means no stochastic dominance, positive means group1 tends higher. Hodges-Lehmann is the median pairwise difference (group1 - group2).",
                  "method": "Mann-Whitney U; rank-biserial CI and Hodges-Lehmann CI are percentile bootstrap intervals.",
                  "direction": "group1 - group2"}
        out["effect_sizes"] = effect
        # mean-difference CI as a descriptive complement; label clearly
        desc_ci = core.welch_t_test(a, b, alpha)
        out["confidence_intervals"] = {
            "mean_difference": desc_ci.get("ci95") if desc_ci.get("available") else None,
            "mean_difference_estimate": desc_ci.get("diff") if desc_ci.get("available") else None,
            "effect_ci": effect.get("ci95"),
            "hodges_lehmann_ci": effect.get("hodges_lehmann_ci95"),
            "group_means": {g["label"]: core.describe_numeric(g["values"])["mean_ci95"] for g in groups},
            "note": "Effect CI is a bootstrap interval for the rank-biserial correlation; Hodges-Lehmann CI is a bootstrap interval for the median pairwise difference; mean-difference CI is a Welch descriptive complement, not the primary test.",
        }
        out["inference"] = inf
    elif method in ("oneway_anova", "welch_anova"):
        if method == "oneway_anova":
            res = core.oneway_anova([g["values"] for g in groups])
        else:
            res = core.welch_anova([g["values"] for g in groups])
            if not res.get("available"):
                # safe fallback
                out["warnings"].append("Welch ANOVA unavailable (%s); fell back to Kruskal-Wallis." % res.get("reason"))
                method = "kruskal_wallis"
                out["method"] = method
                res = core.kruskal_wallis([g["values"] for g in groups])
                inf["method"] = method
                inf["method_label"] = _method_label(method)
                inf["available"] = True
        if method in ("oneway_anova", "welch_anova"):
            inf.update(res)
            inf["method_label"] = _method_label(method)
            # effect size: eta/omega from the classic ANOVA decomposition (descriptive under Welch)
            an = core.oneway_anova([g["values"] for g in groups])
            eta = an.get("eta_squared") if an.get("available") else None
            omega = an.get("omega_squared") if an.get("available") else None
            ci = core.bootstrap_ci([g["values"] for g in groups], core.eta_squared,
                                   n_boot=500 if detailed else 100, seed=seed)
            omega_ci = core.bootstrap_ci([g["values"] for g in groups], core.omega_squared,
                                         n_boot=500 if detailed else 100, seed=seed)
            effect = {"primary_effect": "eta_squared", "value": eta, "ci95": ci,
                      "omega_squared": omega, "omega_squared_ci95": omega_ci,
                      "definition": "eta^2 = SS_between / SS_total and omega^2 = (SS_between - df1*MS_within)/(SS_total + MS_within) for the one-way model; both CIs are percentile bootstrap intervals across groups (500 resamples).",
                      "method": "one-way ANOVA decomposition (%s)" % ("Welch ANOVA inference" if method == "welch_anova" else "classic ANOVA"),
                      "direction": "share of total variability explained by group",
                      "note": "Under Welch ANOVA the eta^2/omega^2 values come from the classic ANOVA decomposition and are descriptive effect sizes, not the Welch test statistic's own effect size."}
            out["effect_sizes"] = effect
            out["confidence_intervals"] = {
                "group_means": {g["label"]: core.describe_numeric(g["values"])["mean_ci95"] for g in groups},
                "eta_squared": ci,
                "omega_squared": omega_ci,
                "note": "Group mean 95% CIs use the t distribution within each group; eta^2/omega^2 CIs are bootstrap intervals.",
            }
            out["inference"] = inf
        else:
            # fall through to Kruskal block below
            pass
    if method == "kruskal_wallis":
        res = core.kruskal_wallis([g["values"] for g in groups])
        inf.update(res)
        inf["method"] = method
        inf["method_label"] = _method_label(method)
        ci = core.bootstrap_ci([g["values"] for g in groups], core.epsilon_squared,
                               n_boot=500 if detailed else 100, seed=seed)
        effect = {"primary_effect": "epsilon_squared", "value": res.get("epsilon_squared"),
                  "ci95": ci,
                  "definition": "epsilon^2 = H/(N-1) for Kruskal-Wallis; a rank-based proportion of variability, not directly comparable to eta^2. CI is a bootstrap interval.",
                  "method": "Kruskal-Wallis H with tie correction; percentile bootstrap CI",
                  "direction": "share of rank variability explained by group"}
        out["effect_sizes"] = effect
        out["confidence_intervals"] = {
            "group_means": {g["label"]: core.describe_numeric(g["values"])["mean_ci95"] for g in groups},
            "epsilon_squared": ci,
            "note": "The primary test is rank-based; group mean CIs are descriptive and do not replace the Kruskal-Wallis inference.",
        }
        out["inference"] = inf
        if detailed:
            dunn = core.dunn_test([g["values"] for g in groups], [g["label"] for g in groups], alpha)
            # attach rank-biserial effects and CIs
            for row in dunn:
                a = next(g["values"] for g in groups if g["label"] == row["group1"])
                b = next(g["values"] for g in groups if g["label"] == row["group2"])
                mw = core.mann_whitney_u(a, b, alpha, bootstrap_ci=False)
                row["rank_biserial"] = mw.get("rank_biserial")
                row["probability_of_superiority"] = mw.get("probability_of_superiority")
                mw2 = core.mann_whitney_u(a, b, alpha, bootstrap_ci=True, n_boot=400,
                                           seed=seed + 17 * len(out["pairwise"]))
                row["rank_biserial_ci95"] = mw2.get("rank_biserial_ci95")
                row["effect_size"] = row["rank_biserial"]
                row["effect_size_ci95"] = row.get("rank_biserial_ci95")
                row["method"] = "Dunn test (rank sums) with Holm correction"
                row["available"] = True
                out["pairwise"].append(row)
    elif method in ("student_t", "welch_t", "oneway_anova", "welch_anova"):
        if detailed:
            family = method if method in ("student_t", "welch_t") else (
                "student_t" if method == "oneway_anova" else "welch_t")
            out["pairwise"] = _pairwise_tests(groups, family, alpha, seed, bootstrap=False)
    else:
        out["inference"] = {"available": False, "reason": out["method_reason"]}

    # Record effect as missing if unavailable; never fabricate.
    if not out["effect_sizes"]:
        out["effect_sizes"] = {"primary_effect": None, "value": None, "ci95": None,
                               "definition": None, "method": None, "direction": None}
    if not out.get("confidence_intervals"):
        out["confidence_intervals"] = {}
    if out["inference"].get("available"):
        out["inference"]["alpha"] = alpha
        out["inference"]["two_sided"] = True
    out["n_used"] = n_used
    out["descriptive"] = {g["label"]: core.describe_numeric(g["values"]) for g in groups}
    out["groups"] = [{"label": g["label"], "n": len(g["values"])} for g in groups]
    if out.get("pairwise") and small_groups:
        _filter_tiny_pairwise(out["pairwise"], alpha)
    return out


def long_pairs(rows: Sequence[Dict[str, Any]], struct: Dict[str, Any]):
    """Wide pairs from a long id x time table (complete 2-level pairs only)."""
    idc, tc, outcome = struct["id"], struct["time"], struct["outcome"]
    levels = list(struct["levels"])[:2]
    by: Dict[str, Dict[str, Any]] = {}
    for r in rows:
        idv, tv, val = r.get(idc), r.get(tc), r.get(outcome)
        if idv is None or tv is None:
            continue
        lev = _group_key(tv)
        if lev in levels:
            by.setdefault(str(idv), {})[lev] = val
    pairs = []
    dropped = 0
    for key in sorted(by):
        d = by[key]
        if all(lev in d and isinstance(d[lev], (int, float)) and not isinstance(d[lev], bool)
               for lev in levels):
            pairs.append((float(d[levels[0]]), float(d[levels[1]])))
        else:
            dropped += 1
    return pairs, dropped


def long_blocks(rows: Sequence[Dict[str, Any]], struct: Dict[str, Any]):
    """Complete repeated-measure blocks: list of per-level value vectors."""
    idc, tc, outcome = struct["id"], struct["time"], struct["outcome"]
    levels = list(struct["levels"])
    by: Dict[str, Dict[str, Any]] = {}
    for r in rows:
        idv, tv, val = r.get(idc), r.get(tc), r.get(outcome)
        if idv is None or tv is None:
            continue
        lev = _group_key(tv)
        if lev in levels:
            by.setdefault(str(idv), {})[lev] = val
    blocks = []
    dropped = 0
    for key in sorted(by):
        d = by[key]
        if all(lev in d and isinstance(d[lev], (int, float)) and not isinstance(d[lev], bool)
               for lev in levels):
            blocks.append([float(d[lev]) for lev in levels])
        else:
            dropped += 1
    return blocks, dropped


def analyze_paired_pairs(pairs: Sequence[Tuple[float, float]], labels: Sequence[str],
                         alpha: float = core.ALPHA, seed: int = core.DEFAULT_SEED,
                         extra: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    pairs = [(float(a), float(b)) for a, b in pairs]
    x = [p[0] for p in pairs]
    y = [p[1] for p in pairs]
    out: Dict[str, Any] = {"mode": "paired", "columns": list(labels), "n_pairs": len(pairs),
                           "descriptive": {"first": core.describe_numeric(x),
                                           "second": core.describe_numeric(y),
                                           "differences": core.describe_numeric([a - b for a, b in pairs])},
                           "assumptions": {}, "inference": {}, "method": None,
                           "method_reason": "", "warnings": [], "effect_sizes": {},
                           "confidence_intervals": {}}
    if extra:
        out.update(extra)
    if len(pairs) < 5:
        out["method"] = "insufficient"
        out["method_reason"] = ("n_pairs<5 (small-sample rule): descriptive statistics only; "
                                "no inference is performed")
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        out["effect_sizes"] = {"primary_effect": None, "value": None, "ci95": None,
                               "definition": None, "method": None, "direction": None}
        return out
    diffs = [a - b for a, b in pairs]
    # D'Agostino needs n>=8; Shapiro is used when SciPy is present.  For n<8
    # without SciPy, a distribution-free paired test is the conservative choice.
    norm = core.shapiro_wilk(diffs)
    all_normal = bool(norm.get("available") and norm.get("p") is not None and norm["p"] >= alpha)
    out["assumptions"] = {
        "normality_of_differences": norm,
        "all_differences_normal": all_normal if norm.get("available") else None,
        "normality_assessable": bool(norm.get("available")),
        "notes": [],
    }
    if norm.get("available") and not all_normal:
        out["assumptions"]["notes"].append("Differences reject normality; Wilcoxon signed-rank is selected.")
    if not norm.get("available"):
        out["assumptions"]["notes"].append("Normality of differences not assessable; Wilcoxon signed-rank is used safely.")
    if all_normal:
        out["method"] = "paired_t"
        res = core.paired_t_test(x, y, alpha)
        out["inference"] = res
        out["inference"].update({"available": True, "method": "paired_t",
                                 "method_label": _method_label("paired_t")})
        effect = {"primary_effect": "cohens_dz", "value": res.get("cohens_dz"),
                  "ci95": res.get("dz_ci95"), "definition": "Cohen's d_z = mean paired difference / SD of paired differences (first - second).",
                  "method": "paired t; normal large-sample CI for d_z", "direction": "first - second"}
        out["effect_sizes"] = effect
        out["confidence_intervals"] = {"mean_difference": res.get("ci95"),
                                       "effect_ci": res.get("dz_ci95"),
                                       "note": "95% CI for the mean paired difference (first minus second)."}
        out["method_reason"] = "Paired design; differences compatible with normality; paired t-test used."
    else:
        out["method"] = "wilcoxon"
        res = core.wilcoxon_signed_rank(x, y, alpha, bootstrap_ci=True, n_boot=500, seed=seed)
        out["inference"] = res
        out["inference"].update({"available": True, "method": "wilcoxon",
                                 "method_label": _method_label("wilcoxon")})
        effect = {"primary_effect": "matched_pairs_rank_biserial",
                  "value": res.get("matched_pairs_rank_biserial"),
                  "ci95": res.get("rank_biserial_ci95"),
                  "definition": "Matched-pairs rank-biserial correlation (first - second); positive means first tends higher.",
                  "method": "Wilcoxon signed-rank; percentile bootstrap CI", "direction": "first - second"}
        out["effect_sizes"] = effect
        ptd = core.paired_t_test(x, y, alpha)
        out["confidence_intervals"] = {"mean_difference": ptd.get("ci95") if ptd.get("available") else None,
                                       "effect_ci": res.get("rank_biserial_ci95"),
                                       "note": "Effect CI is a bootstrap interval for the matched-pairs rank-biserial correlation; mean-difference CI is a descriptive paired-t complement."}
        out["method_reason"] = "Paired design; differences not compatible with normality or not assessable; Wilcoxon signed-rank used."
    out["descriptive"]["group_summary"] = {"first": out["descriptive"]["first"],
                                           "second": out["descriptive"]["second"]}
    return out


def analyze_paired(rows: Sequence[Dict[str, Any]], col1: str, col2: str,
                   alpha: float = core.ALPHA, seed: int = core.DEFAULT_SEED) -> Dict[str, Any]:
    pairs = []
    for r in rows:
        a, b = r.get(col1), r.get(col2)
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            pairs.append((float(a), float(b)))
    return analyze_paired_pairs(pairs, [col1, col2], alpha, seed,
                                {"source": "wide", "columns_requested": [col1, col2]})


def analyze_paired_long(rows: Sequence[Dict[str, Any]], struct: Dict[str, Any],
                        alpha: float = core.ALPHA, seed: int = core.DEFAULT_SEED) -> Dict[str, Any]:
    pairs, dropped = long_pairs(rows, struct)
    levels = list(struct["levels"])[:2]
    labels = ["%s (%s)" % (struct["outcome"], levels[0]),
              "%s (%s)" % (struct["outcome"], levels[1])]
    out = analyze_paired_pairs(pairs, labels, alpha, seed,
                               {"source": "long", "paired_long": struct,
                                "n_pairs_dropped_incomplete": dropped})
    out["paired_long"] = struct
    return out


def analyze_repeated_blocks(blocks: Sequence[Sequence[float]], levels: Sequence[str],
                            alpha: float = core.ALPHA, seed: int = core.DEFAULT_SEED,
                            source: str = "wide") -> Dict[str, Any]:
    k = len(levels)
    out: Dict[str, Any] = {
        "mode": "repeated", "columns": list(levels), "levels": list(levels),
        "n_blocks": len(blocks), "source": source,
        "descriptive": {lev: core.describe_numeric([b[j] for b in blocks])
                        for j, lev in enumerate(levels)},
        "assumptions": {}, "inference": {}, "method": None, "method_reason": "",
        "warnings": [], "effect_sizes": {}, "confidence_intervals": {}, "pairwise": [],
    }
    if k < 3 or len(blocks) < 5:
        out["method"] = "insufficient"
        out["method_reason"] = ("n_blocks<5 or fewer than 3 conditions (small-sample rule): "
                                "descriptive statistics only; no inference is performed")
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        out["effect_sizes"] = {"primary_effect": None, "value": None, "ci95": None,
                               "definition": None, "method": None, "direction": None}
        return out
    groups = [[b[j] for b in blocks] for j in range(k)]
    res = core.friedman_test(groups, alpha)
    out["assumptions"] = {
        "note": "Repeated-measures design identified first. Friedman test is distribution-free; "
                "normality and sphericity are not required for the primary test, and a parametric "
                "repeated-measures ANOVA is not forced.",
        "design": "repeated_measures",
        "k_conditions": k, "n_blocks": len(blocks),
    }
    out["method"] = "friedman"
    out["inference"] = dict(res)
    out["inference"].update({"available": True, "method": "friedman",
                             "method_label": _method_label("friedman")})
    eff: Dict[str, Any] = {
        "primary_effect": "kendall_w", "value": res.get("kendall_w"), "ci95": None,
        "definition": "Kendall's W = Friedman Q / (n_blocks * (k - 1)); 0 = no agreement, 1 = perfect agreement across repeated conditions.",
        "method": "Friedman rank-based effect size; percentile bootstrap across blocks (500 resamples)",
        "direction": "agreement across repeated conditions",
    }
    rng = random.Random(seed)
    vals = []
    for _ in range(500):
        sample = [blocks[rng.randrange(len(blocks))] for _ in range(len(blocks))]
        gg = [[b[j] for b in sample] for j in range(k)]
        fr = core.friedman_test(gg, alpha)
        if fr.get("available") and fr.get("kendall_w") is not None:
            vals.append(fr["kendall_w"])
    if vals:
        eff["ci95"] = [core.quantile(vals, 0.025), core.quantile(vals, 0.975)]
    out["effect_sizes"] = eff
    out["confidence_intervals"] = {
        "effect_ci": eff.get("ci95"),
        "note": "Bootstrap CI is a percentile interval of Kendall's W across resampled blocks; "
                "it is an estimator interval, not an individual reference range.",
    }
    rows = []
    for i in range(k):
        for j in range(i + 1, k):
            a = [b[i] for b in blocks]
            c = [b[j] for b in blocks]
            wr = core.wilcoxon_signed_rank(a, c, alpha, bootstrap_ci=False)
            row: Dict[str, Any] = {
                "group1": levels[i], "group2": levels[j], "n_pairs": len(blocks),
                "method": "Wilcoxon signed-rank (paired) + Holm",
                "available": bool(wr.get("available")), "p": wr.get("p"),
                "matched_pairs_rank_biserial": wr.get("matched_pairs_rank_biserial"),
            }
            if wr.get("available"):
                w2 = core.wilcoxon_signed_rank(a, c, alpha, bootstrap_ci=True, n_boot=300,
                                               seed=seed + 31 * i + j)
                row["rank_biserial_ci95"] = w2.get("rank_biserial_ci95")
                row["effect_size"] = wr.get("matched_pairs_rank_biserial")
                row["effect_size_ci95"] = row["rank_biserial_ci95"]
            rows.append(row)
    adj = core.holm_adjust([r.get("p") for r in rows])
    for r, pa in zip(rows, adj):
        r["p_holm"] = pa
        r["significant_holm"] = bool(pa is not None and pa < alpha)
    out["pairwise"] = rows
    out["method_reason"] = (
        "Repeated-measures design (k=%d conditions, n=%d complete blocks) identified before testing; "
        "Friedman test (within-block ranks, tie-corrected) with Kendall's W; post-hoc paired "
        "Wilcoxon signed-rank tests with Holm correction. Measurements are not treated as independent groups."
        % (k, len(blocks)))
    out["inference"]["alpha"] = alpha
    out["inference"]["two_sided"] = True
    return out


def analyze_repeated_long(rows: Sequence[Dict[str, Any]], struct: Dict[str, Any],
                          alpha: float = core.ALPHA, seed: int = core.DEFAULT_SEED) -> Dict[str, Any]:
    blocks, dropped = long_blocks(rows, struct)
    out = analyze_repeated_blocks(blocks, list(struct["levels"]), alpha, seed, source="long")
    out["repeated_long"] = struct
    out["n_blocks_dropped_incomplete"] = dropped
    out["level_source"] = {"id": struct["id"], "time": struct["time"], "outcome": struct["outcome"]}
    return out


def analyze_repeated_wide(rows: Sequence[Dict[str, Any]], columns: Sequence[str],
                          alpha: float = core.ALPHA, seed: int = core.DEFAULT_SEED) -> Dict[str, Any]:
    blocks = []
    for r in rows:
        vals = [r.get(c) for c in columns]
        if all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in vals):
            blocks.append([float(v) for v in vals])
    return analyze_repeated_blocks(blocks, list(columns), alpha, seed, source="wide")


def analyze_regression(rows: Sequence[Dict[str, Any]], outcome: str,
                       predictors: Sequence[str], alpha: float = core.ALPHA) -> Dict[str, Any]:
    data_rows = []
    for r in rows:
        y = r.get(outcome)
        xv = [r.get(c) for c in predictors]
        if isinstance(y, (int, float)) and not isinstance(y, bool) and \
                all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in xv):
            data_rows.append(r)
    out: Dict[str, Any] = {
        "mode": "regression", "outcome": outcome, "predictors": list(predictors),
        "n_used": len(data_rows), "descriptive": {}, "assumptions": {},
        "inference": {}, "method": None, "method_reason": "", "warnings": [],
        "effect_sizes": {}, "confidence_intervals": {}, "pairwise": [],
    }
    if len(data_rows) < 5 or len(data_rows) <= len(predictors) + 1:
        out["method"] = "insufficient"
        out["method_reason"] = ("n<5 or n<=p+1 (small-sample rule): descriptive statistics only; "
                                "no regression inference is performed")
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        out["effect_sizes"] = {"primary_effect": None, "value": None, "ci95": None,
                               "definition": None, "method": None, "direction": None}
        return out
    y = [float(r[outcome]) for r in data_rows]
    x_rows = [[float(r[c]) for c in predictors] for r in data_rows]
    res = core.ols_regression(y, x_rows, names=predictors, alpha=alpha)
    if not res.get("available"):
        out["method"] = "insufficient"
        out["method_reason"] = "cannot test: %s" % res.get("reason")
        out["inference"] = {"available": False, "reason": out["method_reason"]}
        out["effect_sizes"] = {"primary_effect": None, "value": None, "ci95": None,
                               "definition": None, "method": None, "direction": None}
        return out
    out["method"] = "ols_regression"
    out["inference"] = {
        "available": True, "method": "ols_regression", "method_label": _method_label("ols_regression"),
        "statistic": res.get("f_statistic"), "df1": res.get("df1"), "df2": res.get("df2"),
        "p": res.get("f_p"), "p_is_overall_f_test": True,
        "r_squared": res.get("r_squared"), "n": res.get("n"),
    }
    out["assumptions"] = res.get("assumptions", {})
    out["coefficients"] = {"intercept": res.get("intercept"), "terms": res.get("terms")}
    out["vif"] = res.get("vif")
    out["r_squared"] = res.get("r_squared")
    out["adj_r_squared"] = res.get("adj_r_squared")
    out["f_statistic"] = res.get("f_statistic")
    out["f_p"] = res.get("f_p")
    out["df_resid"] = res.get("df_resid")
    out["residual_sd"] = res.get("residual_sd")
    out["effect_sizes"] = {
        "primary_effect": "r_squared", "value": res.get("r_squared"),
        "ci95": None,
        "adj_r_squared": res.get("adj_r_squared"),
        "definition": "R^2 = 1 - SSE/SST for the OLS model with an intercept; adjusted R^2 is also reported.",
        "method": "OLS normal-equation fit; coefficient t CIs; residual/BP diagnostics",
        "direction": "share of outcome variance explained by the predictors",
        "note": "No CI is reported for R^2 because no stable distribution-free interval is implemented; coefficient CIs are reported instead.",
    }
    out["confidence_intervals"] = {
        "coefficients": {t["name"]: t.get("ci95") for t in res.get("terms", [])},
        "intercept": (res.get("intercept") or {}).get("ci95"),
        "note": "95% t-based CIs for regression coefficients (df = n - p - 1).",
    }
    out["method_reason"] = (
        "Regression design (outcome=%s; predictors=%s; n=%d). OLS fitted after checking the scatterplot/"
        "linearity assumption; coefficient CIs, R^2, overall F, residual normality, Breusch-Pagan "
        "heteroscedasticity and VIF collinearity are reported. Linear regression is an association model, "
        "not a causal claim."
        % (outcome, ", ".join(predictors), len(data_rows)))
    return out


def analyze_correlations(rows: Sequence[Dict[str, Any]], columns: Sequence[str],
                         alpha: float = core.ALPHA, detailed: bool = True) -> Dict[str, Any]:
    numeric_cols = [c for c in columns if _num_values(rows, c)]
    pairs = []
    matrix = {}
    for i in range(len(numeric_cols)):
        for j in range(i + 1, len(numeric_cols)):
            a, b = numeric_cols[i], numeric_cols[j]
            x = [r.get(a) for r in rows]
            y = [r.get(b) for r in rows]
            pr = core.pearson_corr(x, y, alpha)
            sp = core.spearman_corr(x, y, alpha)
            n = sum(1 for u, v in zip(x, y) if isinstance(u, (int, float)) and isinstance(v, (int, float)))
            if n < 3:
                continue
            lin = core.linearity_test(x, y, alpha)
            infer_ok = n >= 5
            row = {
                "x": a, "y": b, "n": n,
                "pearson_r": pr.get("r"),
                "pearson_p": pr.get("p") if infer_ok else None,
                "pearson_ci95": (pr.get("ci95") if pr.get("available") else None) if infer_ok else None,
                "spearman_rho": sp.get("rho"),
                "spearman_p": sp.get("p") if infer_ok else None,
                "linearity": lin,
                "inference_available": infer_ok,
            }
            if not infer_ok:
                row["note"] = "n<5 (small-sample rule): descriptive coefficients only; no inference"
            pairs.append(row)
    # Pearson matrix (pairwise complete observations) for the heatmap.
    for a in numeric_cols:
        matrix[a] = {}
        for b in numeric_cols:
            if a == b:
                matrix[a][b] = 1.0
            else:
                x = [r.get(a) for r in rows]
                y = [r.get(b) for r in rows]
                n = sum(1 for u, v in zip(x, y) if isinstance(u, (int, float)) and isinstance(v, (int, float)))
                pr = core.pearson_corr(x, y, alpha)
                matrix[a][b] = pr.get("r") if (pr.get("available") and n >= 5) else None
    pairs.sort(key=lambda r: (-abs(r["pearson_r"]) if r.get("pearson_r") is not None else 99,
                              str(r["x"]), str(r["y"])))
    return {"columns": numeric_cols, "pairs": pairs if detailed else pairs[:30],
            "matrix": matrix,
            "note": "Exploratory correlations; p-values are unadjusted; each pair has a quadratic-term "
                    "linearity check and Pearson r is reported with its Fisher-z CI."}


def analyze_associations(rows: Sequence[Dict[str, Any]], columns: Sequence[str],
                         alpha: float = core.ALPHA) -> List[Dict[str, Any]]:
    cats = []
    for c in columns:
        vals = [r.get(c) for r in rows if r.get(c) is not None]
        if vals and len({str(v) for v in vals}) >= 2 and len({str(v) for v in vals}) <= 12:
            cats.append(c)
    out = []
    for i in range(len(cats)):
        for j in range(i + 1, len(cats)):
            pairs = [(str(r.get(cats[i])), str(r.get(cats[j]))) for r in rows
                     if r.get(cats[i]) is not None and r.get(cats[j]) is not None]
            if len(pairs) < 5:
                continue
            res = core.chi_square_test(pairs, alpha, n_boot=200)
            if res.get("available"):
                res.update({"var1": cats[i], "var2": cats[j]})
                out.append(res)
    return out


# ---------------------------------------------------------------------------
# SVG figures (standard library only)
# ---------------------------------------------------------------------------

def _svg_escape(text: Any) -> str:
    return html.escape(str(text if text is not None else ""), quote=True)


def _nice_num(x: float) -> str:
    if abs(x) >= 10000 or (abs(x) < 0.001 and x != 0):
        return "%.2g" % x
    s = "%.4f" % x
    return s.rstrip("0").rstrip(".")


def _nice_ticks(lo: float, hi: float, n: int = 5) -> List[float]:
    if not math.isfinite(lo) or not math.isfinite(hi):
        return [0.0, 1.0]
    if hi <= lo:
        pad = abs(lo) * 0.05 or 1.0
        lo, hi = lo - pad, hi + pad
    span = hi - lo
    raw = span / max(1, n - 1)
    mag = 10 ** math.floor(math.log10(raw))
    norm = raw / mag
    if norm <= 1:
        step = 1 * mag
    elif norm <= 2:
        step = 2 * mag
    elif norm <= 5:
        step = 5 * mag
    else:
        step = 10 * mag
    start = math.floor(lo / step) * step
    ticks = []
    v = start
    while v <= hi + step * 0.51:
        if v >= lo - step * 0.51:
            ticks.append(v)
        v += step
        if len(ticks) > 20:
            break
    if len(ticks) < 2:
        ticks = [lo, hi]
    return ticks


def _wrap(s: str, width: int = 16) -> List[str]:
    words = str(s).replace("_", " ").split()
    lines: List[str] = []
    cur = ""
    for w in words:
        if len(cur) + len(w) + 1 <= width:
            cur = (cur + " " + w).strip()
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines or [str(s)[:width]]


def _marker(x: float, y: float, shape: str, color: str, size: float = 4.0,
            opacity: float = 0.8) -> str:
    if shape == "square":
        return ('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" '
                'opacity="%.2f"/>' % (x - size, y - size, size * 2, size * 2, color, opacity))
    if shape == "triangle":
        return ('<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="%s" opacity="%.2f"/>'
                % (x, y - size * 1.15, x - size, y + size * 0.85, x + size, y + size * 0.85, color, opacity))
    if shape == "diamond":
        return ('<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="%s" opacity="%.2f"/>'
                % (x, y - size * 1.15, x + size, y, x, y + size * 1.15, x - size, y, color, opacity))
    if shape == "cross":
        return ('<path d="M %.2f %.2f L %.2f %.2f M %.2f %.2f L %.2f %.2f" stroke="%s" '
                'stroke-width="1.7" opacity="%.2f" fill="none"/>'
                % (x - size, y - size, x + size, y + size, x - size, y + size, x + size, y - size, color, opacity))
    if shape == "star":
        return ('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="none" stroke="%s" stroke-width="1.4" opacity="%.2f"/>'
                % (x, y, size, color, opacity))
    return ('<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" opacity="%.2f"/>'
            % (x, y, size, color, opacity))


def _svg_start(width: float, height: float, title: str, desc: str = "") -> List[str]:
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" '
        'role="img" aria-label="%s">' % (int(width), int(height), int(width), int(height), _svg_escape(title)),
        '<title>%s</title>' % _svg_escape(title),
    ]
    if desc:
        out.append('<desc>%s</desc>' % _svg_escape(desc))
    out.append('<rect width="100%%" height="100%%" fill="#ffffff"/>')
    out.append('<style>text{font-family:Segoe UI, Arial, Helvetica, sans-serif; fill:#222;}'
               '.tick{font-size:11px;} .label{font-size:12px;} .title{font-size:17px;font-weight:600;}'
               '.subtitle{font-size:11px;fill:#555;} .small{font-size:10px;fill:#555;}'
               '.grid{stroke:#e6e6e6;stroke-width:1;} .axis{stroke:#333;stroke-width:1.2;}</style>')
    return out


def _svg_end(out: List[str]) -> None:
    out.append("</svg>")


def _write_svg(path: Path, parts: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "\n".join(parts) + "\n"
    ET.fromstring(text)
    path.write_text(text, encoding="utf-8")


def boxplot_svg(path: Path, outcome: str, unit: Optional[str],
                groups: Sequence[Dict[str, Any]], method_label: str,
                alpha: float) -> Dict[str, Any]:
    k = len(groups)
    allvals = [v for g in groups for v in g["values"]]
    lo, hi = min(allvals), max(allvals)
    pad = (hi - lo) * 0.08 if hi > lo else (abs(lo) * 0.05 or 1.0)
    ymin, ymax = lo - pad, hi + pad
    left, right, top, bottom = 86, 36, 82, 116
    plot_w = max(220.0, 142.0 * k)
    width = left + plot_w + right
    height = 520.0
    y_of = lambda v: top + (ymax - v) / (ymax - ymin) * (height - top - bottom)
    ticks = _nice_ticks(ymin, ymax, 6)
    out = _svg_start(width, height, "Primary outcome by group",
                     "Box plot with jittered individual observations. n=%d; %d groups." % (len(allvals), k))
    ylab = outcome + ((" (%s)" % unit) if unit else "")
    out.append('<text x="%.1f" y="28" class="title">Primary outcome by group</text>' % left)
    out.append('<text x="%.1f" y="47" class="subtitle">%s; n=%d; box = median and IQR, whiskers = 1.5 x IQR; points = observations (deterministic jitter)</text>'
               % (left, _svg_escape(ylab), len(allvals)))
    out.append('<text x="18" y="%.1f" class="label" transform="rotate(-90 18 %.1f)" text-anchor="middle">%s</text>'
               % (top + (height - top - bottom) / 2, top + (height - top - bottom) / 2, _svg_escape(ylab)))
    for t in ticks:
        if t < ymin - 1e-12 or t > ymax + 1e-12:
            continue
        y = y_of(t)
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="grid"/>' % (left, y, left + plot_w, y))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end">%s</text>' % (left - 8, y + 4, _nice_num(t)))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (left, height - bottom, left + plot_w, height - bottom))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (left, top, left, height - bottom))
    slot = plot_w / k
    for gi, g in enumerate(groups):
        vals = g["values"]
        color = FIG_COLORS[gi % len(FIG_COLORS)]
        marker = MARKERS[gi % len(MARKERS)]
        st = core.describe_numeric(vals)
        x = left + slot * (gi + 0.5)
        bw = min(48.0, slot * 0.42)
        q1, q3, med = st["q1"], st["q3"], st["median"]
        iqr = st["iqr"] or 0.0
        lo_w = max(st["min"], q1 - 1.5 * iqr) if st["min"] is not None else q1 - 1.5 * iqr
        hi_w = min(st["max"], q3 + 1.5 * iqr) if st["max"] is not None else q3 + 1.5 * iqr
        yq1, yq3, ymed = y_of(q1), y_of(q3), y_of(med)
        ylo, yhi = y_of(lo_w), y_of(hi_w)
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.4"/>' % (x, yq3, x, yhi, color))
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.4"/>' % (x, yq1, x, ylo, color))
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.4"/>' % (x - bw * 0.35, yhi, x + bw * 0.35, yhi, color))
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.4"/>' % (x - bw * 0.35, ylo, x + bw * 0.35, ylo, color))
        out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" fill-opacity="0.18" stroke="%s" stroke-width="1.4"/>'
                   % (x - bw / 2, yq3, bw, max(1.0, yq1 - yq3), color, color))
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="2.4"/>' % (x - bw / 2, ymed, x + bw / 2, ymed, color))
        if st["mean"] is not None:
            out.append('<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="#222" opacity="0.85"/>'
                       % (x, y_of(st["mean"]) - 4, x + 4, y_of(st["mean"]), x, y_of(st["mean"]) + 4, x - 4, y_of(st["mean"])))
        for vi, v in enumerate(vals):
            jitter = (((vi * 37 + 13) % 23) - 11) / 11.0 * slot * 0.26
            out.append(_marker(x + jitter, y_of(v), marker, color, 2.9, 0.62))
        out.append('<text x="%.1f" y="%.1f" class="small" text-anchor="middle">n=%d</text>' % (x, yhi - 9, len(vals)))
        lines = _wrap(g["label"], 14)
        for li, line in enumerate(lines[:3]):
            out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end" transform="rotate(-28 %.1f %.1f)">%s</text>'
                       % (x + 12, height - bottom + 20 + li * 13, x + 12, height - bottom + 20 + li * 13, _svg_escape(line)))
    out.append('<text x="%.1f" y="%.1f" class="small">Test used: %s; alpha = %.3g; pairwise results are in the report.</text>'
               % (left, height - 18, _svg_escape(method_label), alpha))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "boxplot_with_jitter",
            "n": len(allvals), "groups": k,
            "checks": {"box_count": k, "points": len(allvals), "axis_label": ylab}}


def histograms_svg(path: Path, groups: Sequence[Dict[str, Any]], outcome: str,
                   unit: Optional[str]) -> Dict[str, Any]:
    k = len(groups)
    allvals = [v for g in groups for v in g["values"]]
    lo, hi = min(allvals), max(allvals)
    if hi <= lo:
        hi = lo + 1.0
    pad = (hi - lo) * 0.05
    lo, hi = lo - pad, hi + pad
    nbins = max(6, min(18, int(round(math.sqrt(len(allvals))))))
    bin_w = (hi - lo) / nbins
    cols = 2 if k <= 4 else 3
    rows = int(math.ceil(k / cols))
    panel_w, panel_h = 300, 168
    width = 96 + cols * (panel_w + 28) + 18
    height = 82 + rows * (panel_h + 52) + 28
    out = _svg_start(width, height, "Distributions by group",
                     "Small histograms using a common x-axis and common bins.")
    out.append('<text x="24" y="28" class="title">Distributions by group</text>')
    out.append('<text x="24" y="47" class="subtitle">%s; common bins (n=%d); y = count</text>'
               % (_svg_escape(outcome + ((" (%s)" % unit) if unit else "")), len(allvals)))
    for gi, g in enumerate(groups):
        r, c = divmod(gi, cols)
        px = 72 + c * (panel_w + 28)
        py = 72 + r * (panel_h + 52)
        color = FIG_COLORS[gi % len(FIG_COLORS)]
        counts = [0] * nbins
        for v in g["values"]:
            bi = int((v - lo) / bin_w)
            bi = max(0, min(nbins - 1, bi))
            counts[bi] += 1
        ymax = max(counts) or 1
        out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#fbfbfb" stroke="#e5e5e5"/>'
                   % (px, py, panel_w, panel_h))
        out.append('<text x="%.1f" y="%.1f" class="label">%s (n=%d)</text>' % (px + 8, py + 16, _svg_escape(g["label"]), len(g["values"])))
        bx, by = px + 32, py + 26
        bw, bh = panel_w - 44, panel_h - 44
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (bx, by + bh, bx + bw, by + bh))
        for bi, count in enumerate(counts):
            h = (count / ymax) * bh
            x = bx + bi * bw / nbins
            out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" fill-opacity="0.72" stroke="white" stroke-width="0.5"/>'
                       % (x + 0.4, by + bh - h, bw / nbins - 0.8, h, color))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="middle">%s</text>' % (bx, py + panel_h + 15, _nice_num(lo)))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="middle">%s</text>' % (bx + bw / 2, py + panel_h + 15, _nice_num((lo + hi) / 2)))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="middle">%s</text>' % (bx + bw, py + panel_h + 15, _nice_num(hi)))
        out.append('<text x="%.1f" y="%.1f" class="small" text-anchor="end">%d</text>' % (px, by + 6, ymax))
    out.append('<text x="%.1f" y="%.1f" class="small" text-anchor="middle">%s</text>'
               % (width / 2, height - 12, _svg_escape(outcome + ((" (%s)" % unit) if unit else ""))))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "small_multiple_histograms",
            "n": len(allvals), "groups": k, "bins": nbins,
            "checks": {"groups": k, "shared_x_range": [lo, hi]}}


def heatmap_svg(path: Path, labels: Sequence[str], matrix: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    labels = list(labels)
    n = len(labels)
    if n < 2:
        return {"file": None, "type": "heatmap", "skipped": True, "reason": "fewer than 2 numeric variables"}
    max_label = max(len(_wrap(x, 20)[0]) for x in labels) if labels else 10
    left = min(210, max(92, max_label * 6.2 + 18))
    top = 130
    cell = 42 if n <= 8 else (36 if n <= 12 else 30)
    width = left + n * cell + 94
    height = top + n * cell + 86

    def color_for(r: Optional[float]) -> str:
        if r is None:
            return "#e8e8e8"
        v = max(-1.0, min(1.0, float(r)))
        if v >= 0:
            t = v
            a, b = (255, 255, 255), (178, 24, 43)
        else:
            t = -v
            a, b = (255, 255, 255), (33, 102, 172)
        return "#%02x%02x%02x" % tuple(int(round(a[i] + (b[i] - a[i]) * t)) for i in range(3))

    out = _svg_start(width, height, "Pearson correlation matrix",
                     "Pairwise-complete Pearson correlations; fixed [-1, 1] diverging color scale.")
    out.append('<text x="18" y="28" class="title">Pearson correlation matrix</text>')
    out.append('<text x="18" y="47" class="subtitle">Pairwise-complete observations; annotations are r; blue = negative, red = positive</text>')
    for j, lab in enumerate(labels):
        x = left + j * cell + cell / 2
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="start" transform="rotate(-48 %.1f %.1f)">%s</text>'
                   % (x, top - 9, x, top - 9, _svg_escape(lab)))
    for i, row in enumerate(labels):
        y = top + i * cell
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end">%s</text>'
                   % (left - 8, y + cell / 2 + 4, _svg_escape(row)))
        for j, col in enumerate(labels):
            r = matrix.get(row, {}).get(col)
            x = left + j * cell
            out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" stroke="#ffffff" stroke-width="1"/>'
                       % (x, y, cell, cell, color_for(r)))
            if n <= 14 and r is not None:
                txt_color = "#ffffff" if abs(float(r)) > 0.62 else "#222222"
                out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="middle" fill="%s">%.2f</text>'
                           % (x + cell / 2, y + cell / 2 + 4, txt_color, float(r)))
    cbx, cby, cbh = left + n * cell + 34, top, min(n * cell, 220)
    for i in range(cbh):
        r = 1.0 - 2.0 * i / max(1, cbh - 1)
        out.append('<rect x="%.1f" y="%.1f" width="14" height="1.2" fill="%s"/>' % (cbx, cby + i, color_for(r)))
    for frac, lab in ((0, "1"), (0.5, "0"), (1, "-1")):
        out.append('<text x="%.1f" y="%.1f" class="tick">%s</text>' % (cbx + 20, cby + frac * cbh + 4, lab))
    out.append('<text x="%.1f" y="%.1f" class="small">r</text>' % (cbx, cby - 8))
    out.append('<text x="18" y="%.1f" class="small">Values are computed on available pairs; see analysis/correlations.json for n and p-values.</text>'
               % (height - 12))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "correlation_heatmap", "variables": n,
            "checks": {"symmetric": True, "range": [-1, 1], "colorbar": True}}


def _ols_line(points: Sequence[Tuple[float, float]]) -> Optional[Tuple[float, float, Dict[str, Any]]]:
    n = len(points)
    if n < 3:
        return None
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    mx, my = core.mean(xs), core.mean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0:
        return None
    b = sum((x - mx) * (y - my) for x, y in points) / sxx
    a = my - b * mx
    return a, b, core.pearson_corr(xs, ys)


def scatter_svg(path: Path, xcol: str, ycol: str, points: Sequence[Tuple[float, float]],
                unit_x: Optional[str], unit_y: Optional[str], r: Optional[float],
                p: Optional[float]) -> Dict[str, Any]:
    if not points:
        return {"file": None, "type": "scatter", "skipped": True, "reason": "no points"}
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    xlo, xhi = min(xs), max(xs)
    ylo, yhi = min(ys), max(ys)
    xpad = (xhi - xlo) * 0.06 or 1.0
    ypad = (yhi - ylo) * 0.08 or 1.0
    xlo, xhi, ylo, yhi = xlo - xpad, xhi + xpad, ylo - ypad, yhi + ypad
    width, height = 680, 470
    left, right, top, bottom = 80, 30, 70, 62
    x_of = lambda v: left + (v - xlo) / (xhi - xlo) * (width - left - right)
    y_of = lambda v: top + (yhi - v) / (yhi - ylo) * (height - top - bottom)
    out = _svg_start(width, height, "Scatter plot with OLS line",
                     "Scatter of two numeric variables with an ordinary least-squares line.")
    out.append('<text x="%.1f" y="28" class="title">%s vs %s</text>'
               % (left, _svg_escape(ycol + ((" (%s)" % unit_y) if unit_y else "")), _svg_escape(xcol + ((" (%s)" % unit_x) if unit_x else ""))))
    out.append('<text x="%.1f" y="47" class="subtitle">n=%d; Pearson r=%s; %s; dashed line = OLS fit</text>'
               % (left, len(points), _nice_num(r) if r is not None else "NA",
                  _svg_escape(_fmt_p(p)) if p is not None else "p=NA"))
    for t in _nice_ticks(xlo, xhi, 6):
        x = x_of(t)
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="grid"/>' % (x, top, x, height - bottom))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="middle">%s</text>' % (x, height - bottom + 20, _nice_num(t)))
    for t in _nice_ticks(ylo, yhi, 6):
        y = y_of(t)
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="grid"/>' % (left, y, width - right, y))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end">%s</text>' % (left - 8, y + 4, _nice_num(t)))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (left, height - bottom, width - right, height - bottom))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (left, top, left, height - bottom))
    fit = _ols_line(points)
    if fit:
        a, b, _ = fit
        y1, y2 = a + b * xlo, a + b * xhi
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#D55E00" stroke-width="1.8" stroke-dasharray="6 4"/>'
                   % (x_of(xlo), y_of(y1), x_of(xhi), y_of(y2)))
    for i, (x, y) in enumerate(points):
        out.append('<circle cx="%.1f" cy="%.1f" r="3.2" fill="#0072B2" opacity="0.58"/>' % (x_of(x), y_of(y)))
    out.append('<text x="%.1f" y="%.1f" class="label" text-anchor="middle">%s</text>'
               % ((left + width - right) / 2, height - 16, _svg_escape(xcol + ((" (%s)" % unit_x) if unit_x else ""))))
    out.append('<text x="18" y="%.1f" class="label" text-anchor="middle" transform="rotate(-90 18 %.1f)">%s</text>'
               % ((top + height - bottom) / 2, (top + height - bottom) / 2, _svg_escape(ycol + ((" (%s)" % unit_y) if unit_y else ""))))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "scatter_with_ols", "n": len(points),
            "checks": {"n_points": len(points), "ols_line": fit is not None}}


def contingency_svg(path: Path, var1: str, var2: str, levels1: Sequence[str],
                    levels2: Sequence[str], table: Sequence[Sequence[int]]) -> Dict[str, Any]:
    """Grouped bar chart of counts for a categorical x categorical table."""
    if not levels1 or not levels2 or not table:
        return {"file": None, "type": "contingency_bars", "skipped": True, "reason": "empty table"}
    max_count = max(max(row) for row in table) or 1
    width, height = 680, 450
    left, right, top, bottom = 74, 30, 78, 86
    plot_w, plot_h = width - left - right, height - top - bottom
    out = _svg_start(width, height, "Categorical association",
                     "Grouped bars of cell counts for %s by %s." % (var2, var1))
    out.append('<text x="18" y="28" class="title">%s by %s</text>' % (_svg_escape(var1), _svg_escape(var2)))
    out.append('<text x="18" y="47" class="subtitle">n=%d; bars = counts; cell percentages in labels</text>'
               % sum(sum(r) for r in table))
    max_tick = max_count
    scale = plot_h / max_tick if max_tick > 0 else 1.0
    for t in _nice_ticks(0, max_count, 5):
        y = top + plot_h - t * scale
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="grid"/>'
                   % (left, y, width - right, y))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end">%s</text>'
                   % (left - 8, y + 4, _nice_num(t)))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>'
               % (left, height - bottom, width - right, height - bottom))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>'
               % (left, top, left, height - bottom))
    n1 = len(levels1)
    group_w = plot_w / max(1, n1)
    bar_w = min(46.0, group_w * 0.72 / len(levels2))
    for i, lev1 in enumerate(levels1):
        gx = left + i * group_w + (group_w - bar_w * len(levels2)) / 2.0
        for j, lev2 in enumerate(levels2):
            cnt = int(table[i][j])
            h = cnt * scale
            x = gx + j * bar_w
            y = top + plot_h - h
            color = FIG_COLORS[j % len(FIG_COLORS)]
            out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" opacity="0.88"/>'
                       % (x + 1, y, max(1.0, bar_w - 2), h, color))
            out.append('<text x="%.1f" y="%.1f" class="small" text-anchor="middle">%d</text>'
                       % (x + bar_w / 2.0, max(top + 12, y - 5), cnt))
        out.append('<text x="%.1f" y="%.1f" class="label" text-anchor="middle">%s</text>'
                   % (left + (i + 0.5) * group_w, height - bottom + 22, _svg_escape(str(lev1))))
    out.append('<text x="%.1f" y="%.1f" class="small" text-anchor="middle">%s</text>'
               % (left + plot_w / 2.0, height - 20, _svg_escape(str(var1))))
    # legend
    lx = left
    for j, lev2 in enumerate(levels2):
        out.append('<rect x="%.1f" y="%.1f" width="12" height="12" fill="%s"/>'
                   % (lx, height - 58, FIG_COLORS[j % len(FIG_COLORS)]))
        out.append('<text x="%.1f" y="%.1f" class="small">%s</text>'
                   % (lx + 16, height - 48, _svg_escape(str(lev2))))
        lx += 28 + 7 * len(str(lev2))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "contingency_bars", "n": sum(sum(r) for r in table)}


def paired_slope_svg(path: Path, col1: str, col2: str, pairs: Sequence[Tuple[float, float]],
                     unit: Optional[str]) -> Dict[str, Any]:
    if not pairs:
        return {"file": None, "type": "paired_slope", "skipped": True, "reason": "no pairs"}
    allv = [v for p in pairs for v in p]
    lo, hi = min(allv), max(allv)
    pad = (hi - lo) * 0.08 or 1.0
    ymin, ymax = lo - pad, hi + pad
    width, height = 520, 500
    left, top, bottom = 82, 74, 215
    y_of = lambda v: top + (ymax - v) / (ymax - ymin) * (height - top - bottom)
    x1, x2 = 200, 360
    out = _svg_start(width, height, "Paired observations", "Lines connect paired observations.")
    out.append('<text x="%.1f" y="28" class="title">Paired observations</text>' % 18)
    out.append('<text x="%.1f" y="47" class="subtitle">n=%d pairs; lines connect observations from the same unit</text>' % (18, len(pairs)))
    for t in _nice_ticks(ymin, ymax, 6):
        y = y_of(t)
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="grid"/>' % (left, y, width - 30, y))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end">%s</text>' % (left - 8, y + 4, _nice_num(t)))
    for (a, b) in pairs:
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#0072B2" stroke-width="1.0" opacity="0.38"/>'
                   % (x1, y_of(a), x2, y_of(b)))
    for (a, b) in pairs:
        out.append('<circle cx="%.1f" cy="%.1f" r="3.0" fill="#0072B2" opacity="0.7"/>' % (x1, y_of(a)))
        out.append('<circle cx="%.1f" cy="%.1f" r="3.0" fill="#D55E00" opacity="0.7"/>' % (x2, y_of(b)))
    out.append('<text x="%.1f" y="%.1f" class="label" text-anchor="middle">%s</text>' % (x1, height - 44, _svg_escape(col1)))
    out.append('<text x="%.1f" y="%.1f" class="label" text-anchor="middle">%s</text>' % (x2, height - 44, _svg_escape(col2)))
    out.append('<text x="18" y="%.1f" class="label" transform="rotate(-90 18 %.1f)" text-anchor="middle">%s</text>'
               % ((top + height - bottom) / 2, (top + height - bottom) / 2,
                  _svg_escape("value" + ((" (%s)" % unit) if unit else ""))))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "paired_slope", "n_pairs": len(pairs),
            "checks": {"n_lines": len(pairs)}}


def single_hist_svg(path: Path, values: Sequence[float], title: str,
                    xlabel: str, unit: Optional[str]) -> Dict[str, Any]:
    if not values:
        return {"file": None, "type": "histogram", "skipped": True, "reason": "no values"}
    lo, hi = min(values), max(values)
    if hi <= lo:
        hi = lo + 1.0
    pad = (hi - lo) * 0.05
    lo, hi = lo - pad, hi + pad
    nbins = max(6, min(20, int(round(math.sqrt(len(values))))))
    bin_w = (hi - lo) / nbins
    counts = [0] * nbins
    for v in values:
        counts[max(0, min(nbins - 1, int((v - lo) / bin_w)))] += 1
    width, height = 650, 420
    left, right, top, bottom = 72, 28, 66, 65
    bw = width - left - right
    bh = height - top - bottom
    ymax = max(counts) or 1
    out = _svg_start(width, height, title, "Histogram with common bins.")
    out.append('<text x="%.1f" y="28" class="title">%s</text>' % (left, _svg_escape(title)))
    out.append('<text x="%.1f" y="47" class="subtitle">n=%d; bins=%d; y=count</text>' % (left, len(values), nbins))
    for t in _nice_ticks(0, ymax, 5):
        y = top + bh - t / ymax * bh
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="grid"/>' % (left, y, left + bw, y))
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="end">%s</text>' % (left - 8, y + 4, _nice_num(t)))
    for bi, count in enumerate(counts):
        h = count / ymax * bh
        x = left + bi * bw / nbins
        out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#0072B2" fill-opacity="0.72" stroke="white" stroke-width="0.5"/>'
                   % (x + 0.4, top + bh - h, bw / nbins - 0.8, h))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (left, top + bh, left + bw, top + bh))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="axis"/>' % (left, top, left, top + bh))
    for frac in (0, 0.5, 1):
        x = left + frac * bw
        out.append('<text x="%.1f" y="%.1f" class="tick" text-anchor="middle">%s</text>' % (x, height - bottom + 22, _nice_num(lo + frac * (hi - lo))))
    out.append('<text x="%.1f" y="%.1f" class="label" text-anchor="middle">%s</text>'
               % (left + bw / 2, height - 15, _svg_escape(xlabel + ((" (%s)" % unit) if unit else ""))))
    _svg_end(out)
    _write_svg(path, out)
    return {"file": str(path.name), "type": "histogram", "n": len(values), "bins": nbins,
            "checks": {"n": len(values), "bins": nbins}}


# ---------------------------------------------------------------------------
# figure selection and captions
# ---------------------------------------------------------------------------

def _select_corr_columns(corr: Dict[str, Any], max_cols: int = 14) -> List[str]:
    cols = list(corr.get("columns") or [])
    if len(cols) <= max_cols:
        return cols
    matrix = corr.get("matrix", {})
    score = {}
    for c in cols:
        vals = [abs(float(matrix.get(c, {}).get(o))) for o in cols
                if o != c and matrix.get(c, {}).get(o) is not None]
        score[c] = sum(vals) / len(vals) if vals else 0.0
    cols = sorted(cols, key=lambda c: (-score.get(c, 0.0), c))[:max_cols]
    return [c for c in corr.get("columns", []) if c in cols]


def build_figures(prep: Dict[str, Any], rows_used: Sequence[Dict[str, Any]],
                  primary: Dict[str, Any], correlations: Dict[str, Any],
                  out_dir: Path) -> Tuple[List[Dict[str, Any]], Dict[str, Any], str]:
    cfg = prep["config"]
    fields = {f["name"]: f for f in prep["fields"]}
    units = {c: (f.get("unit") or None) for c, f in fields.items()}
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    figs: List[Dict[str, Any]] = []
    captions: List[str] = []
    design = cfg.get("design")
    outcome = cfg.get("outcome")
    group_col = cfg.get("group")
    method_label = primary.get("inference", {}).get("method_label") or primary.get("method") or "not available"
    alpha = cfg.get("alpha", core.ALPHA)
    n_total = len(prep["clean"]["rows"])

    def add(fig: Dict[str, Any], rel: str, title: str, caption: str, kind: str) -> None:
        if not fig or not fig.get("file"):
            return
        fig = dict(fig)
        fig["path"] = "figures/" + fig["file"]
        fig["title"] = title
        fig["kind"] = kind
        fig["caption"] = caption
        figs.append(fig)
        captions.append("**图 %d. %s**  \n%s" % (len(figs), title, caption))

    box_groups = []
    if group_col and outcome:
        box_groups = make_groups(rows_used if rows_used else prep["clean"]["rows"],
                                 outcome, group_col, cfg.get("group_order") or [])
    if design == "independent" and len(box_groups) >= 2:
        box = boxplot_svg(fig_dir / "fig1_group_comparison.svg", outcome, units.get(outcome),
                          box_groups, method_label, alpha)
        add(box, "figures/fig1_group_comparison.svg",
            "主结局按组分布（箱线 + 个体观测）",
            "%s 按 %s 分组；n=%d。箱体为第 25-75 百分位数，中线为中位数，须为 1.5×IQR；"
            "点为个体观测（确定性抖动，避免重叠）。组间推断：%s；多重比较校正：Holm。"
            % (outcome, group_col, sum(len(g["values"]) for g in box_groups), method_label),
            "group_comparison")
        hg = histograms_svg(fig_dir / "fig2_distributions.svg", box_groups, outcome, units.get(outcome))
        add(hg, "figures/fig2_distributions.svg",
            "各组分布（小倍数直方图）",
            "各组的等宽直方图，横轴与分箱跨组一致，便于比较分布位置、离散与偏态；n=%d。"
            % sum(len(g["values"]) for g in box_groups), "distribution")
        selection_reason = "分类分组 + 连续结局；箱线叠加个体点同时展示中心、离散、异常与样本量；小样本也不隐藏分布。"
    elif design == "paired":
        paired_long = cfg.get("paired_long")
        if paired_long:
            struct = paired_long
            pairs, dropped = long_pairs(rows_used if rows_used else prep["clean"]["rows"], struct)
            c1 = "%s (%s)" % (struct["outcome"], struct["levels"][0])
            c2 = "%s (%s)" % (struct["outcome"], struct["levels"][1])
            unit = units.get(struct["outcome"])
        else:
            labels = primary.get("columns") or cfg.get("paired_columns") or ["first", "second"]
            c1, c2 = labels[0], labels[1]
            pairs = []
            for r in prep["clean"]["rows"]:
                a, b = r.get(cfg["paired_columns"][0]), r.get(cfg["paired_columns"][1])
                if isinstance(a, (int, float)) and isinstance(b, (int, float)):
                    pairs.append((float(a), float(b)))
            unit = units.get(cfg["paired_columns"][0])
        fig1 = paired_slope_svg(fig_dir / "fig1_paired_slope.svg", c1, c2, pairs, unit)
        add(fig1, "figures/fig1_paired_slope.svg", "配对观测（连线）",
            "%s 与 %s 的配对观测，连线连接同一观测单位；n=%d 对。" % (c1, c2, len(pairs)), "paired")
        diffs = [a - b for a, b in pairs]
        fig2 = single_hist_svg(fig_dir / "fig2_differences.svg", diffs,
                               "Paired differences", "%s - %s" % (c1, c2), unit)
        add(fig2, "figures/fig2_differences.svg", "配对差值分布",
            "配对差值（%s - %s）的直方图；n=%d 对。" % (c1, c2, len(pairs)), "distribution")
        selection_reason = "配对设计；斜率图展示单位内变化，配对差值直方图展示差异分布；不把两列当独立组。"
    elif design == "repeated":
        repeated_long = cfg.get("repeated_long")
        if repeated_long:
            struct = repeated_long
            blocks, dropped = long_blocks(rows_used if rows_used else prep["clean"]["rows"], struct)
            levels = list(struct["levels"])
            rep_outcome = struct["outcome"]
            unit = units.get(rep_outcome)
        else:
            cols = list(cfg.get("repeated_columns") or [])
            levels = cols
            rep_outcome = outcome or "value"
            unit = units.get(rep_outcome)
            blocks = []
            for r in (rows_used if rows_used else prep["clean"]["rows"]):
                vals = [r.get(c) for c in cols]
                if all(isinstance(v, (int, float)) for v in vals):
                    blocks.append([float(v) for v in vals])
        groups = [{"label": lev, "values": [b[j] for b in blocks]} for j, lev in enumerate(levels)]
        mk = (primary.get("inference") or {}).get("method_label") or "Friedman"
        box = boxplot_svg(fig_dir / "fig1_repeated_conditions.svg", rep_outcome, unit,
                          groups, mk, alpha)
        add(box, "figures/fig1_repeated_conditions.svg", "重复测量各时点/条件分布（箱线 + 个体点）",
            "%s 在 %d 个时点/条件的配对观测；n=%d 个完整单位；推断：%s。"
            % (rep_outcome, len(levels), len(blocks), mk), "repeated_measures")
        hg = histograms_svg(fig_dir / "fig2_repeated_distributions.svg", groups, rep_outcome, unit)
        add(hg, "figures/fig2_repeated_distributions.svg", "重复测量各时点分布（小倍数直方图）",
            "各时点/条件的等宽直方图；n=%d 个完整单位。" % len(blocks), "distribution")
        selection_reason = "重复测量设计；箱线 + 个体点与分面直方图展示各时点分布，配对结构用于 Friedman 检验，不把时点当独立组。"
    elif design == "regression":
        outcome = cfg.get("outcome")
        preds = cfg.get("predictors") or []
        if outcome and preds:
            xcol = preds[0]
            pts = []
            for r in prep["clean"]["rows"]:
                x, y = r.get(xcol), r.get(outcome)
                if isinstance(x, (int, float)) and isinstance(y, (int, float)):
                    pts.append((float(x), float(y)))
            pr = core.pearson_corr([p[0] for p in pts], [p[1] for p in pts], alpha)
            fig2 = scatter_svg(fig_dir / "fig2_regression_scatter.svg", xcol, outcome, pts,
                               units.get(xcol), units.get(outcome), pr.get("r"), pr.get("p"))
            add(fig2, "figures/fig2_regression_scatter.svg", "回归：结局与首个预测变量（散点 + OLS 线）",
                "%s 与 %s 的散点（n=%d）；R²=%s；虚线为 OLS 拟合。用于检查线性与离群，回归系数 CI 见第 5 节。"
                % (outcome, xcol, len(pts), _fmt_num(primary.get("r_squared"), 3)), "scatter")
        selection_reason = "回归设计；结局对预测变量的散点图 + OLS 线用于检查线性关系与离群点；残差/BP/VIF 数值见第 4/5 节。"
    elif design == "association":
        top = primary.get("association") or {}
        tab = top.get("contingency_table")
        l1, l2 = top.get("levels1"), top.get("levels2")
        if tab and l1 and l2:
            fig = contingency_svg(fig_dir / "fig1_association_counts.svg",
                                  str(top.get("var1")), str(top.get("var2")), l1, l2, tab)
            add(fig, "figures/fig1_association_counts.svg",
                "分类变量关联（分组计数柱）",
                "%s × %s 的单元格计数；n=%d。柱高为计数，柱上数字为计数；关联强度见 Cramér's V / OR / RR。"
                % (top.get("var1"), top.get("var2"), sum(sum(r) for r in tab)), "contingency_bars")
        selection_reason = "分类×分类数据用分组计数柱展示列联表，不用饼图或 3D 图；效应量用 Cramér's V 与 OR/RR。"
    else:
        # descriptive / correlation: show the primary outcome distribution
        if outcome:
            vals = _num_values(prep["clean"]["rows"], outcome)
            fig1 = single_hist_svg(fig_dir / "fig1_primary_distribution.svg", vals,
                                   "Primary outcome distribution", outcome, units.get(outcome))
            add(fig1, "figures/fig1_primary_distribution.svg", "主结局分布",
                "%s 的直方图（n=%d）；用于检查中心、离散、偏态与多峰。" % (outcome, len(vals)), "distribution")
        # scatter if there is a clear numeric pair
        pairs = correlations.get("pairs") or []
        if pairs:
            top = pairs[0]
            xcol, ycol = top["x"], top["y"]
            pts = []
            for r in prep["clean"]["rows"]:
                x, y = r.get(xcol), r.get(ycol)
                if isinstance(x, (int, float)) and isinstance(y, (int, float)):
                    pts.append((float(x), float(y)))
            fig2 = scatter_svg(fig_dir / "fig2_scatter.svg", xcol, ycol, pts,
                               units.get(xcol), units.get(ycol), top.get("pearson_r"),
                               top.get("pearson_p"))
            add(fig2, "figures/fig2_scatter.svg", "两变量关系（散点 + OLS 线）",
                "%s 与 %s 的散点图（n=%d）；Pearson r=%s，%s。虚线为普通最小二乘拟合，仅作描述，不构成因果解释。"
                % (xcol, ycol, len(pts), _fmt_num(top.get("pearson_r"), 3), _fmt_p(top.get("pearson_p"))),
                "scatter")
        selection_reason = "无分组时用分布图与散点图展示单变量与双变量结构；不把无序类别画成折线。"

    # correlation heatmap when at least 3 numeric variables are available
    corr_cols = _select_corr_columns(correlations)
    if len(corr_cols) >= 3:
        hm = heatmap_svg(fig_dir / "fig3_correlation_heatmap.svg", corr_cols, correlations.get("matrix", {}))
        add(hm, "figures/fig3_correlation_heatmap.svg", "数值变量相关矩阵",
            "Pearson 相关矩阵（按可用对计算；n 见 analysis/correlations.json）；色标固定为 [-1, 1]，蓝色为负相关、红色为正相关。探索性分析，p 值未做多重校正。",
            "correlation_heatmap")

    selection = {
        "structure": ("categorical x continuous" if design == "independent" else
                      "paired continuous" if design == "paired" else
                      "repeated measures" if design == "repeated" else
                      "continuous outcome x predictors" if design == "regression" else
                      "categorical x categorical" if design == "association" else
                      "continuous / bivariate"),
        "primary_figure": figs[0]["path"] if figs else None,
        "recommended": [f["type"] for f in figs],
        "reason": selection_reason if figs else "no suitable numeric data for a figure",
        "alternatives": ["strip/dot plot with median", "violin plus points", "estimation plot with 95% CI"],
        "avoided": ["mean-only bar chart", "pie chart", "3D chart", "dual y-axis", "rainbow colormap"],
        "small_n_rule": "All group figures overlay individual observations; n<10 does not rely on mean bars alone.",
        "figures": [{"path": f["path"], "type": f["type"], "n": f.get("n")} for f in figs],
    }
    captions_text = "# 图注\n\n" + "\n\n".join(captions) + "\n\n" + \
        "说明：所有图均由运行时数据生成；误差/区间定义（若出现）以图注为准。\n"
    (fig_dir / "captions.md").write_text(captions_text, encoding="utf-8")
    core.write_json(fig_dir / "chart_selection.json", selection)
    return figs, selection, captions_text


# ---------------------------------------------------------------------------
# report generation
# ---------------------------------------------------------------------------

def _md_table(headers: Sequence[str], rows: Sequence[Sequence[Any]]) -> str:
    out = ["| " + " | ".join(str(h) for h in headers) + " |",
           "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def _effect_label(name: Optional[str]) -> str:
    return {
        "hedges_g": "Hedges' g",
        "rank_biserial": "rank-biserial correlation",
        "eta_squared": "eta squared",
        "epsilon_squared": "epsilon squared",
        "cohens_dz": "Cohen's d_z",
        "matched_pairs_rank_biserial": "matched-pairs rank-biserial correlation",
        "kendall_w": "Kendall's W",
        "r_squared": "R squared",
        "pearson_r": "Pearson r",
        "odds_ratio": "odds ratio",
        "risk_ratio": "risk ratio",
    }.get(name or "", name or "NA")


def _primary_effect_sentence(primary: Dict[str, Any]) -> str:
    eff = primary.get("effect_sizes", {}) or {}
    val = eff.get("value")
    name = eff.get("primary_effect")
    ci = eff.get("ci95")
    if val is None:
        return "效应量不可估计（%s）。" % (eff.get("method") or primary.get("method_reason") or "method not available")
    if ci and len(ci) >= 2 and ci[0] is not None and ci[1] is not None:
        return "%s = %s，95%% CI %s。" % (_effect_label(name), _fmt_num(val, 3), _fmt_ci(ci, 3))
    return "%s = %s（该效应量未给出 95%% CI；见对应系数/区间字段）。" % (_effect_label(name), _fmt_num(val, 3))


def _primary_conclusion(primary: Dict[str, Any], alpha: float) -> str:
    if primary.get("mode") == "correlation":
        c = primary.get("correlation") or {}
        if c:
            return ("探索性相关分析：%s 与 %s 的 Pearson r = %s（95%% CI %s，%s），Spearman ρ = %s（%s）。"
                    "相关不等于因果；未做多重比较校正，不能作为确证性结论。"
                    % (c.get("x"), c.get("y"), _fmt_num(c.get("pearson_r"), 3),
                       _fmt_ci(c.get("pearson_ci95")), _fmt_p(c.get("pearson_p")),
                       _fmt_num(c.get("spearman_rho"), 3), _fmt_p(c.get("spearman_p"))))
        return "未找到可用的数值变量对进行相关分析。"
    if primary.get("mode") == "descriptive":
        return "主分析设计为描述性分析；没有可用的分组或配对结构，不进行组间推断，也不把描述性差异写成统计显著。"
    if primary.get("mode") == "association":
        inf = primary.get("inference", {}) or {}
        eff = primary.get("effect_sizes", {}) or {}
        if not inf.get("available"):
            return "无法检验：%s。" % (primary.get("method_reason") or inf.get("reason") or "insufficient data")
        return ("分类变量关联（n=%s）：%s，%s；OR = %s（95%% CI %s），RR = %s（95%% CI %s）；"
                "Cramér's V = %s。关联不等于因果，稀疏单元格/小样本时需人工复核。"
                % (primary.get("n_used"), primary.get("method"), _fmt_p(inf.get("p")),
                   _fmt_num(eff.get("value"), 3), _fmt_ci(eff.get("ci95")),
                   _fmt_num(eff.get("risk_ratio"), 3), _fmt_ci(eff.get("risk_ratio_ci95")),
                   _fmt_num(eff.get("cramers_v"), 3)))
    if primary.get("mode") == "regression":
        inf = primary.get("inference", {}) or {}
        if not inf.get("available"):
            return "无法检验：%s。" % (primary.get("method_reason") or inf.get("reason") or "insufficient data")
        return ("回归分析（n=%s）：R² = %s（调整 R² = %s），总体 F 检验 %s；%s"
                "R² 描述预测变量能解释的结局变异比例，不等于因果效应；系数 CI 与 VIF/残差检查见第 5 节。"
                % (primary.get("n_used"), _fmt_num(primary.get("r_squared"), 3),
                   _fmt_num(primary.get("adj_r_squared"), 3), _fmt_p(primary.get("f_p")),
                   _primary_effect_sentence(primary)))
    inf = primary.get("inference", {}) or {}
    if not inf.get("available"):
        return "无法检验：%s。" % (primary.get("method_reason") or inf.get("reason") or "insufficient data")
    p = inf.get("p")
    if p is None:
        return "推断检验未给出可用 p 值；请查看 assumption 与 method 字段。"
    if p < alpha:
        s = ("在 alpha = %.3g 的双侧检验下，%s，组间差异有统计学意义；%s"
             "这是统计证据，不是因果证明。实际意义还需结合效应量、单位与领域阈值判断。"
             % (alpha, _fmt_p(p), _primary_effect_sentence(primary)))
    else:
        s = ("在 alpha = %.3g 的双侧检验下，%s，证据不足以拒绝组间无差异的原假设；"
             "%s不能把“未达显著”解读为“证明没有差异”，尤其在小样本时。"
             % (alpha, _fmt_p(p), _primary_effect_sentence(primary)))
    if primary.get("mode") == "paired":
        s = s.replace("组间差异", "配对差值")
    if primary.get("mode") == "repeated":
        s = s.replace("组间差异", "重复测量条件间差异")
    return s


def _field_table(result: Dict[str, Any]) -> str:
    rows = []
    for f in result.get("fields", []):
        rows.append([
            f.get("name"), f.get("role"), f.get("analysis_type"),
            f.get("unit") or "not supplied",
            f.get("n_missing"), core.fmt_num(f.get("missing_rate") * 100 if f.get("missing_rate") is not None else None, 1) + "%" if f.get("missing_rate") is not None else "NA",
            f.get("n_unique"),
            f.get("sqlite_declared_type") or f.get("declared_type") or "",
            f.get("description") or "",
        ])
    return _md_table(["字段", "角色", "分析类型", "单位", "缺失 n", "缺失率", "唯一值", "声明类型（SQLite/字典）", "说明"], rows)


def _descriptive_rows(result: Dict[str, Any]) -> List[List[Any]]:
    rows = []
    d = (result.get("descriptive") or {}).get("overall") or {}
    for c, st in d.items():
        rows.append([
            c, st.get("n"), _fmt_num(st.get("mean")), _fmt_num(st.get("sd")),
            _fmt_num(st.get("median")), _fmt_num(st.get("q1")), _fmt_num(st.get("q3")),
            _fmt_num(st.get("min")), _fmt_num(st.get("max")),
            _fmt_num(st.get("skewness")), _fmt_num(st.get("kurtosis_excess")),
            _fmt_ci(st.get("mean_ci95")),
        ])
    return rows


def _group_descriptive_rows(result: Dict[str, Any]) -> List[List[Any]]:
    rows = []
    p = result.get("descriptive", {}).get("by_group", {})
    outcome = result.get("primary_question", {}).get("outcome")
    if outcome and outcome in p:
        for g, st in p[outcome].get("groups", {}).items():
            rows.append([g, st.get("n"), _fmt_num(st.get("mean")), _fmt_num(st.get("sd")),
                         _fmt_num(st.get("median")), _fmt_num(st.get("q1")), _fmt_num(st.get("q3")),
                         _fmt_num(st.get("min")), _fmt_num(st.get("max")),
                         _fmt_ci(st.get("mean_ci95"))])
    return rows


def _pairwise_rows(result: Dict[str, Any]) -> List[List[Any]]:
    rows = []
    p = result.get("primary_analysis", {}) or {}
    for r in p.get("pairwise", []):
        if not r.get("available", True):
            rows.append([r.get("group1"), r.get("group2"), r.get("n1"), r.get("n2"),
                         r.get("method"), "NA", "NA", "NA", "NA", "NA"])
            continue
        if "diff" in r and r.get("diff") is not None:
            rows.append([r.get("group1"), r.get("group2"), r.get("n1"), r.get("n2"),
                         r.get("method"), _fmt_num(r.get("diff")), _fmt_ci(r.get("ci95")),
                         _fmt_p_frac(r.get("p")), _fmt_p_frac(r.get("p_holm")),
                         _fmt_num(r.get("hedges_g")) + " " + _fmt_ci(r.get("hedges_g_ci95"))])
        elif r.get("n_pairs") is not None and "matched_pairs_rank_biserial" in r:
            rows.append([r.get("group1"), r.get("group2"), r.get("n_pairs"), r.get("n_pairs"),
                         r.get("method") or "paired Wilcoxon", "paired", _fmt_ci(r.get("rank_biserial_ci95")),
                         _fmt_p_frac(r.get("p")), _fmt_p_frac(r.get("p_holm")),
                         _fmt_num(r.get("matched_pairs_rank_biserial")) + " " + _fmt_ci(r.get("rank_biserial_ci95"))])
        else:
            rows.append([r.get("group1"), r.get("group2"), r.get("n1"), r.get("n2"),
                         r.get("method") or "Dunn", _fmt_num(r.get("mean_rank_diff")),
                         "effect " + _fmt_num(r.get("rank_biserial")) + " " + _fmt_ci(r.get("rank_biserial_ci95")),
                         _fmt_p_frac(r.get("p")), _fmt_p_frac(r.get("p_holm")),
                         _fmt_num(r.get("rank_biserial")) + " " + _fmt_ci(r.get("rank_biserial_ci95"))])
    return rows


def build_report(result: Dict[str, Any]) -> str:
    pq = result.get("primary_question", {}) or {}
    cfg = result.get("analysis", {}) or {}
    cleaning = result.get("cleaning", {}) or {}
    primary = result.get("primary_analysis", {}) or {}
    inf = primary.get("inference", {}) or {}
    ass = primary.get("assumptions", {}) or {}
    alpha = cfg.get("alpha", core.ALPHA)
    lines: List[str] = []
    lines.append("# 统计分析报告：%s" % result.get("case_id"))
    lines.append("")
    lines.append("> 本报告由运行时脚本从输入数据自动生成；数字均来自 `result.json` 及其引用的中间产物。"
                 "本报告只做统计分析与结果解读，不做实验设计、样本量估算或论文写作。")
    lines.append("")
    lines.append("## 摘要")
    lines.append("")
    data = result.get("data", {}) or {}
    ss = result.get("sample_size", {}) or {}
    primary_n = ss.get("primary_n")
    if primary_n is None:
        primary_n = primary.get("n_used", primary.get("n_pairs", primary.get("n_blocks")))
    lines.append("- 数据表：`%s`%s；输入 %d 行；清洗后（去重后）%d 行；主分析纳入 n=%s。" % (
        data.get("table"), ("（%s）" % data.get("source_name")) if data.get("source_name") else "",
        data.get("rows_input", 0), data.get("rows_cleaned", data.get("rows_analyzed", 0)),
        primary_n if primary_n is not None else "NA"))
    lines.append("- 去重删除 %d 行；缺失单元格 %d 个（按缺失标记/数值哨兵/低于检出限/无法解析分别归类，可用个案分析，不插补）；异常值标记 %d 个（%s）。" % (
        cleaning.get("duplicates_removed", 0), cleaning.get("missing_total", 0),
        cleaning.get("primary_outlier_count", 0), cleaning.get("outlier_policy", "flag")))
    if pq.get("design") == "independent" and pq.get("outcome") and pq.get("group"):
        lines.append("- 主问题：`%s` 在 `%s` 分组间的差异（设计：independent；n=%d；k=%d）。" % (
            pq.get("outcome"), pq.get("group") or "NA", primary.get("n_used", 0), primary.get("k", 0)))
    elif pq.get("design") == "paired":
        labels = primary.get("columns") or cfg.get("paired_columns") or ["first", "second"]
        lines.append("- 主问题：`%s` 与 `%s` 的配对比较（设计：paired；n=%d 对）。" % (
            labels[0], labels[1], primary.get("n_pairs", 0)))
    elif pq.get("design") == "repeated":
        lines.append("- 主问题：%s 的重复测量比较（设计：repeated；n=%d 个完整观测单位；k=%d 个时点）。" % (
            "、".join("`%s`" % x for x in (primary.get("levels") or cfg.get("repeated_columns") or [])),
            primary.get("n_blocks", 0), len(primary.get("levels") or cfg.get("repeated_columns") or [])))
    elif pq.get("design") == "regression":
        lines.append("- 主问题：`%s` 对 %s 的线性回归（设计：regression；n=%d）。" % (
            pq.get("outcome"), "、".join("`%s`" % x for x in (cfg.get("predictors") or [])),
            primary.get("n_used", 0)))
    elif pq.get("design") == "association":
        lines.append("- 主分析：association 设计（n=%s）。" % primary.get("n_used"))
    elif pq.get("design") in ("correlation", "descriptive"):
        lines.append("- 主分析：%s 设计（n=%d）。" % (pq.get("design"), data.get("rows_analyzed", 0)))
    if inf.get("available"):
        lines.append("- 主要方法：%s；检验统计量 %s，自由度 %s，%s。" % (
            inf.get("method_label") or inf.get("method"), _fmt_num(inf.get("statistic"), 4),
            str(inf.get("df", inf.get("df1", "NA"))), _fmt_p(inf.get("p"))))
    else:
        lines.append("- 主要方法：%s；无法检验/未进行推断：%s。" % (
            primary.get("method") or "descriptive_only",
            primary.get("method_reason") or inf.get("reason") or "see result.json"))
    lines.append("- 主要结论：%s" % _primary_conclusion(primary, alpha))
    lines.append("- 状态：`%s`。不确定性见第 8 节与 `result.json.uncertainty`。"
                 % (result.get("status"),))
    lines.append("")

    lines.append("## 1. 输入、字段与口径")
    lines.append("")
    lines.append("- 数据来源：`%s`" % data.get("source_name"))
    if data.get("table"):
        lines.append("- 数据表：`%s`" % data.get("table"))
    lines.append("- 输入行数：%d；清洗后（去重后）行数：%d；主分析纳入 n=%s；字段数：%d。" % (
        data.get("rows_input", 0), data.get("rows_cleaned", data.get("rows_analyzed", 0)),
        primary_n if primary_n is not None else "NA", len(result.get("fields", []))))
    if data.get("sqlite"):
        lines.append("- 数据库：SQLite；表 `%s`；声明类型与结构见 `data/database_schema.json`。" % data.get("table"))
    lines.append("")
    lines.append("字段口径与单位如下。单位只取数据字典、`case.json` 或列名括号中的明确信息；未提供时写 `not supplied`，不编造。")
    lines.append("")
    lines.append(_field_table(result))
    lines.append("")
    missing_units = [f["name"] for f in result.get("fields", [])
                     if f.get("analysis_type") == "numeric" and not f.get("unit")]
    if missing_units:
        lines.append("未提供单位的数值字段：%s。涉及这些字段的结论只能按原列名与数值口径解释。" % "、".join("`%s`" % x for x in missing_units))
        lines.append("")
    lines.append("统计口径：连续变量的均值、标准差使用样本定义（分母 n-1）；分位数使用线性插值的 type-7 定义；"
                 "偏度使用调整的 Fisher-Pearson 样本偏度；峰度报告为超额峰度（正态为 0，n<4 不计算）。"
                 "默认采用可用个案分析（complete-case per analysis），不对缺失做插补。")
    lines.append("")

    lines.append("## 2. 数据清洗与质量")
    lines.append("")
    miss = cleaning.get("missing", {}) or {}
    miss_rows = []
    for c, m in miss.items():
        if m.get("input_missing_count", 0) or m.get("analysis_missing_count", 0):
            miss_rows.append([c, m.get("input_missing_count"), m.get("input_missing_rate_pct"),
                              m.get("analysis_missing_count"), m.get("analysis_missing_rate_pct")])
    lines.append("- 原始输入 %d 行；删除重复 %d 行；分析 %d 行。去重规则：%s。" % (
        cleaning.get("rows_input", 0), cleaning.get("duplicates_removed", 0),
        cleaning.get("rows_analyzed", 0), cleaning.get("duplicate_policy", "drop_exact")))
    lines.append("- 缺失：整表缺失单元格 %d 个；分析表中的缺失单元格 %d 个。缺失列明细：%s。" % (
        cleaning.get("missing_total", 0), cleaning.get("analysis_missing_total", 0),
        "见下表" if miss_rows else "无"))
    if miss_rows:
        lines.append("")
        lines.append(_md_table(["字段", "输入缺失 n", "输入缺失率", "分析表缺失 n", "分析表缺失率"], miss_rows))
    mr = cleaning.get("missing_reasons") or {}
    cat_rows = []
    for c, cats in mr.items():
        if any(v for v in cats.values()):
            cat_rows.append([c, cats.get("missing_token", 0), cats.get("numeric_sentinel", 0),
                             cats.get("below_detection_limit", 0), cats.get("invalid_text", 0)])
    if cat_rows:
        lines.append("")
        lines.append(_md_table(["字段", "缺失标记 token", "数值哨兵", "低于检出限", "无法解析文本"], cat_rows))
        lines.append("")
        lines.append("- 归类规则：`NA`/`NaN`/`nd`/`N.D.`/`--`/空串/`未检出`/`未测量` 记为缺失标记；"
                     "`-999`/`-9999`/`9999` 记为数值哨兵；`<LOD`/`<0.01` 记为低于检出限；"
                     "无法解析为数值的文本单列。以上均不参与计算，**不会当 0 或数值**。")
    lines.append("")
    lines.append("- 重复记录：%d 组；保留策略 `%s`；被删行的原始行号见 `cleaning/duplicate_groups.csv`。" % (
        len(cleaning.get("duplicate_groups", [])), cleaning.get("duplicate_policy", "drop_exact")))
    if cleaning.get("key_conflicts"):
        lines.append("- 主键冲突：%d 组；这些行保留，但不同字段值必须人工核对，详见 `cleaning/key_conflicts.json`。"
                     % len(cleaning.get("key_conflicts", [])))
    if cleaning.get("invalid_counts"):
        inv = {k: v for k, v in cleaning["invalid_counts"].items() if v}
        if inv:
            lines.append("- 无法解析为数值的单元格（计为缺失并记录）：%s。" % json.dumps(inv, ensure_ascii=False))
    if cleaning.get("outlier_basis") == "paired_differences":
        outlier_basis = "配对差值"
    else:
        outlier_basis = "主分析结局 `%s` 在分组内" % pq.get("outcome")
    lines.append("- 异常值：策略 `%s`；%s 用 Tukey 1.5×IQR 与 modified z（|z|>3.5）标记，共 %d 个；"
                 "所有数值字段的分布诊断见 `cleaning/cleaning_report.json`。" % (
                     cleaning.get("outlier_policy", "flag"), outlier_basis,
                     cleaning.get("primary_outlier_count", 0)))
    if cleaning.get("high_missing_columns"):
        lines.append("- 高缺失字段（>50%%）：%s；这些字段的报告值需谨慎使用，推断不自动填补。"
                     % "、".join("`%s`" % x for x in cleaning["high_missing_columns"]))
    lines.append("- 主键/标识列：`%s`；若无显式 ID，则按数据行顺序追踪，原始行号保存在 `cleaning/row_map.csv`。" %
                 (cleaning.get("primary_key") or "未识别"))
    lines.append("")

    lines.append("## 3. 描述统计")
    lines.append("")
    lines.append("### 3.1 数值变量总体描述")
    lines.append("")
    lines.append(_md_table(["字段", "n", "均值", "SD", "中位数", "Q1", "Q3", "最小值", "最大值",
                            "偏度", "超额峰度", "均值 95% CI"], _descriptive_rows(result)))
    lines.append("")
    if pq.get("outcome") and pq.get("group"):
        lines.append("### 3.2 主结局按组描述（%s 按 %s）" % (pq.get("outcome"), pq.get("group")))
        lines.append("")
        lines.append(_md_table(["组", "n", "均值", "SD", "中位数", "Q1", "Q3", "最小值", "最大值", "均值 95% CI"],
                               _group_descriptive_rows(result)))
        lines.append("")
    elif pq.get("design") == "paired":
        labels = primary.get("columns") or cfg.get("paired_columns") or ["first", "second"]
        c1, c2 = labels[0], labels[1]
        pd = primary.get("descriptive") or {}
        rows = []
        for nm, key in ((c1, "first"), (c2, "second"), ("%s - %s" % (c1, c2), "differences")):
            st = pd.get(key) or {}
            rows.append([nm, st.get("n"), _fmt_num(st.get("mean")), _fmt_num(st.get("sd")),
                         _fmt_num(st.get("median")), _fmt_num(st.get("q1")), _fmt_num(st.get("q3")),
                         _fmt_num(st.get("min")), _fmt_num(st.get("max")), _fmt_ci(st.get("mean_ci95"))])
        lines.append("### 3.2 配对测量与差值")
        lines.append("")
        lines.append(_md_table(["量", "n", "均值", "SD", "中位数", "Q1", "Q3", "最小值", "最大值", "均值 95% CI"], rows))
        lines.append("")
    elif pq.get("design") == "repeated":
        pd = primary.get("descriptive") or {}
        rows = []
        for lev, st in pd.items():
            rows.append([lev, st.get("n"), _fmt_num(st.get("mean")), _fmt_num(st.get("sd")),
                         _fmt_num(st.get("median")), _fmt_num(st.get("q1")), _fmt_num(st.get("q3")),
                         _fmt_num(st.get("min")), _fmt_num(st.get("max")), _fmt_ci(st.get("mean_ci95"))])
        lines.append("### 3.2 重复测量各时点描述")
        lines.append("")
        lines.append(_md_table(["时点/条件", "n", "均值", "SD", "中位数", "Q1", "Q3", "最小值", "最大值", "均值 95% CI"], rows))
        lines.append("")
    if result.get("descriptive", {}).get("categorical"):
        lines.append("### 3.3 分类字段")
        lines.append("")
        for c, d in result["descriptive"]["categorical"].items():
            lines.append("- `%s`：n=%d，水平数=%d，计数=%s。" % (
                c, d.get("n", 0), d.get("n_levels", 0), json.dumps(d.get("counts", {}), ensure_ascii=False)))
        lines.append("")
    lines.append("分布形态的偏度/峰度只作描述；小样本或强偏态时，不应只看均值与 SD，应同时看中位数、IQR 与个体点。")
    lines.append("")

    lines.append("## 4. 统计假设检验")
    lines.append("")
    if pq.get("design") == "independent" and ass.get("normality"):
        rows = []
        for n in ass.get("normality", []):
            rows.append([n.get("group"), n.get("n"), n.get("test"), _fmt_num(n.get("statistic"), 4),
                         _fmt_p_frac(n.get("p")),
                         "未拒绝正态" if n.get("p") is not None and n.get("p") >= alpha else
                         ("拒绝正态" if n.get("p") is not None else n.get("reason") or "不可评估")])
        lines.append("### 4.1 分组正态性")
        lines.append("")
        lines.append(_md_table(["组", "n", "检验", "统计量", "p", "判断（alpha=%.3g）" % alpha], rows))
        lines.append("")
        lev = ass.get("levene", {}) or {}
        lines.append("- 方差齐性：Levene（中位数中心化）统计量 %s，df=(%s, %s)，%s；判断：%s。" % (
            _fmt_num(lev.get("statistic"), 4), lev.get("df1"), lev.get("df2"),
            _fmt_p(lev.get("p")),
            "方差齐" if ass.get("equal_variance") else ("方差不齐" if lev.get("available") else "无法评估")))
        lines.append("- 正态性汇总：%s；使用 %s。" % (
            "各组均未拒绝正态" if ass.get("all_groups_normal") else
            ("至少一组拒绝正态或无法确认" if ass.get("normality_assessable") else "不可评估"),
            "Shapiro-Wilk" if all(n.get("test") == "shapiro_wilk" for n in ass.get("normality", []))
            else "Shapiro-Wilk（SciPy 不可用时退化为 D'Agostino-Pearson K²）"))
    elif pq.get("design") == "paired" and ass.get("normality_of_differences"):
        nd = ass.get("normality_of_differences", {}) or {}
        lines.append("- 配对差值的正态性：%s，统计量 %s，%s；判断：%s。" % (
            nd.get("method"), _fmt_num(nd.get("statistic"), 4), _fmt_p(nd.get("p")),
            "未拒绝正态" if ass.get("all_differences_normal") else "拒绝正态或不可评估"))
        lines.append("- 配对设计不需要做组间方差齐性检验；方差齐性在此设计下不适用。")
    elif pq.get("design") == "repeated":
        lines.append("- 重复测量设计：%s" % (ass.get("note") or "Friedman rank test"))
        lines.append("- 每个观测单位在 k=%s 个时点/条件重复测量；时点不被当作独立组，参数重复测量 ANOVA 的正态/球形假设未被强制。" % ass.get("k_conditions"))
    elif pq.get("design") == "regression":
        rn = ass.get("residual_normality") or {}
        bp = ass.get("heteroscedasticity_bp") or {}
        lines.append("- 回归假设检查：线性性通过散点/二次项检查；残差正态性 %s（p=%s）；Breusch-Pagan 异方差检验 p=%s；VIF=%s。" % (
            rn.get("test") or "NA", _fmt_p_frac(rn.get("p")), _fmt_p_frac(bp.get("p")),
            json.dumps(ass.get("vif") or {}, ensure_ascii=False)))
        lines.append("- 共线性规则：VIF>10 提示严重共线性，VIF>5 需复核。回归是关联模型，不写成因果。")
    else:
        lines.append("当前设计为 `%s`，不涉及独立组或配对组的组间检验假设；相关性/描述性结果在第 5 节报告。" % pq.get("design"))
    for note in ass.get("notes", []):
        lines.append("- 备注：%s" % note)
    lines.append("")

    lines.append("## 5. 推断统计与效应量")
    lines.append("")
    if pq.get("design") == "independent":
        lines.append("- 方法选择：%s" % (primary.get("method_reason") or "见 result.json"))
        lines.append("- 总体检验：`%s`；统计量 %s；自由度 %s；%s；alpha=%.3g；双侧。" % (
            inf.get("method_label") or inf.get("method"), _fmt_num(inf.get("statistic"), 4),
            str(inf.get("df", inf.get("df1", "NA"))) +
            ((", %.2f" % inf.get("df2")) if inf.get("df2") is not None else ""),
            _fmt_p(inf.get("p")), alpha))
        lines.append("- 效应量：%s" % _primary_effect_sentence(primary))
        lines.append("- 区间含义：95% CI 是估计量在重复抽样下的区间，不是个体观测的取值范围；"
                     "均值差的 CI 与检验使用同一设计/同一分布假设。")
        lines.append("")
        if primary.get("pairwise"):
            lines.append("### 5.1 成对比较（Holm 校正）")
            lines.append("")
            lines.append(_md_table(["组 1", "组 2", "n1", "n2", "方法", "差值/秩差",
                                    "95% CI", "p", "p(Holm)", "效应量（CI）"], _pairwise_rows(result)))
            lines.append("")
        lines.append("多重比较：多组时对成对比较的 p 值做 Holm step-down 校正；总体检验与成对比较属于同一分析族。"
                     "未列出的比较与相关性/其他结局检验为探索性，不应当作预先设定的确证结论。")
    elif pq.get("design") == "paired":
        lines.append("- 方法选择：%s" % (primary.get("method_reason") or "见 result.json"))
        lines.append("- 配对检验：`%s`；统计量 %s；自由度/配对数 %s；%s；alpha=%.3g。" % (
            inf.get("method_label") or inf.get("method"), _fmt_num(inf.get("statistic"), 4),
            str(inf.get("df", inf.get("n_pairs", "NA"))), _fmt_p(inf.get("p")), alpha))
        lines.append("- 效应量：%s" % _primary_effect_sentence(primary))
        lines.append("- 均值差 95%% CI：%s；注意这是配对差值的均值区间，不是个体前后范围。" %
                     _fmt_ci((primary.get("confidence_intervals") or {}).get("mean_difference")))
    elif pq.get("design") == "repeated":
        lines.append("- 方法选择：%s" % (primary.get("method_reason") or "见 result.json"))
        lines.append("- 总体检验：`%s`；统计量 %s；自由度 %s；%s；alpha=%.3g。" % (
            inf.get("method_label") or inf.get("method"), _fmt_num(inf.get("statistic"), 4),
            str(inf.get("df", "NA")), _fmt_p(inf.get("p")), alpha))
        lines.append("- 效应量：%s" % _primary_effect_sentence(primary))
        lines.append("- 设计说明：同一观测单位的重复测量按块内秩次分析（Friedman），未把时点当作独立组。")
        if primary.get("pairwise"):
            lines.append("")
            lines.append("### 5.1 成对比较（配对 Wilcoxon + Holm 校正）")
            lines.append("")
            lines.append(_md_table(["条件 1", "条件 2", "n 对", "方法", "差值/秩差",
                                    "95% CI", "p", "p(Holm)", "效应量（CI）"], _pairwise_rows(result)))
            lines.append("")
        lines.append("多重比较：重复测量总体检验后的成对比较使用 Holm step-down 校正，同时报告原始 p 与 p(Holm)。")
    elif pq.get("design") == "regression":
        lines.append("- 方法选择：%s" % (primary.get("method_reason") or "见 result.json"))
        lines.append("- 回归总体检验：F(%s, %s) = %s，%s；R² = %s，调整 R² = %s；n = %s；残差 SD = %s。" % (
            primary.get("inference", {}).get("df1"), primary.get("inference", {}).get("df2"),
            _fmt_num(primary.get("f_statistic"), 4), _fmt_p(primary.get("f_p")),
            _fmt_num(primary.get("r_squared"), 4), _fmt_num(primary.get("adj_r_squared"), 4),
            primary.get("n_used"), _fmt_num(primary.get("residual_sd"), 4)))
        lines.append("- 效应量：%s" % _primary_effect_sentence(primary))
        coefs = ((primary.get("coefficients") or {}).get("terms") or [])
        intercept = (primary.get("coefficients") or {}).get("intercept") or {}
        rows = []
        if intercept:
            rows.append([intercept.get("name", "(Intercept)"), _fmt_num(intercept.get("coef"), 4),
                         _fmt_num(intercept.get("se"), 4), _fmt_num(intercept.get("t"), 3),
                         _fmt_p_frac(intercept.get("p")), _fmt_ci(intercept.get("ci95"))])
        for t in coefs:
            rows.append([t.get("name"), _fmt_num(t.get("coef"), 4), _fmt_num(t.get("se"), 4),
                         _fmt_num(t.get("t"), 3), _fmt_p_frac(t.get("p")), _fmt_ci(t.get("ci95"))])
        lines.append("")
        lines.append("### 5.1 回归系数")
        lines.append("")
        lines.append(_md_table(["项", "系数", "SE", "t", "p", "95% CI"], rows))
        lines.append("")
        lines.append("- 假设检查：残差正态性 %s（p=%s）；Breusch-Pagan p=%s；VIF=%s。线性性看散点/二次项与残差图。" % (
            (primary.get("assumptions") or {}).get("residual_normality", {}).get("test") or "NA",
            _fmt_p_frac((primary.get("assumptions") or {}).get("residual_normality", {}).get("p")),
            _fmt_p_frac((primary.get("assumptions") or {}).get("heteroscedasticity_bp", {}).get("p")),
            json.dumps((primary.get("assumptions") or {}).get("vif") or {}, ensure_ascii=False)))
        lines.append("- 回归是关联模型；系数方向与 CI 不等于因果效应。")
    else:
        lines.append("- 当前主分析为 `%s`；不做组间均值检验。以下给出相关/描述性证据，避免把探索性相关写成因果或确证结论。" % pq.get("design"))
        pairs = (result.get("correlations") or {}).get("pairs", [])
        if pairs:
            rows = []
            for r in pairs[:12]:
                lin = r.get("linearity") or {}
                rows.append([r.get("x"), r.get("y"), r.get("n"), _fmt_num(r.get("pearson_r"), 3),
                             _fmt_ci(r.get("pearson_ci95")), _fmt_p_frac(r.get("pearson_p")),
                             _fmt_num(r.get("spearman_rho"), 3), _fmt_p_frac(r.get("spearman_p")),
                             _fmt_p_frac(lin.get("p"))])
            lines.append("")
            lines.append("### 5.1 数值变量相关性（探索性）")
            lines.append("")
            lines.append(_md_table(["变量 1", "变量 2", "n", "Pearson r", "r 95% CI", "p", "Spearman ρ", "p", "线性(二次项)p"], rows))
            lines.append("")
            lines.append("相关性的 p 值为未校正的探索性结果；Pearson r 的 CI 用 Fisher z；相关性前检查散点与二次项线性假设，相关不等于因果。n<5 的配对只保留描述性系数、不报 p。")
    if result.get("associations"):
        lines.append("")
        lines.append("### 5.2 分类变量关联")
        lines.append("")
        rows = []
        for a in result["associations"]:
            eff = a.get("effect_sizes") or {}
            rows.append([a.get("var1"), a.get("var2"), a.get("n"), a.get("method"),
                         _fmt_num(a.get("statistic"), 3), _fmt_num(a.get("df")), _fmt_p_frac(a.get("p")),
                         _fmt_num(a.get("cramers_v"), 3), _fmt_ci(a.get("cramers_v_ci95")),
                         _fmt_num(eff.get("odds_ratio"), 3), _fmt_ci(eff.get("odds_ratio_ci95")),
                         _fmt_num(eff.get("risk_ratio"), 3), _fmt_ci(eff.get("risk_ratio_ci95"))])
        lines.append(_md_table(["变量 1", "变量 2", "n", "方法", "统计量", "df", "p", "Cramér's V", "V 95% CI",
                                "OR", "OR 95% CI", "RR", "RR 95% CI"], rows))
        lines.append("")
        lines.append("Cramér's V 是关联强度描述；2×2 表报告 OR/RR 及其 95% CI（零格时使用 Haldane-Anscombe 0.5 校正并标注）；稀疏 2×2 表使用 Fisher 精确检验，需查看 `small_cell_warning`。")
    lines.append("")
    if result.get("all_group_tests"):
        lines.append("### 5.3 其余数值结局的总体检验（探索性）")
        lines.append("")
        rows = []
        for t in result["all_group_tests"]:
            rows.append([t.get("outcome"), t.get("unit") or "not supplied", t.get("n_used"),
                         t.get("k"), t.get("method"), _fmt_num(t.get("statistic"), 3),
                         _fmt_p_frac(t.get("p")), _fmt_num(t.get("effect_value"), 3),
                         _fmt_ci(t.get("effect_ci95"))])
        lines.append(_md_table(["结局", "单位", "n", "组数", "方法", "统计量", "p", "效应量", "95% CI"], rows))
        lines.append("")
        lines.append("上表每个结局单独做总体检验，未对结局数做跨结局多重校正；用于发现值得进一步研究的问题，不用于宣称确证性结论。")
    lines.append("")

    lines.append("## 6. 效应量与置信区间")
    lines.append("")
    lines.append("- 主效应量：%s" % _primary_effect_sentence(primary))
    lines.append("- 定义：%s" % ((primary.get("effect_sizes") or {}).get("definition") or "见 result.json"))
    lines.append("- 95% CI 的解释：若同一抽样方案重复进行，约 95% 的区间会覆盖被估计的总体参数；"
                 "它描述估计精度，不代表 95% 的个体落在此区间内。")
    lines.append("- 效应量与检验的匹配：两组独立比较用 Hedges' g / rank-biserial（附 Hodges-Lehmann）；三组及以上用 eta²/omega² 或 epsilon²；"
                 "配对用 Cohen's d_z / matched-pairs rank-biserial；重复测量用 Kendall's W；回归用 R² 与系数 CI；"
                 "2×2 分类用 OR/RR + CI。区间方法随效应量变化，详见 `result.json.effect_sizes.method`。")
    sens = result.get("sensitivity") or {}
    if sens.get("n_flagged", 0) > 0:
        lines.append("")
        lines.append("### 6.1 异常值敏感性分析")
        lines.append("")
        lines.append("- 主分析策略：`%s`；被标记行数：%d。下表对比主分析（%s）与%s分析。" % (
            sens.get("policy"), sens.get("n_flagged"),
            "包含被标记值" if sens.get("primary_includes_flagged") else "排除被标记值",
            "排除被标记值" if sens.get("primary_includes_flagged") else "包含被标记值"))
        alt = sens.get("alternative", {}) or {}
        alt_inf = alt.get("inference", {}) or {}
        alt_eff = alt.get("effect_sizes", {}) or {}
        rows = [
            ["主分析", primary.get("method"), _fmt_p_frac(inf.get("p")), _fmt_num((primary.get("effect_sizes") or {}).get("value"), 3),
             _fmt_ci((primary.get("effect_sizes") or {}).get("ci95"))],
            ["敏感性", alt.get("method"), _fmt_p_frac(alt_inf.get("p")), _fmt_num(alt_eff.get("value"), 3),
             _fmt_ci(alt_eff.get("ci95"))],
        ]
        lines.append(_md_table(["分析", "方法", "p", "效应量", "95% CI"], rows))
        lines.append("")
        lines.append("- 敏感性结论：%s。" % sens.get("conclusion", "见 result.json"))
    lines.append("")

    lines.append("## 7. 图表选择")
    lines.append("")
    charts = result.get("charts", {}) or {}
    lines.append("- 数据形态：%s；清洗后行数 n=%d。" % (charts.get("structure"), result.get("data", {}).get("rows_cleaned", result.get("data", {}).get("rows_analyzed", 0))))
    lines.append("- 推荐与理由：%s。%s" % (", ".join(charts.get("recommended", [])) or "无图", charts.get("reason") or ""))
    lines.append("- 主要备选：%s。" % "；".join(charts.get("alternatives", [])))
    lines.append("- 明确避免：%s。" % "；".join(charts.get("avoided", [])))
    lines.append("- 小样本规则：%s" % charts.get("small_n_rule"))
    for f in result.get("figures", []):
        lines.append("- `%s`：%s（%s；n=%s）。" % (
            f.get("path"), f.get("title"), f.get("type"), f.get("n")))
    lines.append("")
    lines.append("图注详见 `figures/captions.md`。所有图均为纯文本 SVG，数据来自本次运行；不存在外部图片依赖。")
    lines.append("")

    lines.append("## 8. 结果解读、适用边界与人工确认")
    lines.append("")
    lines.append(_primary_conclusion(primary, alpha))
    lines.append("")
    lines.append("### 8.1 统计显著与实际意义")
    lines.append("- 统计显著只说明在假定模型与 alpha 下，数据与原假设不一致；不等于效应大、不是因果证明、不能替代领域判断。"
                 "应同时看效应量及其 CI、单位与测量误差、以及最小有实际意义的差异。")
    if pq.get("outcome") and (primary.get("effect_sizes") or {}).get("value") is not None:
        eff = primary.get("effect_sizes", {})
        lines.append("- 主结局 `%s` 的效应量 %s = %s（95%% CI %s），单位口径：%s。" % (
            pq.get("outcome"), _effect_label(eff.get("primary_effect")), _fmt_num(eff.get("value"), 3),
            _fmt_ci(eff.get("ci95")),
            next((f.get("unit") for f in result.get("fields", []) if f.get("name") == pq.get("outcome")), None) or "未提供"))
    lines.append("")
    lines.append("### 8.2 适用边界与剩余不确定性")
    lines.append("- 研究设计：本分析只处理观察性/实验表格数据，默认组别是给定标签；没有随机化假设、没有因果识别策略。")
    lines.append("- 数据质量：缺失按可用个案处理；缺失机制若与结局有关，估计可能有偏。异常值已标记并做敏感性分析，但剔除/保留都会改变目标估计。")
    lines.append("- 假设：正态性用 Shapiro-Wilk（SciPy 不可用时退化为 D'Agostino-Pearson K²）；方差齐性用 Levene（中位数中心化）。"
                 "检验不显著不等于假设成立，样本量小或大时都需要结合图形与设计判断。")
    lines.append("- 多重性：只对主分析的成对比较做 Holm 校正；其他结局/相关/探索性比较未经跨族校正。")
    lines.append("- 单元：未提供的单位不做推断；组的语义、时间顺序、配对结构需以数据字典/任务说明为准。")
    for u in result.get("uncertainty", []):
        lines.append("- 不确定性：%s" % u)
    for lim in result.get("limitations", []):
        lines.append("- 限制：%s" % lim)
    lines.append("")
    lines.append("### 8.3 需要人工确认")
    lines.append("- 分组变量与结局变量是否与任务问题一致；若自动识别与任务意图不一致，应使用 `--spec` 显式指定。")
    lines.append("- 单位、测量精度、异常值策略（flag/exclude/keep）与缺失机制是否符合研究方案。")
    lines.append("- 主分析是否预先设定；置信水平、效应量口径与领域最小有意义差异。")
    lines.append("")

    lines.append("## 9. 复现与证据")
    lines.append("")
    lines.append("- 入口：`python /skills/weekly-skill/scripts/run_analysis.py --input-dir /input --output-dir /app/output`。")
    lines.append("- 分析配置：`code/analysis_spec.json`；完整数值：`result.json` 与 `analysis/*.json`。")
    lines.append("- 随机种子：`%s`（bootstrap/CI 使用固定种子；无其他随机过程）。" % cfg.get("seed"))
    lines.append("- 环境：Python %s；%s。" % (result.get("provenance", {}).get("python"), result.get("provenance", {}).get("platform")))
    lines.append("- 网络：未使用；数据仅来自输入目录。")
    lines.append("- 原始快照、哈希与脚本哈希：`provenance.json`、`data/raw_snapshot/`。")
    lines.append("- 审计：先运行流水线，再运行 `python /skills/weekly-skill/scripts/stat_audit.py --output-dir /app/output --input-dir /input`；"
                 "审计结果见 `audit_report.json`。")
    lines.append("")
    lines.append("### 附录：输出文件")
    lines.append("")
    for a in result.get("artifacts", []):
        lines.append("- `%s`" % a)
    lines.append("")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# cleaning / descriptive / result builders
# ---------------------------------------------------------------------------

def build_descriptive(prep: Dict[str, Any]) -> Dict[str, Any]:
    clean = prep["clean"]
    cfg = prep["config"]
    rows = clean["rows"]
    all_rows = clean["parsed_rows"]
    columns = clean["columns"]
    kinds = clean["kinds"]
    numeric_cols = [c for c in columns if kinds.get(c) == "numeric" and _num_values(rows, c)]
    overall: Dict[str, Any] = {}
    for c in numeric_cols:
        st = core.describe_numeric(_num_values(rows, c))
        st["unit"] = next((f.get("unit") for f in prep["fields"] if f.get("name") == c), None)
        st["n_rows"] = len(rows)
        st["n_missing_analysis"] = sum(1 for r in rows if r.get(c) is None)
        st["n_missing_input"] = clean["missing_counts"].get(c, 0)
        st["shape"] = core.shape_text(st.get("skewness"), st.get("kurtosis_excess"))
        overall[c] = st
    by_group: Dict[str, Any] = {}
    if cfg.get("group"):
        for c in cfg.get("outcomes") or []:
            groups = make_groups(rows, c, cfg["group"], cfg.get("group_order") or [])
            by_group[c] = {
                "group": cfg["group"],
                "unit": next((f.get("unit") for f in prep["fields"] if f.get("name") == c), None),
                "groups": {g["label"]: dict(core.describe_numeric(g["values"]),
                                            n_total=len(rows),
                                            n_missing=sum(1 for r in rows
                                                          if r.get(c) is None or r.get(cfg["group"]) is None)) for g in groups},
            }
    categorical: Dict[str, Any] = {}
    role_by_name = {f["name"]: f.get("role") for f in prep["fields"]}
    for c in columns:
        if kinds.get(c) == "categorical" and role_by_name.get(c) != "id":
            d = core.describe_categorical([r.get(c) for r in all_rows])
            d["unit"] = next((f.get("unit") for f in prep["fields"] if f.get("name") == c), None)
            categorical[c] = d
    return {"overall": overall, "by_group": by_group, "categorical": categorical,
            "n_rows_input": len(all_rows), "n_rows_analyzed": len(rows)}


def build_cleaning(prep: Dict[str, Any], primary_flags: Sequence[Dict[str, Any]],
                   outlier_summary: Dict[str, Any]) -> Dict[str, Any]:
    clean = prep["clean"]
    rows = clean["rows"]
    cfg = prep["config"]
    missing: Dict[str, Any] = {}
    total_input = 0
    total_analysis = 0
    for c in clean["columns"]:
        input_missing = clean["missing_counts"].get(c, 0)
        analysis_missing = sum(1 for r in rows if r.get(c) is None)
        total_input += input_missing
        total_analysis += analysis_missing
        n_input = len(clean["parsed_rows"])
        n_analysis = len(rows)
        missing[c] = {
            "input_missing_count": input_missing,
            "input_missing_rate_pct": round(100.0 * input_missing / n_input, 2) if n_input else 0.0,
            "analysis_missing_count": analysis_missing,
            "analysis_missing_rate_pct": round(100.0 * analysis_missing / n_analysis, 2) if n_analysis else 0.0,
            "invalid_count": clean["invalid_counts"].get(c, 0),
            "missing_reasons": (clean.get("missing_reasons") or {}).get(c, {}),
        }
    high_missing = [c for c, m in missing.items()
                    if m["analysis_missing_rate_pct"] > 50.0]
    invalid = {c: v for c, v in clean["invalid_counts"].items() if v}
    fields = prep["fields"]
    type_issues = [{"field": f["name"], "declared_type": f.get("declared_type"),
                    "analysis_type": f.get("analysis_type"),
                    "note": "numeric values stored as text (coerced for analysis)"}
                   for f in fields if f.get("stored_as_text_for_numeric")]
    return {
        "rows_input": len(clean["parsed_rows"]),
        "rows_cleaned": len(rows),
        "rows_analyzed": len(rows),
        "duplicates_removed": clean["duplicate_rows_removed"],
        "duplicate_groups": clean["duplicates"],
        "duplicate_policy": cfg.get("duplicate_policy", "drop_exact"),
        "missing": missing,
        "missing_total": total_input,
        "analysis_missing_total": total_analysis,
        "missing_categories": list(core.MISSING_CATEGORIES),
        "missing_reasons": clean.get("missing_reasons", {}),
        "missing_examples": clean.get("missing_examples", []),
        "invalid_counts": invalid,
        "high_missing_columns": high_missing,
        "outlier_policy": cfg.get("outlier_policy", "flag"),
        "outlier_basis": ("paired_differences" if cfg.get("design") == "paired"
                          else "within_primary_groups"),
        "outlier_summary": outlier_summary,
        "primary_outlier_count": len(primary_flags),
        "outlier_flags": list(primary_flags),
        "primary_key": clean.get("primary_key"),
        "key_conflicts": clean.get("key_conflicts", []),
        "type_issues": type_issues,
    }


def _compact_group_result(res: Dict[str, Any], alpha: float) -> Dict[str, Any]:
    inf = res.get("inference", {}) or {}
    eff = res.get("effect_sizes", {}) or {}
    ass = res.get("assumptions", {}) or {}
    return {
        "outcome": res.get("outcome"), "n_used": res.get("n_used"), "k": res.get("k"),
        "method": res.get("method"), "method_label": inf.get("method_label") or _method_label(res.get("method")),
        "method_reason": res.get("method_reason"),
        "statistic": inf.get("statistic"), "df": inf.get("df", inf.get("df1")),
        "df1": inf.get("df1"), "df2": inf.get("df2"), "p": inf.get("p"),
        "effect_metric": eff.get("primary_effect"), "effect_value": eff.get("value"),
        "effect_ci95": eff.get("ci95"),
        "assumptions": {
            "normality": ass.get("normality"),
            "all_groups_normal": ass.get("all_groups_normal"),
            "levene": ass.get("levene"),
            "equal_variance": ass.get("equal_variance"),
            "notes": ass.get("notes", []),
        },
        "warnings": res.get("warnings", []),
        "significant": bool(inf.get("p") is not None and inf.get("p") < alpha),
    }


def _summary_sentence(primary: Dict[str, Any], config: Dict[str, Any]) -> str:
    pq_out = config.get("outcome")
    pq_group = config.get("group")
    design = config.get("design")
    if design == "independent" and pq_out:
        inf = primary.get("inference", {}) or {}
        eff = primary.get("effect_sizes", {}) or {}
        return ("%s 在 %s 分组间比较（n=%d, k=%d；%s）：%s；%s，效应量 %s = %s（95%% CI %s）。"
                % (pq_out, pq_group, primary.get("n_used", 0), primary.get("k", 0),
                   inf.get("method_label") or primary.get("method"),
                   _fmt_p(inf.get("p")) if inf.get("available") else "推断不可用",
                   primary.get("method_reason", ""), _effect_label(eff.get("primary_effect")),
                   _fmt_num(eff.get("value"), 3), _fmt_ci(eff.get("ci95"))))
    if design == "paired":
        inf = primary.get("inference", {}) or {}
        eff = primary.get("effect_sizes", {}) or {}
        labels = primary.get("columns") or config.get("paired_columns") or [None, None]
        return ("配对比较 %s vs %s（n=%d 对；%s）：%s；效应量 %s = %s（95%% CI %s）。"
                % (labels[0], labels[1],
                   primary.get("n_pairs", 0), inf.get("method_label") or primary.get("method"),
                   _fmt_p(inf.get("p")) if inf.get("available") else "无法检验",
                   _effect_label(eff.get("primary_effect")), _fmt_num(eff.get("value"), 3),
                   _fmt_ci(eff.get("ci95"))))
    if design == "repeated":
        inf = primary.get("inference", {}) or {}
        eff = primary.get("effect_sizes", {}) or {}
        return ("重复测量 %s（n=%d 个完整单位，k=%d）：%s；%s；效应量 %s = %s（95%% CI %s）。"
                % (", ".join(primary.get("levels") or config.get("repeated_columns") or []),
                   primary.get("n_blocks", 0), len(primary.get("levels") or config.get("repeated_columns") or []),
                   inf.get("method_label") or primary.get("method"),
                   _fmt_p(inf.get("p")) if inf.get("available") else "无法检验",
                   _effect_label(eff.get("primary_effect")), _fmt_num(eff.get("value"), 3),
                   _fmt_ci(eff.get("ci95"))))
    if design == "regression":
        inf = primary.get("inference", {}) or {}
        return ("回归 %s ~ %s（n=%d）：%s；R² = %s；%s。"
                % (pq_out, ", ".join(config.get("predictors") or []), primary.get("n_used", 0),
                   inf.get("method_label") or primary.get("method"),
                   _fmt_num(primary.get("r_squared"), 3),
                   _fmt_p(primary.get("f_p")) if inf.get("available") else "无法检验"))
    return "已完成描述统计与数据质量检查；无可用分组或配对结构，主分析设计为 %s。" % design


def _build_findings(result: Dict[str, Any]) -> List[Dict[str, Any]]:
    findings: List[Dict[str, Any]] = []
    data = result.get("data", {})
    cleaning = result.get("cleaning", {})
    findings.append({"type": "data", "statement": "输入 %d 行，去重删除 %d 行，分析 %d 行；缺失单元格 %d 个，采用可用个案分析，不插补。"
                     % (data.get("rows_input", 0), cleaning.get("duplicates_removed", 0),
                        data.get("rows_analyzed", 0), cleaning.get("missing_total", 0))})
    findings.append({"type": "quality", "statement": "主结局异常值标记 %d 个（策略：%s）；异常值敏感性分析见 sensitivity。"
                     % (cleaning.get("primary_outlier_count", 0), cleaning.get("outlier_policy"))})
    primary = result.get("primary_analysis", {})
    inf = primary.get("inference", {})
    if inf.get("available"):
        design = (result.get("primary_question") or {}).get("design")
        ass = primary.get("assumptions", {}) or {}
        if design == "independent":
            alln = ass.get("all_groups_normal")
            if alln is False:
                assum_text = "至少一组拒绝正态。"
            elif alln is None:
                assum_text = "正态性无法评估（小样本或缺少 SciPy），采用分布无关方法。"
            else:
                assum_text = "未拒绝正态；Levene 方差齐性判断为 %s。" % (
                    "齐性" if ass.get("equal_variance") else "不齐或不可评估")
        elif design == "paired":
            assum_text = "配对差值 Shapiro-Wilk p=%s；按差值正态性选择配对 t 或 Wilcoxon。" % _fmt_p_frac(
                (ass.get("normality_of_differences") or {}).get("p"))
        elif design == "repeated":
            assum_text = "重复测量设计先识别；Friedman 为分布无关检验，未强制参数 RM-ANOVA 假设。"
        elif design == "regression":
            assum_text = "回归假设检查：残差正态性 p=%s，Breusch-Pagan p=%s，VIF=%s。" % (
                _fmt_p_frac((ass.get("residual_normality") or {}).get("p")),
                _fmt_p_frac((ass.get("heteroscedasticity_bp") or {}).get("p")),
                json.dumps(ass.get("vif") or {}, ensure_ascii=False))
        else:
            assum_text = "描述/相关设计；相关前检查线性与散点。"
        findings.append({"type": "assumption", "statement": "主分析先判设计与假设；%s" % assum_text})
        findings.append({"type": "inference", "statement": "主检验：%s；%s；效应量 %s = %s（95%% CI %s）。"
                         % (inf.get("method_label") or inf.get("method"), _fmt_p(inf.get("p")),
                            _effect_label((primary.get("effect_sizes") or {}).get("primary_effect")),
                            _fmt_num((primary.get("effect_sizes") or {}).get("value"), 3),
                            _fmt_ci((primary.get("effect_sizes") or {}).get("ci95")))})
    else:
        findings.append({"type": "inference", "statement": "主推断未完成：%s"
                         % (primary.get("method_reason") or inf.get("reason") or "数据不足")})
    findings.append({"type": "interpretation", "statement": _primary_conclusion(primary, result.get("analysis", {}).get("alpha", core.ALPHA))})
    return findings


def _optional_versions() -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for mod in ("numpy", "scipy", "pandas", "matplotlib", "yaml"):
        try:
            m = __import__(mod)
            out[mod] = getattr(m, "__version__", "available")
        except Exception:
            out[mod] = None
    return out


def _copy_code_bundle(src_dir: Path, out_dir: Path, cfg: Dict[str, Any], env: Dict[str, Any]) -> List[str]:
    code_dir = out_dir / "code"
    code_dir.mkdir(parents=True, exist_ok=True)
    copied = []
    for name in ("stat_core.py", "stat_analysis.py", "run_analysis.py", "stat_inspect.py", "stat_audit.py"):
        src = src_dir / name
        if src.exists():
            shutil.copy2(src, code_dir / name)
            copied.append("code/" + name)
    spec_clean = {k: v for k, v in cfg.items() if k != "task_blob"}
    core.write_json(code_dir / "analysis_spec.json", spec_clean)
    (code_dir / "requirements.txt").write_text(
        "Python >= 3.10\n"
        "No third-party package is required for the analysis.\n"
        "Optional: scipy >= 1.10 (more accurate Shapiro-Wilk p-values; the engine\n"
        "falls back to a pure-Python D'Agostino-Pearson K^2 test and a\n"
        "distribution-free test when SciPy is absent).\n", encoding="utf-8")
    (code_dir / "VERSION.txt").write_text("%s\n" % VERSION, encoding="utf-8")
    (code_dir / "README.md").write_text(
        "# Reproduce this analysis\n\n"
        "The scripts in this directory are the ones used for this run.\n\n"
        "```bash\n"
        "python run_analysis.py --input-dir <input-dir> --output-dir <new-output-dir>\n"
        "python stat_audit.py --output-dir <new-output-dir> --input-dir <input-dir>\n"
        "```\n\n"
        "No network access is used.  `analysis_spec.json` records the resolved\n"
        "variables, group, design, alpha and random seed.  The input files are never\n"
        "modified; a raw snapshot and SHA-256 hashes are saved under `data/` and\n"
        "`provenance.json`.\n", encoding="utf-8")
    (code_dir / "reproduce.sh").write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "python \"$(dirname \"$0\")/run_analysis.py\" --input-dir \"${1:-/input}\" --output-dir \"${2:-/app/output_reproduced}\"\n"
        "python \"$(dirname \"$0\")/stat_audit.py\" --output-dir \"${2:-/app/output_reproduced}\" --input-dir \"${1:-/input}\"\n",
        encoding="utf-8")
    core.write_json(code_dir / "environment.json", env)
    return copied


# ---------------------------------------------------------------------------
# output contract
# ---------------------------------------------------------------------------

def contract_field_names(contract: Any) -> List[str]:
    if not contract:
        return []
    if isinstance(contract, list):
        out = []
        for x in contract:
            if isinstance(x, str):
                out.append(x)
            elif isinstance(x, dict):
                n = x.get("name") or x.get("field") or x.get("key")
                if n:
                    out.append(str(n))
        return out
    if isinstance(contract, dict):
        for container in ("properties", "fields", "schema", "result_fields",
                          "required_fields", "outputs", "required"):
            sub = contract.get(container)
            if isinstance(sub, dict) and sub:
                return [str(k) for k in sub.keys() if not str(k).startswith("_")]
            if isinstance(sub, list) and sub:
                got = contract_field_names(sub)
                if got:
                    return got
        sub = contract.get("output_contract")
        if isinstance(sub, (dict, list)) and sub:
            got = contract_field_names(sub)
            if got:
                return got
        return [str(k) for k in contract.keys() if not str(k).startswith("_")
                and k not in ("$schema", "type", "description", "title", "required")]
    return []


def _contract_schema(contract: Any, name: str) -> Dict[str, Any]:
    if isinstance(contract, dict):
        if isinstance(contract.get(name), dict):
            return contract[name]
        if isinstance(contract.get(name), str):
            return {"type": contract[name]}
        for container in ("properties", "fields", "schema", "output_contract"):
            sub = contract.get(container)
            if isinstance(sub, dict) and isinstance(sub.get(name), (dict, str)):
                return sub[name] if isinstance(sub[name], dict) else {"type": sub[name]}
            if isinstance(sub, list):
                for item in sub:
                    if isinstance(item, dict) and (item.get("name") == name or item.get("field") == name):
                        return item
    if isinstance(contract, list):
        for item in contract:
            if isinstance(item, dict) and (item.get("name") == name or item.get("field") == name):
                return item
    return {}


_CONTRACT_ALIASES = {
    "cleaneddata": "cleaned_data", "cleanedtable": "cleaned_data", "cleanfile": "cleaned_data",
    "cleaneddatapath": "cleaned_data_path", "datacleaned": "cleaned_data",
    "dataquality": "cleaning", "qualityreport": "cleaning", "quality": "cleaning",
    "cleaningreport": "cleaning", "datacleaning": "cleaning",
    "descriptivestatistics": "descriptive", "descriptives": "descriptive",
    "descriptivestats": "descriptive", "summarystatistics": "descriptive",
    "inferentialstatistics": "inference", "inferencestatistics": "inference",
    "statisticaltests": "inference", "hypothesistests": "inference",
    "assumptionchecks": "assumptions", "assumptiontests": "assumptions",
    "effectsize": "effect_sizes", "effectsizes": "effect_sizes",
    "confidenceinterval": "confidence_intervals", "cis": "confidence_intervals",
    "charts": "charts", "chartselection": "charts", "figureselection": "charts",
    "figurefiles": "figure_files", "figurepaths": "figure_files", "figures": "figures",
    "codefiles": "code_paths", "codepaths": "code_paths", "scripts": "code",
    "inputdata": "input", "datasource": "data", "dataset": "data",
    "databasefields": "fields", "database": "database_schema", "schema": "database_schema",
    "datadictionary": "data_dictionary", "dictionary": "data_dictionary",
    "samplesize": "sample_size", "sample": "sample_size",
    "uncertainties": "uncertainty", "uncertainty_notes": "uncertainty",
    "limitation": "limitations", "caveats": "limitations",
    "reportpath": "report_path", "reportfile": "report", "reporttext": "report",
    "resultjson": "result", "primaryanalysis": "primary_analysis",
    "allgrouptests": "all_group_tests", "alltests": "all_group_tests",
    "statisticsresults": "statistics", "statisticalresults": "statistics",
    "conclusions": "conclusion", "conclusion": "conclusion",
    "findings": "findings", "summary": "summary", "methods": "methods",
    "清洗数据": "cleaned_data", "数据质量": "cleaning", "描述统计": "descriptive",
    "推断统计": "inference", "统计假设": "assumptions", "效应量": "effect_sizes",
    "置信区间": "confidence_intervals", "图表": "figures", "代码": "code_paths",
    "报告": "report", "数据字典": "data_dictionary", "数据库字段": "fields",
    "状态": "status", "不确定性": "uncertainty", "局限性": "limitations",
    "结论": "conclusion", "摘要": "summary", "样本量": "sample_size", "方法": "methods",
}


def _pick_contract_value(result: Dict[str, Any], name: str, schema: Dict[str, Any]) -> Tuple[Any, str]:
    nk = core.normalize_name(name)
    # direct keys, normalized
    for k in result:
        if core.normalize_name(k) == nk:
            return result[k], "direct:" + k
    alias = _CONTRACT_ALIASES.get(nk) or _CONTRACT_ALIASES.get(nk.replace("_", ""))
    if alias:
        key = alias if alias in result else alias.replace("cleaned_data", "cleaned_data")
        if key in result:
            return result[key], "alias:" + key
    # heuristic mappings by keywords
    if ("row" in nk or "record" in nk or "sample" in nk) and any(
            k in nk for k in ("count", "number", "n", "total", "size")):
        return result.get("sample_size"), "heuristic:sample_size"
    if "nrows" in nk or nk in ("n", "nrow"):
        return result.get("sample_size"), "heuristic:sample_size"
    if "figure" in nk and "count" in nk:
        return len(result.get("figures") or []), "heuristic:figure_count"
    if "duplicate" in nk and any(k in nk for k in ("count", "removed", "n")):
        return (result.get("cleaning") or {}).get("duplicates_removed"), "heuristic:duplicates_removed"
    if "outlier" in nk and "count" in nk:
        return (result.get("cleaning") or {}).get("primary_outlier_count"), "heuristic:outlier_count"
    if "missing" in nk and "count" in nk:
        return (result.get("cleaning") or {}).get("missing_total"), "heuristic:missing_total"
    if "test" in nk and ("result" in nk or "stat" in nk):
        return result.get("statistics"), "heuristic:statistics"
    if "clean" in nk:
        return result.get("cleaned_data"), "heuristic:cleaned_data"
    if "descript" in nk or "summar" in nk and "stat" in nk:
        return result.get("descriptive"), "heuristic:descriptive"
    if "infer" in nk or "hypoth" in nk or "test" in nk and "assum" not in nk:
        return result.get("inference"), "heuristic:inference"
    if "assum" in nk or "normal" in nk or "variance" in nk or "levene" in nk:
        return result.get("assumptions"), "heuristic:assumptions"
    if "effect" in nk:
        return result.get("effect_sizes"), "heuristic:effect_sizes"
    if "confidence" in nk or "ci95" in nk or "interval" in nk:
        return result.get("confidence_intervals"), "heuristic:confidence_intervals"
    if "figure" in nk or "chart" in nk or "plot" in nk:
        if "file" in nk or "path" in nk:
            return result.get("figure_files"), "heuristic:figure_files"
        return result.get("figures"), "heuristic:figures"
    if "code" in nk or "script" in nk or "source" in nk:
        return result.get("code_paths"), "heuristic:code_paths"
    if "report" in nk or "markdown" in nk:
        return result.get("report"), "heuristic:report"
    if "quality" in nk or "audit" in nk or "qa" in nk:
        return result.get("quality_checks"), "heuristic:quality_checks"
    if "missing" in nk:
        return (result.get("cleaning") or {}).get("missing"), "heuristic:cleaning.missing"
    if "outlier" in nk:
        return {"summary": (result.get("cleaning") or {}).get("outlier_summary"),
                "primary_flags": (result.get("cleaning") or {}).get("outlier_flags")}, "heuristic:outliers"
    if "duplicate" in nk or "dedup" in nk:
        return (result.get("cleaning") or {}).get("duplicate_groups"), "heuristic:duplicates"
    if "field" in nk or "column" in nk or "variable" in nk:
        return result.get("fields"), "heuristic:fields"
    if "database" in nk or "db" in nk:
        return result.get("database_schema"), "heuristic:database_schema"
    if "dictionary" in nk or "unit" in nk:
        return result.get("data_dictionary"), "heuristic:data_dictionary"
    if "sample" in nk or nk in ("n", "nrows", "rowcount"):
        return result.get("sample_size"), "heuristic:sample_size"
    if "method" in nk or "procedure" in nk:
        return result.get("methods"), "heuristic:methods"
    if "limitation" in nk or "caveat" in nk:
        return result.get("limitations"), "heuristic:limitations"
    if "uncertain" in nk or "risk" in nk:
        return result.get("uncertainty"), "heuristic:uncertainty"
    if "file" in nk or "path" in nk or "artifact" in nk:
        return result.get("artifacts"), "heuristic:artifacts"
    if "result" in nk or "stat" in nk:
        return result.get("statistics"), "heuristic:statistics"
    return ({"available_sections": sorted(k for k in result.keys() if not str(k).startswith("_")),
             "note": "No exact contract mapping; see result.json."}, "fallback")


def fill_contract(result: Dict[str, Any], contract: Any) -> Dict[str, Any]:
    if not contract:
        result["contract_fields"] = []
        result["contract_fill"] = {}
        return result
    fields = contract_field_names(contract)
    mapping: Dict[str, str] = {}
    for name in fields:
        schema = _contract_schema(contract, name) or {}
        typ = schema.get("type") if isinstance(schema, dict) else None
        if isinstance(typ, list):
            typ = typ[0] if typ else None
        val, how = _pick_contract_value(result, name, schema)
        if typ == "array" and not isinstance(val, list):
            val = [] if val is None else [val]
        elif typ == "object" and not isinstance(val, dict):
            val = {"value": val}
        elif typ == "string" and not isinstance(val, str):
            try:
                val = json.dumps(val, ensure_ascii=False)
            except Exception:
                val = "" if val is None else str(val)
        elif typ == "number":
            try:
                val = float(val)
            except (TypeError, ValueError):
                pass
        elif typ == "integer":
            try:
                val = int(val)
            except (TypeError, ValueError):
                pass
        elif typ == "boolean":
            val = bool(val)
        result[name] = val
        mapping[name] = how
    result["contract_fields"] = fields
    result["contract_fill"] = mapping
    return result


# ---------------------------------------------------------------------------
# output writers and pipeline
# ---------------------------------------------------------------------------

def _collect_paired_outliers(rows: Sequence[Dict[str, Any]], c1: str, c2: str) -> List[Dict[str, Any]]:
    vals = []
    idx = []
    for i, r in enumerate(rows):
        a, b = r.get(c1), r.get(c2)
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            vals.append(float(a) - float(b))
            idx.append(i)
    det = detect_outliers(vals)
    out = []
    for local_i in det["flags"]:
        out.append({"row": idx[local_i] + 1, "column": "%s - %s" % (c1, c2),
                    "group": "paired", "value": vals[local_i],
                    "tukey_low": det["fences"][0], "tukey_high": det["fences"][1],
                    "modified_z": None, "flag_reason": "Tukey fence and/or modified z>3.5"})
    return out


def _collect_paired_long_outliers(rows: Sequence[Dict[str, Any]],
                                  struct: Dict[str, Any]) -> List[Dict[str, Any]]:
    idc, tc, outcome = struct["id"], struct["time"], struct["outcome"]
    levels = list(struct["levels"])[:2]
    by: Dict[str, Dict[str, Any]] = {}
    row_index: Dict[str, List[int]] = {}
    for i, r in enumerate(rows):
        idv, tv = r.get(idc), r.get(tc)
        if idv is None or tv is None:
            continue
        key = str(idv)
        row_index.setdefault(key, []).append(i + 1)
        lev = _group_key(tv)
        if lev in levels:
            by.setdefault(key, {})[lev] = r.get(outcome)
    pairs = []
    pair_ids = []
    for key in sorted(by):
        d = by[key]
        if all(lev in d and isinstance(d[lev], (int, float)) and not isinstance(d[lev], bool)
               for lev in levels):
            pairs.append(float(d[levels[0]]) - float(d[levels[1]]))
            pair_ids.append(key)
    det = detect_outliers(pairs)
    flags = []
    for local_i in det["flags"]:
        key = pair_ids[local_i]
        flags.append({
            "row": min(row_index.get(key, [1])),
            "pair_id": key,
            "rows": row_index.get(key, []),
            "column": "%s (%s) - %s (%s)" % (outcome, levels[0], outcome, levels[1]),
            "group": "paired",
            "value": pairs[local_i],
            "tukey_low": det["fences"][0], "tukey_high": det["fences"][1],
            "modified_z": None, "flag_reason": "Tukey fence and/or modified z>3.5 (pair-level difference)",
        })
    return flags


def _write_descriptive_csvs(out_dir: Path, descriptive: Dict[str, Any]) -> None:
    fields = ["field", "n", "mean", "sd", "sem", "median", "q1", "q3", "iqr", "min", "max",
              "skewness", "kurtosis_excess", "cv", "mean_ci95_low", "mean_ci95_high",
              "unit", "n_missing_analysis", "n_missing_input", "shape"]
    rows = []
    for c, st in (descriptive.get("overall") or {}).items():
        ci = st.get("mean_ci95") or [None, None]
        rows.append({"field": c, "n": st.get("n"), "mean": st.get("mean"), "sd": st.get("sd"),
                     "sem": st.get("sem"), "median": st.get("median"), "q1": st.get("q1"),
                     "q3": st.get("q3"), "iqr": st.get("iqr"), "min": st.get("min"),
                     "max": st.get("max"), "skewness": st.get("skewness"),
                     "kurtosis_excess": st.get("kurtosis_excess"), "cv": st.get("cv"),
                     "mean_ci95_low": ci[0] if len(ci) > 1 else None,
                     "mean_ci95_high": ci[1] if len(ci) > 1 else None,
                     "unit": st.get("unit"), "n_missing_analysis": st.get("n_missing_analysis"),
                     "n_missing_input": st.get("n_missing_input"), "shape": st.get("shape")})
    core.write_csv(out_dir / "analysis" / "descriptive_overall.csv", fields, rows)
    fields2 = ["outcome", "group", "group_value", "n", "mean", "sd", "sem", "median", "q1", "q3",
               "iqr", "min", "max", "skewness", "kurtosis_excess", "mean_ci95_low",
               "mean_ci95_high", "unit", "n_total", "n_missing"]
    rows2 = []
    for outcome, block in (descriptive.get("by_group") or {}).items():
        for g, st in (block.get("groups") or {}).items():
            ci = st.get("mean_ci95") or [None, None]
            rows2.append({"outcome": outcome, "group": block.get("group"), "group_value": g,
                          "n": st.get("n"), "mean": st.get("mean"), "sd": st.get("sd"),
                          "sem": st.get("sem"), "median": st.get("median"), "q1": st.get("q1"),
                          "q3": st.get("q3"), "iqr": st.get("iqr"), "min": st.get("min"),
                          "max": st.get("max"), "skewness": st.get("skewness"),
                          "kurtosis_excess": st.get("kurtosis_excess"),
                          "mean_ci95_low": ci[0] if len(ci) > 1 else None,
                          "mean_ci95_high": ci[1] if len(ci) > 1 else None,
                          "unit": block.get("unit"), "n_total": st.get("n_total"),
                          "n_missing": st.get("n_missing")})
    core.write_csv(out_dir / "analysis" / "descriptive_by_group.csv", fields2, rows2)


def _write_pairwise_csv(out_dir: Path, primary: Dict[str, Any]) -> None:
    rows = []
    for r in primary.get("pairwise") or []:
        ci = r.get("ci95") or [None, None]
        gci = r.get("hedges_g_ci95") or r.get("rank_biserial_ci95") or [None, None]
        rows.append({
            "group1": r.get("group1"), "group2": r.get("group2"), "n1": r.get("n1"),
            "n2": r.get("n2"), "method": r.get("method"), "diff": r.get("diff"),
            "ci95_low": ci[0] if ci and len(ci) > 1 else None,
            "ci95_high": ci[1] if ci and len(ci) > 1 else None,
            "statistic": r.get("statistic"), "p": r.get("p"), "p_holm": r.get("p_holm"),
            "effect_size": r.get("effect_size"),
            "effect_size_ci_low": gci[0] if gci and len(gci) > 1 else None,
            "effect_size_ci_high": gci[1] if gci and len(gci) > 1 else None,
            "rank_biserial": r.get("rank_biserial"), "hedges_g": r.get("hedges_g"),
        })
    fields = ["group1", "group2", "n1", "n2", "method", "diff", "ci95_low", "ci95_high",
              "statistic", "p", "p_holm", "effect_size", "effect_size_ci_low",
              "effect_size_ci_high", "rank_biserial", "hedges_g"]
    core.write_csv(out_dir / "analysis" / "pairwise.csv", fields, rows)


def _copy_raw_snapshot(input_dir: Path, out_dir: Path, inventory: Sequence[Dict[str, Any]]) -> Tuple[List[str], Dict[str, str], List[str]]:
    raw = out_dir / "data" / "raw_snapshot"
    raw.mkdir(parents=True, exist_ok=True)
    hashes: Dict[str, str] = {}
    copied = []
    skipped = []
    for f in inventory:
        src = Path(f["path"])
        rel = f["relative"]
        if not src.exists():
            continue
        if f.get("size", 0) > 50 * 1024 * 1024:
            skipped.append(rel)
            continue
        dest = raw / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest)
        hashes[rel] = core.sha256_file(dest)
        copied.append("data/raw_snapshot/" + rel)
    return copied, hashes, skipped


def _internal_checks(result: Dict[str, Any], out_dir: Path, contract_fields: Sequence[str]) -> Dict[str, Any]:
    checks: Dict[str, Any] = {}
    data = result.get("data", {})
    clean = result.get("cleaning", {})
    checks["row_conservation"] = bool(
        data.get("rows_input", 0) - clean.get("duplicates_removed", 0) == data.get("rows_analyzed", 0))
    pq = result.get("primary_question", {})
    primary = result.get("primary_analysis", {})
    checks["primary_n_within_analyzed"] = bool(primary.get("n_used", 0) <= data.get("rows_analyzed", 0))
    checks["primary_method_recorded"] = bool(primary.get("method"))
    if primary.get("inference", {}).get("available"):
        inf = primary["inference"]
        checks["primary_statistic_finite"] = bool(
            inf.get("statistic") is None or core.finite(inf.get("statistic")) is not None)
        checks["primary_p_in_range"] = bool(inf.get("p") is None or 0.0 <= float(inf.get("p")) <= 1.0)
    else:
        checks["primary_statistic_finite"] = True
        checks["primary_p_in_range"] = True
    fig_files = [f.get("path") for f in result.get("figures", [])]
    checks["figures_exist"] = all((out_dir / p).exists() for p in fig_files) if fig_files else False
    checks["figures_svg_valid"] = True
    for p in fig_files:
        try:
            ET.parse(out_dir / p)
        except Exception:
            checks["figures_svg_valid"] = False
    clean_path = out_dir / "data" / "clean_data.csv"
    checks["clean_data_exists"] = clean_path.exists()
    if clean_path.exists():
        try:
            with open(clean_path, encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh)
                rows = list(reader)
            checks["clean_data_rows"] = len(rows) - 1 == data.get("rows_analyzed", -1)
        except Exception:
            checks["clean_data_rows"] = False
    else:
        checks["clean_data_rows"] = False
    checks["contract_fields_present"] = all(k in result for k in contract_fields)
    checks["all_checks_pass"] = all(bool(v) for v in checks.values())
    return checks


def run_pipeline(input_dir: str | Path = "/input", output_dir: str | Path = "/app/output",
                 spec_path: Optional[str | Path] = None, case_file: Optional[str | Path] = None,
                 task_file: Optional[str | Path] = None, quiet: bool = False) -> Dict[str, Any]:
    t0 = time.time()
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    # Re-running into the same directory must not leave stale artifacts from a
    # previous specification (for example a paired figure left by an earlier
    # run).  Only the Skill-owned subdirectories/files are cleared.
    try:
        same_as_input = out_dir.resolve() == Path(input_dir).resolve()
    except Exception:
        same_as_input = False
    if not same_as_input:
        for d in ("data", "cleaning", "analysis", "figures", "code", "logs"):
            p = out_dir / d
            if p.exists():
                shutil.rmtree(p)
        for name in ("result.json", "report.md", "audit_report.json", "audit_report.md",
                     "provenance.json"):
            p = out_dir / name
            if p.exists():
                p.unlink()
    for d in ("data", "cleaning", "analysis", "figures", "code", "logs"):
        (out_dir / d).mkdir(parents=True, exist_ok=True)
    logs: List[Dict[str, Any]] = []
    started = core.now_utc()

    def log(step: str, detail: str = "") -> None:
        logs.append({"time_utc": core.now_utc(), "step": step, "detail": detail})
        if not quiet:
            print("[stat] %s%s" % (step, (": " + detail) if detail else ""))

    log("prepare", "input=%s" % input_dir)
    prep = prepare(input_dir, spec_path, case_file, task_file)
    case = prep.get("case") or {}
    case_id = str(case.get("case_id") or case.get("id") or "unknown")
    contract = case.get("output_contract") or case.get("contract") or {}
    if not prep.get("ok"):
        result = {
            "case_id": case_id, "status": "failed",
            "summary": "No usable data table was found: %s" % prep.get("reason"),
            "uncertainty": ["No usable data table was found; no statistical result was fabricated."],
            "limitations": ["The input directory did not contain a readable table with at least two columns and three rows."],
            "input_dir": str(input_dir), "artifacts": [], "code_paths": [], "figures": [],
            "report": "report.md", "audit": {"status": "not_run"},
            "analysis": {"design": "none"}, "primary_question": {},
            "cleaning": {}, "fields": [], "descriptive": {},
        }
        fill_contract(result, contract)
        (out_dir / "report.md").write_text(
            "# 统计分析报告：%s\n\n未能加载可用数据表：%s。本报告不编造任何统计量。\n"
            % (case_id, prep.get("reason")), encoding="utf-8")
        result["report"] = "report.md"
        core.write_json(out_dir / "result.json", result)
        core.write_json(out_dir / "logs" / "run_log.json",
                        {"started_utc": started, "elapsed_s": round(time.time() - t0, 3),
                         "status": "failed", "steps": logs})
        if not quiet:
            print("[stat] failed: no usable data table")
        return result

    log("clean", "rows=%d" % len(prep["clean"]["parsed_rows"]))
    clean = prep["clean"]
    rows = clean["rows"]
    columns = clean["columns"]
    cfg = prep["config"]
    fields = prep["fields"]
    alpha = cfg.get("alpha", core.ALPHA)
    seed = cfg.get("seed", core.DEFAULT_SEED)
    design = cfg.get("design")
    pq_outcome = cfg.get("outcome")
    pq_group = cfg.get("group")
    numeric_cols = [f["name"] for f in fields if f.get("analysis_type") == "numeric"]
    numeric_outcomes = [c for c in (cfg.get("outcomes") or []) if c in numeric_cols]

    # primary flags / rows used
    primary_flags: List[Dict[str, Any]] = []
    primary_rows = rows
    alt_rows = rows
    primary_includes_flagged = True
    if design == "independent" and pq_outcome and pq_group:
        primary_flags = collect_outliers(rows, pq_outcome, pq_group, cfg.get("group_order") or [])
        flagged_i = {f["row"] - 1 for f in primary_flags}
        if cfg.get("outlier_policy") == "exclude" and flagged_i:
            primary_rows = [r for i, r in enumerate(rows) if i not in flagged_i]
            primary_includes_flagged = False
            alt_rows = rows
        else:
            primary_rows = rows
            primary_includes_flagged = True
            alt_rows = [r for i, r in enumerate(rows) if i not in flagged_i]
    elif design == "paired" and cfg.get("paired_long"):
        struct = cfg["paired_long"]
        primary_flags = _collect_paired_long_outliers(rows, struct)
        flag_ids = {str(f.get("pair_id")) for f in primary_flags}
        idc = struct["id"]
        if cfg.get("outlier_policy") == "exclude" and flag_ids:
            primary_rows = [r for r in rows if str(r.get(idc)) not in flag_ids]
            primary_includes_flagged = False
            alt_rows = rows
        else:
            primary_rows = rows
            primary_includes_flagged = True
            alt_rows = [r for r in rows if str(r.get(idc)) not in flag_ids]
    elif design == "paired" and len(cfg.get("paired_columns") or []) >= 2:
        c1, c2 = cfg["paired_columns"][:2]
        primary_flags = _collect_paired_outliers(rows, c1, c2)
        flagged_i = {f["row"] - 1 for f in primary_flags}
        if cfg.get("outlier_policy") == "exclude" and flagged_i:
            primary_rows = [r for i, r in enumerate(rows) if i not in flagged_i]
            primary_includes_flagged = False
            alt_rows = rows
        else:
            primary_rows = rows
            primary_includes_flagged = True
            alt_rows = [r for i, r in enumerate(rows) if i not in flagged_i]

    outlier_examples, outlier_summary = collect_outliers_overall(rows, numeric_cols)

    # primary analysis
    primary: Dict[str, Any] = {}
    if design == "independent" and pq_outcome and pq_group:
        log("inference.primary", "%s by %s" % (pq_outcome, pq_group))
        primary = analyze_group(primary_rows, pq_outcome, pq_group, cfg.get("group_order") or [],
                                alpha, seed, detailed=True)
    elif design == "paired" and cfg.get("paired_long"):
        struct = cfg["paired_long"]
        log("inference.primary", "paired long %s (%s x %s)" % (
            struct["outcome"], struct["id"], struct["time"]))
        primary = analyze_paired_long(primary_rows, struct, alpha, seed)
    elif design == "paired" and len(cfg.get("paired_columns") or []) >= 2:
        c1, c2 = cfg["paired_columns"][:2]
        log("inference.primary", "paired %s vs %s" % (c1, c2))
        primary = analyze_paired(primary_rows, c1, c2, alpha, seed)
    elif design == "repeated" and cfg.get("repeated_long"):
        struct = cfg["repeated_long"]
        log("inference.primary", "repeated long %s (%s x %s)" % (
            struct["outcome"], struct["id"], struct["time"]))
        primary = analyze_repeated_long(primary_rows, struct, alpha, seed)
    elif design == "repeated" and len(cfg.get("repeated_columns") or []) >= 3:
        log("inference.primary", "repeated wide %s" % ", ".join(cfg["repeated_columns"]))
        primary = analyze_repeated_wide(primary_rows, cfg["repeated_columns"], alpha, seed)
    elif design == "regression" and pq_outcome and cfg.get("predictors"):
        log("inference.primary", "regression %s ~ %s" % (pq_outcome, ", ".join(cfg["predictors"])))
        primary = analyze_regression(rows, pq_outcome, cfg["predictors"], alpha)
    elif design == "correlation":
        primary = {"mode": "correlation", "n_used": len(rows), "method": "pearson_correlation",
                   "method_reason": "No grouping variable; bivariate association requested.",
                   "assumptions": {"note": "Correlation is exploratory; see correlations."},
                   "inference": {"available": False, "reason": "correlation design"},
                   "effect_sizes": {"primary_effect": None, "value": None, "ci95": None},
                   "pairwise": []}
    else:
        primary = {"mode": "descriptive", "n_used": len(rows), "method": "descriptive_only",
                   "method_reason": "No usable group or paired structure was identified.",
                   "assumptions": {}, "inference": {"available": False, "reason": "descriptive only"},
                   "effect_sizes": {"primary_effect": None, "value": None, "ci95": None},
                   "pairwise": []}

    # sensitivity
    sensitivity: Dict[str, Any] = {"policy": cfg.get("outlier_policy", "flag"),
                                   "n_flagged": len(primary_flags),
                                   "primary_includes_flagged": primary_includes_flagged}
    if primary_flags and design in ("independent", "paired"):
        alt: Dict[str, Any]
        if design == "independent":
            alt = analyze_group(alt_rows, pq_outcome, pq_group, cfg.get("group_order") or [],
                                alpha, seed, detailed=True)
        elif cfg.get("paired_long"):
            alt = analyze_paired_long(alt_rows, cfg["paired_long"], alpha, seed)
        else:
            c1, c2 = cfg["paired_columns"][:2]
            alt = analyze_paired(alt_rows, c1, c2, alpha, seed)
        p_main = (primary.get("inference") or {}).get("p")
        p_alt = (alt.get("inference") or {}).get("p")
        sig_main = bool(p_main is not None and p_main < alpha)
        sig_alt = bool(p_alt is not None and p_alt < alpha)
        if sig_main == sig_alt:
            concl = "剔除/保留被标记异常值后，显著性判断在 alpha=%.3g 下保持一致（%s）。" % (
                alpha, "均显著" if sig_main else "均不显著")
        else:
            concl = "剔除/保留被标记异常值后，显著性判断发生变化（主分析 %s，敏感性 %s）；结论对异常值规则敏感，需人工复核。" % (
                "显著" if sig_main else "不显著", "显著" if sig_alt else "不显著")
        sensitivity.update({"alternative_method": alt.get("method"),
                            "alternative_p": p_alt,
                            "alternative_effect": alt.get("effect_sizes"),
                            "alternative": alt,
                            "conclusion": concl})
    else:
        sensitivity["conclusion"] = "未发现可标记的异常值，或当前设计不做该敏感性分析。"
        sensitivity["alternative"] = None
    log("descriptive")
    descriptive = build_descriptive(prep)
    cleaning = build_cleaning(prep, primary_flags, outlier_summary)
    cleaning["key_conflicts"] = clean.get("key_conflicts", [])
    if cfg.get("paired_long") or cfg.get("repeated_long"):
        cleaning["key_conflicts"] = []
        cleaning["key_conflict_note"] = ("Repeated ids are the expected paired/repeated-measures structure; "
                                         "they are not treated as primary-key conflicts.")

    # all outcome tests (exploratory) for independent design
    all_tests: List[Dict[str, Any]] = []
    if design == "independent" and pq_group:
        for c in numeric_outcomes:
            if c == pq_outcome:
                res = primary
            else:
                res = analyze_group(rows, c, pq_group, cfg.get("group_order") or [], alpha, seed,
                                    detailed=False)
            compact = _compact_group_result(res, alpha)
            compact["is_primary"] = bool(c == pq_outcome)
            compact["unit"] = next((f.get("unit") for f in fields if f.get("name") == c), None)
            all_tests.append(compact)

    # correlations and categorical associations
    corr_cols = [c for c in numeric_cols if c != pq_group]
    correlations = analyze_correlations(rows, corr_cols, alpha, detailed=True)
    cat_cols = [f["name"] for f in fields if f.get("analysis_type") == "categorical"]
    associations = analyze_associations(rows, cat_cols, alpha) if len(cat_cols) >= 2 else []
    if design == "correlation" and correlations.get("pairs"):
        top = correlations["pairs"][0]
        primary["correlation"] = top
        primary["method"] = "pearson_correlation"
        primary["method_reason"] = "Exploratory bivariate correlation (no grouping structure)."
        primary["effect_sizes"] = {"primary_effect": "pearson_r", "value": top.get("pearson_r"),
                                   "ci95": top.get("pearson_ci95"),
                                   "definition": "Pearson product-moment correlation.",
                                   "method": "Pearson r with Fisher-z CI",
                                   "direction": "positive/negative association"}
        primary["inference"] = {"available": False, "reason": "correlation design; see correlations"}
    if design == "association" and associations:
        top = min(associations, key=lambda a: a.get("p") if a.get("p") is not None else 1.0)
        eff = top.get("effect_sizes") or {}
        primary = {
            "mode": "association", "vars": [top.get("var1"), top.get("var2")],
            "n_used": top.get("n"), "method": top.get("method"),
            "method_reason": "Categorical association design: test selected from the contingency table "
                             "(Pearson chi-square; sparse 2x2 uses Fisher exact) with effect sizes.",
            "assumptions": {"note": "Association design on two categorical variables; expected counts and "
                                    "small-cell warnings are reported.",
                            "small_cell_warning": top.get("small_cell_warning"),
                            "expected_min": top.get("expected_min")},
            "inference": {"available": True, "method": top.get("method"),
                          "method_label": top.get("method"), "statistic": top.get("statistic"),
                          "df": top.get("df"), "p": top.get("p")},
            "effect_sizes": {
                "primary_effect": "odds_ratio",
                "value": eff.get("odds_ratio"), "ci95": eff.get("odds_ratio_ci95"),
                "odds_ratio": eff.get("odds_ratio"), "odds_ratio_ci95": eff.get("odds_ratio_ci95"),
                "risk_ratio": eff.get("risk_ratio"), "risk_ratio_ci95": eff.get("risk_ratio_ci95"),
                "cramers_v": eff.get("cramers_v"), "cramers_v_ci95": top.get("cramers_v_ci95"),
                "comparison": eff.get("comparison"),
                "definition": "2x2 odds ratio and risk ratio with 95% CIs (Haldane-Anscombe 0.5 if a zero cell); Cramér's V for overall association.",
                "method": eff.get("ci_method"),
                "direction": eff.get("comparison"),
            },
            "confidence_intervals": {"odds_ratio": eff.get("odds_ratio_ci95"),
                                     "risk_ratio": eff.get("risk_ratio_ci95"),
                                     "cramers_v": top.get("cramers_v_ci95")},
            "pairwise": [],
            "association": top,
        }

    log("figures")
    figures, chart_selection, captions = build_figures(prep, primary_rows, primary, correlations, out_dir)

    # write data artifacts
    fields_csv = []
    for f in fields:
        fields_csv.append({k: f.get(k) for k in (
            "name", "normalized_name", "role", "analysis_type", "declared_type",
            "sqlite_declared_type", "unit", "unit_source", "description", "n_nonmissing",
            "n_missing", "missing_rate", "n_unique", "stored_as_text_for_numeric",
            "sample_values")})
    field_cols = ["name", "normalized_name", "role", "analysis_type", "declared_type",
                  "sqlite_declared_type", "unit", "unit_source", "description", "n_nonmissing",
                  "n_missing", "missing_rate", "n_unique", "stored_as_text_for_numeric",
                  "sample_values"]
    core.write_csv(out_dir / "data" / "fields.csv", field_cols, fields_csv)
    core.write_json(out_dir / "data" / "data_dictionary.json",
                    {"fields": fields, "units": cfg.get("units", {})})
    db_schema = {"databases": prep["candidates"].get("sqlite_infos", []),
                 "chosen": prep["candidate"].get("sqlite"),
                 "note": "declared_type is SQLite's declared type; analysis_type is the type used after parsing."}
    core.write_json(out_dir / "data" / "database_schema.json", db_schema)
    clean_fields = columns
    core.write_csv(out_dir / "data" / "clean_data.csv", clean_fields,
                   [{c: r.get(c) for c in clean_fields} for r in rows])
    core.write_csv(out_dir / "cleaning" / "row_map.csv",
                   ["row", "outcome", "kept_row", "reason"], clean["row_map"])
    core.write_csv(out_dir / "cleaning" / "duplicate_groups.csv",
                   ["rows", "n", "kept_row"],
                   [{"rows": ";".join(str(x) for x in g["rows"]), "n": g["n"],
                     "kept_row": g["kept_row"]} for g in cleaning["duplicate_groups"]])
    core.write_json(out_dir / "cleaning" / "key_conflicts.json", cleaning.get("key_conflicts", []))
    core.write_csv(out_dir / "cleaning" / "outlier_flags.csv",
                   ["row", "column", "group", "value", "tukey_low", "tukey_high",
                    "modified_z", "flag_reason"],
                   [{"modified_z": f.get("modified_z")} | f for f in primary_flags])
    core.write_json(out_dir / "cleaning" / "cleaning_report.json", cleaning)
    _write_descriptive_csvs(out_dir, descriptive)
    _write_pairwise_csv(out_dir, primary)
    core.write_json(out_dir / "analysis" / "descriptive.json", descriptive)
    core.write_json(out_dir / "analysis" / "primary_inference.json", primary)
    core.write_json(out_dir / "analysis" / "all_group_tests.json",
                    {"note": "One overall test per numeric outcome against the primary group; exploratory, no cross-outcome correction.",
                     "tests": all_tests})
    core.write_json(out_dir / "analysis" / "correlations.json", correlations)
    core.write_json(out_dir / "analysis" / "associations.json", associations)
    core.write_json(out_dir / "analysis" / "sensitivity.json", sensitivity)
    spec_clean = {k: v for k, v in cfg.items() if k != "task_blob"}
    core.write_json(out_dir / "analysis" / "spec_resolved.json", spec_clean)

    # code bundle / provenance
    src_dir = Path(__file__).resolve().parent
    input_files = prep["candidates"]["files"]
    raw_copied, input_hashes, raw_skipped = _copy_raw_snapshot(Path(input_dir), out_dir, input_files)
    script_hashes = {}
    for name in ("stat_core.py", "stat_analysis.py", "run_analysis.py", "stat_inspect.py", "stat_audit.py"):
        p = src_dir / name
        if p.exists():
            script_hashes[name] = core.sha256_file(p)
    env = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "optional_dependencies": _optional_versions(),
        "skill_version": VERSION,
        "random_seed": seed,
        "network_used": False,
        "generated_at_utc": core.now_utc(),
        "script_hashes": script_hashes,
    }
    code_paths = _copy_code_bundle(src_dir, out_dir, cfg, env)
    provenance = dict(env)
    source_rel = None
    source_hash = None
    try:
        source_rel = Path(prep["candidate"].get("source_path", "")).resolve().relative_to(
            Path(input_dir).resolve()).as_posix()
        source_hash = input_hashes.get(source_rel)
    except Exception:
        source_rel = prep["candidate"].get("source_name")
        source_hash = input_hashes.get(source_rel) if source_rel else None
    provenance.update({
        "input_dir": str(input_dir), "input_hashes": input_hashes,
        "raw_snapshot_files": raw_copied, "raw_snapshot_skipped": raw_skipped,
        "case_file": prep.get("case_meta"), "task_file": prep.get("task_meta"),
        "data_version": {"source": source_rel, "table": prep["candidate"].get("table"),
                         "sha256": source_hash},
        "summary": {"rows_input": len(clean["parsed_rows"]), "rows_analyzed": len(rows),
                    "duplicates_removed": clean["duplicate_rows_removed"]},
        "software": {"python": platform.python_version(), "stdlib_only_required": True},
    })
    core.write_json(out_dir / "provenance.json", provenance)

    # build result
    data_meta = {
        "source_name": prep["candidate"].get("source_name"),
        "source_path": prep["candidate"].get("source_path"),
        "table": prep["candidate"].get("table"),
        "source_type": "sqlite" if prep["candidate"].get("sqlite") else prep["candidate"].get("encoding", "tabular"),
        "rows_input": len(clean["parsed_rows"]),
        "rows_cleaned": len(rows),
        "rows_analyzed": len(rows),
        "columns": columns,
        "sqlite": bool(prep["candidate"].get("sqlite")),
        "encoding": prep["candidate"].get("encoding"),
        "delimiter": prep["candidate"].get("delimiter"),
        "selection": prep.get("selection"),
        "problems": prep["candidates"].get("problems", []),
        "input_files": [{"relative": f["relative"], "size": f["size"]} for f in input_files],
    }
    data_meta["version"] = provenance.get("data_version")
    primary_question = {
        "outcome": pq_outcome, "group": pq_group, "design": design,
        "paired_columns": cfg.get("paired_columns") or [],
        "paired_long": cfg.get("paired_long"),
        "repeated_long": cfg.get("repeated_long"),
        "repeated_columns": cfg.get("repeated_columns") or [],
        "predictors": cfg.get("predictors") or [],
        "group_levels": cfg.get("group_levels") or [],
        "alpha": alpha, "multiple_comparison": cfg.get("multiple_comparison"),
    }
    if design in ("independent", "paired", "repeated", "regression"):
        status = "complete" if (primary.get("inference") or {}).get("available") else "partial"
    elif design == "correlation":
        pairs = correlations.get("pairs") or []
        status = "complete" if (pairs and any(p.get("inference_available") for p in pairs)) else "partial"
    elif design == "association":
        status = "complete" if associations else "partial"
    else:
        status = "complete" if descriptive.get("overall") else "partial"
    if not figures:
        status = "partial"
    if not (primary.get("inference") or {}).get("available") and design in (
            "independent", "paired", "repeated", "regression"):
        status = "partial"

    uncertainty: List[str] = []
    for note in cfg.get("notes", []):
        uncertainty.append(note)
    task_blob = cfg.get("task_blob") or ""
    if pq_group and _mention_score(task_blob, pq_group)[0] == 0:
        uncertainty.append("Grouping variable was selected automatically (not named in the task text); verify it matches the task's grouping definition.")
    if pq_outcome and _mention_score(task_blob, pq_outcome)[0] == 0:
        uncertainty.append("Primary outcome was selected automatically (not named in the task text); all numeric outcomes are reported in analysis/all_group_tests.json.")
    if cleaning.get("high_missing_columns"):
        uncertainty.append("Columns with >50% missing values: " + ", ".join(cleaning["high_missing_columns"]))
    if cleaning.get("key_conflicts"):
        uncertainty.append("Primary-key conflicts exist; conflicting rows are kept and must be reviewed manually.")
    if cleaning.get("type_issues"):
        uncertainty.append("Some numeric fields were stored as text in the source; parsed values were used and type issues are reported.")
    if not any(f.get("unit") for f in fields if f.get("analysis_type") == "numeric"):
        uncertainty.append("No measurement units were supplied for numeric fields; no units were invented.")
    if primary_flags:
        uncertainty.append("Outlier flags use group-specific Tukey 1.5 x IQR and/or modified z; see sensitivity analysis.")
    if prep["candidates"].get("problems"):
        uncertainty.append("Some input files could not be parsed; see data.problems.")
    if not (primary.get("assumptions") or {}).get("all_groups_normal", False) and design == "independent":
        uncertainty.append("Normality was rejected or not assessable for at least one group; the distribution-free method was used.")
    if design in ("independent", "paired", "repeated", "regression") and \
            not (primary.get("inference") or {}).get("available"):
        uncertainty.append("Primary inference was not performed (cannot test): " +
                           str(primary.get("method_reason") or "see primary_analysis"))
    if design == "regression":
        uncertainty.append("Regression is an association model; residual diagnostics and VIF are reported, "
                           "but linearity still relies on the scatterplot and residual check, and no causal claim is made.")
    if design == "repeated":
        uncertainty.append("Repeated-measures analysis uses Friedman/Kendall's W and paired Wilcoxon post-hoc "
                           "tests; a parametric repeated-measures ANOVA with sphericity was not assumed.")
    if design == "paired" and cfg.get("paired_long"):
        uncertainty.append("Long-format paired structure was detected from repeated ids over %s; complete pairs "
                           "only were analyzed and incomplete blocks were dropped."
                           % (cfg["paired_long"].get("time")))
    limitations = [
        "Observational / supplied table data only: randomization and causal identification are not assumed.",
        "Missing data are handled by available-case analysis; no imputation is performed, so estimates may be biased if missingness is informative.",
        "Outlier flags are data-driven; changing the flag/exclude/keep policy can change results, as shown in the sensitivity analysis where applicable.",
        "Only the primary family of pairwise tests is Holm-corrected; other outcomes, correlations and associations are exploratory.",
        "Units and group semantics depend on the supplied data dictionary/task; fields without units are reported as not supplied.",
        "Statistical significance is not the same as practical or causal importance.",
    ]
    limitations.extend(
        ["Group/outcome selection is automatic; verify the task mapping."] if any("automatically" in u for u in uncertainty) else [])
    method_summary = {
        "cleaning": "Exact/near-exact duplicate removal (row-level), missing tokens/sentinels/below-detection values classified and never coerced to 0, available-case handling, no imputation, Tukey + modified-z outlier flags.",
        "descriptive": "n, mean, sample SD, SEM, median, type-7 quartiles, min/max, skewness, excess kurtosis, mean 95% CI.",
        "assumptions": "Shapiro-Wilk (n<3 not run; n>5000 warning only) when SciPy is available; otherwise D'Agostino-Pearson K^2 with n>=8. Levene/Brown-Forsythe (median-centered) for equal variances; paired differences tested for normality.",
        "inference": "Design first: independent 2 groups (Student/Welch t or Mann-Whitney U), 3+ groups (one-way/Welch ANOVA or Kruskal-Wallis, never pairwise t-tests as the primary test), paired 2 levels in wide or long id x time form (paired t or Wilcoxon), repeated measures >=3 (Friedman), correlation (Pearson/Spearman with linearity check), regression (OLS with coefficient CIs and diagnostics).",
        "effect_sizes": "Hedges' g, rank-biserial + Hodges-Lehmann, eta^2/omega^2, epsilon^2, Cohen's d_z, matched-pairs rank-biserial, Kendall's W, R^2, OR/RR, Cramer's V; effect-specific CIs where available.",
        "confidence_intervals": "t-based mean-difference/coefficient CIs; bootstrap percentile CIs for rank/eta/omega/epsilon/Kendall effects; Fisher-z CI for Pearson r; Woolf/Katz log CIs for OR/RR.",
        "multiple_comparison": "Holm step-down within the primary pairwise family; raw p and p(Holm) are both reported.",
        "software": "Pure Python standard library; SciPy optional (Shapiro-Wilk only).",
    }
    result: Dict[str, Any] = {
        "case_id": case_id,
        "status": status,
        "summary": _summary_sentence(primary, cfg),
        "primary_question": primary_question,
        "data": data_meta,
        "cleaning": cleaning,
        "fields": fields,
        "units": cfg.get("units", {}),
        "data_dictionary": {"fields": fields, "database_schema": db_schema},
        "database_schema": db_schema,
        "descriptive": descriptive,
        "primary_analysis": primary,
        "assumptions": primary.get("assumptions", {}),
        "inference": primary.get("inference", {}),
        "effect_sizes": primary.get("effect_sizes", {}),
        "confidence_intervals": primary.get("confidence_intervals", {}),
        "sensitivity": sensitivity,
        "correlations": correlations,
        "associations": associations,
        "all_group_tests": all_tests,
        "figures": figures,
        "figure_files": [f["path"] for f in figures],
        "charts": chart_selection,
        "code_paths": code_paths,
        "code": code_paths,
        "code_manifest": {"source_scripts": script_hashes, "copied": code_paths},
        "report": "report.md",
        "report_path": "report.md",
        "cleaned_data": "data/clean_data.csv",
        "cleaned_data_path": "data/clean_data.csv",
        "cleaning_report_path": "cleaning/cleaning_report.json",
        "descriptive_path": "analysis/descriptive.json",
        "inference_path": "analysis/primary_inference.json",
        "sample_size": {
            "rows_input": len(clean["parsed_rows"]),
            "rows_cleaned": len(rows),
            "rows_analyzed": len(rows),
            "primary_n": (primary.get("n_pairs") if design == "paired" else
                          primary.get("n_blocks") if design == "repeated" else
                          (correlations.get("pairs") or [{}])[0].get("n") if design == "correlation" else
                          primary.get("n_used")),
            "rows_excluded_from_primary": (
                max(0, len(rows) - int(primary.get("n_pairs"))) if design == "paired" and
                primary.get("n_pairs") is not None else
                max(0, len(rows) - int(primary.get("n_blocks"))) if design == "repeated" and
                primary.get("n_blocks") is not None else
                max(0, len(rows) - int(primary.get("n_used"))) if primary.get("n_used") is not None else None),
            "groups": {g["label"]: g["n"] for g in primary.get("groups", [])} if primary.get("groups") else {},
        },
        "method": primary.get("method"),
        "methods": method_summary,
        "rules": {
            "duplicate_policy": cfg.get("duplicate_policy", "drop_exact"),
            "outlier_policy": cfg.get("outlier_policy", "flag"),
            "missing_policy": "available_case_no_imputation",
            "normality_test": "Shapiro-Wilk (n<3 not run; n>5000 warning only); D'Agostino-Pearson K^2 fallback",
            "variance_test": "Levene/Brown-Forsythe (median-centered)",
            "small_n_rule": "n<5: descriptive statistics only, no inference",
            "multiple_comparison": cfg.get("multiple_comparison", "holm"),
            "alpha": alpha,
            "seed": seed,
        },
        "quality_checks": {},
        "uncertainty": uncertainty,
        "limitations": limitations,
        "findings": [],
        "conclusion": _primary_conclusion(primary, alpha),
        "artifacts": [],
        "provenance": provenance,
        "raw_snapshot_paths": raw_copied,
        "input": {"input_dir": str(input_dir), "files": [f["relative"] for f in input_files]},
        "output_contract": contract,
        "contract_fields": [],
        "contract_fill": {},
        "audit": {"status": "not_run"},
        "run": {"started_utc": started, "elapsed_s": None, "skill_version": VERSION},
        "analysis": {k: v for k, v in cfg.items() if k != "task_blob"},
        "p_values": {
            "primary": (primary.get("inference") or {}).get("p"),
            "pairwise_holm": [r.get("p_holm") for r in primary.get("pairwise", [])],
        },
        "statistics": {
            "primary": primary,
            "sample_size": {"rows_input": len(clean["parsed_rows"]), "rows_analyzed": len(rows)},
            "descriptive_overall": descriptive.get("overall", {}),
            "note": "See primary_analysis, descriptive and all_group_tests for full results.",
        },
    }
    # Broad, explicit aliases for common output-contract field names.  These are
    # pointers/metadata only; they do not change the analysis.
    result.update({
        "cleaned_table": "data/clean_data.csv",
        "database_fields": fields,
        "field_metadata": fields,
        "quality_report": cleaning,
        "assumption_checks": primary.get("assumptions", {}),
        "effect_size": primary.get("effect_sizes", {}),
        "confidence_interval": primary.get("confidence_intervals", {}),
        "statistical_results": {
            "primary": primary,
            "all_group_tests": all_tests,
            "correlations": correlations,
        },
        "evidence_paths": ["data/raw_snapshot", "cleaning", "analysis", "figures",
                           "code", "logs", "provenance.json", "audit_report.json"],
    })
    result["findings"] = _build_findings(result)
    # contract fill is done before internal checks because checks verify contract presence
    if contract:
        fill_contract(result, contract)
    # artifacts
    artifacts = []
    always_planned = {"result.json", "report.md", "logs/run_log.json",
                      "logs/change_log.jsonl"}
    for rel in ("result.json", "report.md", "provenance.json", "data/clean_data.csv",
                "data/fields.csv", "data/data_dictionary.json", "data/database_schema.json",
                "cleaning/cleaning_report.json", "cleaning/row_map.csv",
                "cleaning/duplicate_groups.csv", "cleaning/outlier_flags.csv",
                "analysis/spec_resolved.json", "analysis/descriptive.json",
                "analysis/descriptive_overall.csv", "analysis/descriptive_by_group.csv",
                "analysis/primary_inference.json", "analysis/all_group_tests.json",
                "analysis/correlations.json", "analysis/associations.json",
                "analysis/sensitivity.json", "analysis/pairwise.csv",
                "figures/chart_selection.json", "figures/captions.md",
                "logs/run_log.json", "logs/change_log.jsonl") + tuple(code_paths) + tuple(f["path"] for f in figures):
        if (rel in always_planned or (out_dir / rel).exists()) and rel not in artifacts:
            artifacts.append(rel)
    result["artifacts"] = artifacts
    # internal checks
    result["quality_checks"] = _internal_checks(result, out_dir, result.get("contract_fields", []))
    result["report"] = "report.md"
    # write report from the result (without internal audit)
    report_md = build_report(result)
    (out_dir / "report.md").write_text(report_md, encoding="utf-8")
    # add report to artifacts if missing
    if "report.md" not in result["artifacts"]:
        result["artifacts"].insert(1, "report.md")
    # update summary / elapsed
    result["summary"] = _summary_sentence(primary, cfg)
    result["run"]["elapsed_s"] = round(time.time() - t0, 3)
    # logs
    logs.append({"time_utc": core.now_utc(), "step": "done", "detail": "status=%s" % status})
    core.write_json(out_dir / "logs" / "run_log.json",
                    {"started_utc": started, "elapsed_s": round(time.time() - t0, 3),
                     "status": status, "steps": logs, "warnings": uncertainty})
    # change log
    changes = []
    for g in cleaning.get("duplicate_groups", []):
        changes.append({"action": "drop_duplicate_rows", "rows": g["rows"], "kept_row": g["kept_row"]})
    for f in primary_flags:
        changes.append({"action": "flag_outlier", "row": f["row"], "column": f["column"],
                        "value": f["value"]})
    with open(out_dir / "logs" / "change_log.jsonl", "w", encoding="utf-8") as fh:
        for ch in changes:
            fh.write(json.dumps(ch, ensure_ascii=False) + "\n")
    if "logs/change_log.jsonl" not in result["artifacts"]:
        result["artifacts"].append("logs/change_log.jsonl")
    # result.json after report/artifacts
    core.write_json(out_dir / "result.json", result)
    if not quiet:
        print("[stat] done status=%s rows=%d -> %d figures=%d" % (
            status, len(clean["parsed_rows"]), len(rows), len(figures)))
    return result


def config_has_explicit(spec: Dict[str, Any], key: str, chosen: Any, case: Dict[str, Any]) -> bool:
    if chosen is None:
        return False
    explicit = spec.get(key) or spec.get(key + "_column") or spec.get(key + "_col")
    primary = spec.get("primary") if isinstance(spec.get("primary"), dict) else {}
    explicit = explicit or primary.get(key)
    if not explicit and isinstance(case, dict):
        explicit = case.get(key) or case.get(key + "_column")
    if not explicit:
        return False
    return core.normalize_name(explicit) == core.normalize_name(chosen)


def _self_test() -> int:
    failures = []
    def check(name: str, cond: bool, detail: str = "") -> None:
        if not cond:
            failures.append(name + ((": " + detail) if detail else ""))
    rows = []
    for g, shift in (("A", 0.0), ("B", 2.0), ("C", -1.0)):
        for i in range(12):
            rows.append({"group": g, "value": 10.0 + shift + (i % 4) * 0.3 + (0.1 * i),
                         "pair_a": 20.0 + i, "pair_b": 19.0 + i + 0.4 * (i % 3)})
    cfg = {"outcome": "value", "group": "group", "group_order": ["A", "B", "C"],
           "alpha": 0.05, "seed": 1, "design": "independent", "outcomes": ["value"],
           "paired_columns": [], "outlier_policy": "flag", "duplicate_policy": "drop_exact",
           "multiple_comparison": "holm", "units": {"value": "mg/L"}, "notes": []}
    res = analyze_group(rows, "value", "group", ["A", "B", "C"], 0.05, 1, detailed=True)
    check("three_group_method", res["method"] in ("oneway_anova", "kruskal_wallis", "welch_anova"), str(res["method"]))
    check("three_group_effect", res.get("effect_sizes", {}).get("value") is not None)
    check("es_n", res.get("n_used") == 36)
    paired = analyze_paired(rows, "pair_a", "pair_b", 0.05, 1)
    check("paired", paired["mode"] == "paired" and paired.get("n_pairs") == 36)
    # p-value formatting: 3 significant digits or <0.001
    check("p_format", _fmt_p_frac(0.0009) == "<0.001" and _fmt_p_frac(0.012345) == "0.0123"
          and _fmt_p_frac(0.123456) == "0.123" and _fmt_p(0.0009) == "p < 0.001")
    # long-format paired: same id measured twice
    long_rows = []
    for i in range(10):
        long_rows.append({"subject_id": "S%02d" % i, "time": "pre",
                          "value": 10 + i * 0.5 + (i % 3) * 0.1})
        long_rows.append({"subject_id": "S%02d" % i, "time": "post",
                          "value": 11 + i * 0.5 + (i % 2) * 0.2})
    pl = analyze_paired_long(long_rows, {"id": "subject_id", "time": "time", "levels": ["pre", "post"],
                                         "outcome": "value", "n_blocks": 10}, 0.05, 1)
    check("paired_long", pl["mode"] == "paired" and pl.get("n_pairs") == 10
          and pl.get("source") == "long", str(pl.get("method")))
    # repeated measures: same id measured at 3 timepoints -> Friedman
    rep_rows = []
    for i in range(10):
        for j, t in enumerate(("T0", "T1", "T2")):
            rep_rows.append({"subject_id": "R%02d" % i, "timepoint": t, "value": 10 + i * 0.2 + j})
    rep = analyze_repeated_long(rep_rows, {"id": "subject_id", "time": "timepoint",
                                           "levels": ["T0", "T1", "T2"], "outcome": "value",
                                           "n_blocks": 10}, 0.05, 1)
    check("repeated_long", rep.get("method") == "friedman" and rep.get("n_blocks") == 10
          and bool(rep.get("pairwise")), str(rep.get("method")))
    # small n<5: descriptive only, no inference
    small_rows = ([{"g": "A", "v": float(i)} for i in range(4)] +
                  [{"g": "B", "v": float(i + 10)} for i in range(4)])
    sr = analyze_group(small_rows, "v", "g", ["A", "B"], 0.05, 1)
    check("small_n_no_inference", sr["method"] == "insufficient"
          and not (sr.get("inference") or {}).get("available"))
    # regression: coefficients, CI, R^2, VIF, residual/BP diagnostics
    reg_rows = [{"x": float(i), "z": float(i % 5),
                 "y": 2.0 + 3.0 * i + (i % 3) * 0.1} for i in range(20)]
    rr = analyze_regression(reg_rows, "y", ["x", "z"], 0.05)
    check("regression", rr.get("method") == "ols_regression"
          and rr["effect_sizes"].get("value") is not None
          and len(rr.get("coefficients", {}).get("terms", [])) == 2
          and all(t.get("ci95") and t["ci95"][0] is not None
                  for t in rr["coefficients"]["terms"]), str(rr.get("method_reason"))[:80])
    # figure smoke test
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        out = Path(td)
        groups = make_groups(rows, "value", "group", ["A", "B", "C"])
        fig = boxplot_svg(out / "box.svg", "value", "mg/L", groups, "test", 0.05)
        check("boxplot", (out / "box.svg").exists() and fig["groups"] == 3)
        ET.parse(out / "box.svg")
        fig2 = histograms_svg(out / "hist.svg", groups, "value", "mg/L")
        check("histograms", (out / "hist.svg").exists())
        ET.parse(out / "hist.svg")
    if failures:
        print("SELF-TEST FAIL stat_analysis %d" % len(failures))
        for f in failures:
            print("  - " + f)
        return 1
    print("SELF-TEST OK stat_analysis %s" % VERSION)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="stat_analysis: analysis, SVG figures and report builder")
    ap.add_argument("--self-test", action="store_true", help="run built-in tests and exit")
    ap.add_argument("--version", action="store_true", help="print version and exit")
    args = ap.parse_args(argv)
    if args.version:
        print(VERSION)
        return 0
    if args.self_test:
        return _self_test()
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
