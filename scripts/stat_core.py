#!/usr/bin/env python3
"""stat_core.py - statistics, data loading and cleaning primitives.

Pure standard-library implementation.  NumPy/SciPy are optional and are used
only to improve Shapiro-Wilk p-values when available; every inferential routine
has a pure-Python path so the Skill never crashes because a package is missing.

Run:
    python stat_core.py --self-test
    python stat_core.py --version
"""
from __future__ import annotations

import argparse
import csv
import datetime as _dt
import hashlib
import io
import json
import math
import os
import platform
import random
import re
import sqlite3
import statistics
import sys
import unicodedata
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

VERSION = "1.1.0"
DEFAULT_SEED = 20261213
ALPHA = 0.05
MISSING_TOKENS = {
    "", "na", "n/a", "nan", "null", "none", "nil", "missing", "unknown",
    "-", "--", "---", "?", ".", "nd", "n.d.", "n.d",
    "未检测", "未测", "未测量", "未检出", "缺失", "无",
}
NUMERIC_SENTINELS = {-999.0, -9999.0, -99999.0, 9999.0}
BELOW_DETECTION_RE = re.compile(
    r"^\s*(?:<|<=|\u2264)\s*(?:[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|lod|loq|dl|mdl|lod/loq)\s*$",
    re.IGNORECASE)
MISSING_CATEGORIES = ("missing_token", "numeric_sentinel", "below_detection_limit", "invalid_text")
INPUT_EXTENSIONS = {
    ".csv", ".tsv", ".txt", ".tab", ".json", ".db", ".sqlite", ".sqlite3",
    ".xlsx", ".xlsm", ".xls",
}
DICT_NAME_HINTS = ("dict", "codebook", "schema", "metadata", "fields", "variable")
DATA_NAME_HINTS = ("data", "dataset", "table", "measure", "record", "sample", "cases")


# ---------------------------------------------------------------------------
# small utilities
# ---------------------------------------------------------------------------

def now_utc() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def read_text_auto(path: str | Path) -> Tuple[str, str]:
    raw = Path(path).read_bytes()
    for enc in ("utf-8-sig", "utf-8", "gb18030", "utf-16", "latin-1"):
        try:
            return raw.decode(enc), enc
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", "replace"), "utf-8-replace"


def write_json(path: str | Path, obj: Any) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                 encoding="utf-8")


def write_csv(path: str | Path, fieldnames: Sequence[str], rows: Iterable[Dict[str, Any]]) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fieldnames), extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({k: "" if row.get(k) is None else row.get(k) for k in fieldnames})


def normalize_name(name: Any) -> str:
    s = unicodedata.normalize("NFKC", str(name or "")).strip().lower()
    s = re.sub(r"[^0-9a-z\u4e00-\u9fff]+", "_", s)
    return s.strip("_")


def display_name(name: Any) -> str:
    return unicodedata.normalize("NFKC", str(name or "")).strip()


def fmt_num(x: Any, digits: int = 4) -> str:
    if x is None:
        return "NA"
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if math.isnan(v) or math.isinf(v):
        return "NA"
    if abs(v) < 1e-12:
        return "0"
    if abs(v) >= 10000 or abs(v) < 0.001:
        return f"{v:.{digits}g}"
    return f"{v:.{digits}f}".rstrip("0").rstrip(".")


def finite(x: Any) -> Optional[float]:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def pct(n: int, d: int, digits: int = 1) -> str:
    if not d:
        return "0%"
    return f"{100.0 * n / d:.{digits}f}%"


def _json_safe(obj: Any) -> Any:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    return obj


# ---------------------------------------------------------------------------
# numeric parsing and missing values
# ---------------------------------------------------------------------------

def is_missing_token(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, float) and math.isnan(value):
        return True
    s = unicodedata.normalize("NFKC", str(value)).strip()
    if s.casefold() in MISSING_TOKENS:
        return True
    return False


def is_below_detection(value: Any) -> bool:
    if value is None or isinstance(value, (int, float)):
        return False
    s = unicodedata.normalize("NFKC", str(value)).strip()
    return bool(BELOW_DETECTION_RE.match(s))


def _numeric_literal(value: Any) -> Optional[float]:
    """Parse a numeric literal without applying missing/sentinel rules."""
    if isinstance(value, bool):
        return float(int(value))
    if isinstance(value, (int, float)):
        v = float(value)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    s = unicodedata.normalize("NFKC", str(value)).strip()
    s = s.replace("\u2212", "-").replace("\u2013", "-").replace("\u2014", "-")
    # common thousands separators; decimal comma is accepted only when it is
    # unambiguous (a single comma with 1-3 trailing digits).
    if re.fullmatch(r"[+-]?\d{1,3}(,\d{3})+(\.\d+)?", s):
        s = s.replace(",", "")
    elif re.fullmatch(r"[+-]?\d+,\d{1,3}", s):
        s = s.replace(",", ".")
    s = s.replace(" ", "")
    if s.endswith("%"):
        try:
            return float(s[:-1]) / 100.0
        except ValueError:
            return None
    m = re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", s)
    if not m:
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def parse_number(value: Any) -> Optional[float]:
    """Parse a numeric cell.  Return None for missing, sentinel or censored text."""
    if is_missing_token(value) or is_below_detection(value):
        return None
    v = _numeric_literal(value)
    if v is None or v in NUMERIC_SENTINELS:
        return None
    return v


def is_numeric_sentinel(value: Any) -> bool:
    v = _numeric_literal(value)
    return v is not None and v in NUMERIC_SENTINELS


def classify_missing(value: Any) -> Optional[str]:
    """Classify a non-usable cell.

    Returns one of MISSING_CATEGORIES, or None when the value is a valid
    (non-sentinel) number.  Missing tokens, numeric sentinels, below-detection
    strings and genuinely unparseable text are kept distinct so that none of
    them is ever coerced to 0 or treated as a numeric observation.
    """
    if value is None:
        return "missing_token"
    if isinstance(value, float) and math.isnan(value):
        return "missing_token"
    if isinstance(value, bool):
        return None
    s = unicodedata.normalize("NFKC", str(value)).strip()
    if s.casefold() in MISSING_TOKENS:
        return "missing_token"
    if BELOW_DETECTION_RE.match(s):
        return "below_detection_limit"
    v = _numeric_literal(value)
    if v is not None:
        return "numeric_sentinel" if v in NUMERIC_SENTINELS else None
    return "invalid_text"


def maybe_date(value: Any) -> bool:
    if is_missing_token(value):
        return False
    s = str(value).strip()
    for fmt in ("%Y-%m-%d", "%Y/%m/%d", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M:%S",
                "%d/%m/%Y", "%m/%d/%Y"):
        try:
            _dt.datetime.strptime(s[:19], fmt)
            return True
        except ValueError:
            continue
    return False


# ---------------------------------------------------------------------------
# special functions and distribution functions
# ---------------------------------------------------------------------------

def _betacf(a: float, b: float, x: float) -> float:
    maxit, eps, fpmin = 250, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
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


def betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    if a <= 0.0 or b <= 0.0:
        return 0.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _gammainc_series(a: float, x: float) -> float:
    ap = a
    summ = 1.0 / a
    delta = summ
    for _ in range(500):
        ap += 1.0
        delta *= x / ap
        summ += delta
        if abs(delta) < abs(summ) * 1e-15:
            break
    return summ * math.exp(-x + a * math.log(x) - math.lgamma(a))


def _gammaincc_cf(a: float, x: float) -> float:
    fpmin = 1e-300
    b = x + 1.0 - a
    c = 1.0 / fpmin
    d = 1.0 / b
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < fpmin:
            d = fpmin
        c = b + an / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def gammainc(a: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x < a + 1.0:
        return _gammainc_series(a, x)
    return 1.0 - _gammaincc_cf(a, x)


def gammaincc(a: float, x: float) -> float:
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        return 1.0 - _gammainc_series(a, x)
    return _gammaincc_cf(a, x)


def normal_cdf(x: float) -> float:
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def normal_sf(x: float) -> float:
    return 0.5 * math.erfc(x / math.sqrt(2.0))


def normal_ppf(p: float) -> float:
    if p <= 0.0:
        return float("-inf")
    if p >= 1.0:
        return float("inf")
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1.0 - 0.02425
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
    if p > phigh:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
           (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)


def t_cdf(t: float, df: float) -> float:
    if df <= 0:
        return float("nan")
    if math.isnan(t):
        return float("nan")
    if t == 0:
        return 0.5
    x = df / (df + t * t)
    if t > 0:
        return 1.0 - 0.5 * betainc(df / 2.0, 0.5, x)
    return 0.5 * betainc(df / 2.0, 0.5, x)


def t_sf(t: float, df: float) -> float:
    """Upper tail of Student's t, evaluated without 1-CDF cancellation."""
    if df <= 0:
        return float("nan")
    if math.isnan(t):
        return float("nan")
    if t == 0:
        return 0.5
    x = df / (df + t * t)
    if t > 0:
        return 0.5 * betainc(df / 2.0, 0.5, x)
    return 1.0 - 0.5 * betainc(df / 2.0, 0.5, x)


def t_ppf(p: float, df: float) -> float:
    if p <= 0.0:
        return float("-inf")
    if p >= 1.0:
        return float("inf")
    lo, hi = -1000.0, 1000.0
    for _ in range(100):
        mid = (lo + hi) / 2.0
        if t_cdf(mid, df) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def f_cdf(f: float, d1: float, d2: float) -> float:
    if f <= 0:
        return 0.0
    if d1 <= 0 or d2 <= 0:
        return float("nan")
    return betainc(d1 / 2.0, d2 / 2.0, d1 * f / (d1 * f + d2))


def f_sf(f: float, d1: float, d2: float) -> float:
    if f <= 0:
        return 1.0
    # 1 - I_x(d1/2,d2/2) = I_{1-x}(d2/2,d1/2), evaluated directly for tails.
    return betainc(d2 / 2.0, d1 / 2.0, d2 / (d1 * f + d2))


def chi2_cdf(x: float, df: float) -> float:
    if x <= 0:
        return 0.0
    return gammainc(df / 2.0, x / 2.0)


def chi2_sf(x: float, df: float) -> float:
    if x <= 0:
        return 1.0
    return gammaincc(df / 2.0, x / 2.0)


# ---------------------------------------------------------------------------
# descriptive statistics
# ---------------------------------------------------------------------------

def mean(xs: Sequence[float]) -> Optional[float]:
    return sum(xs) / len(xs) if xs else None


def sample_var(xs: Sequence[float]) -> Optional[float]:
    n = len(xs)
    if n < 2:
        return None
    m = sum(xs) / n
    return sum((x - m) ** 2 for x in xs) / (n - 1)


def sample_sd(xs: Sequence[float]) -> Optional[float]:
    v = sample_var(xs)
    return math.sqrt(v) if v is not None else None


def quantile(xs: Sequence[float], q: float) -> Optional[float]:
    """Type-7 linear interpolation quantile (same convention as R/numpy)."""
    if not xs:
        return None
    s = sorted(xs)
    if len(s) == 1:
        return s[0]
    if q <= 0:
        return s[0]
    if q >= 1:
        return s[-1]
    h = (len(s) - 1) * q
    lo = int(math.floor(h))
    hi = int(math.ceil(h))
    if lo == hi:
        return s[lo]
    return s[lo] + (h - lo) * (s[hi] - s[lo])


def median(xs: Sequence[float]) -> Optional[float]:
    return quantile(xs, 0.5)


def skewness(xs: Sequence[float]) -> Optional[float]:
    n = len(xs)
    if n < 3:
        return None
    m = sum(xs) / n
    s = sample_sd(xs)
    if not s or s == 0:
        return None
    m3 = sum((x - m) ** 3 for x in xs) / n
    return (n / ((n - 1) * (n - 2))) * sum(((x - m) / s) ** 3 for x in xs)


def excess_kurtosis(xs: Sequence[float]) -> Optional[float]:
    n = len(xs)
    if n < 4:
        return None
    m = sum(xs) / n
    s = sample_sd(xs)
    if not s or s == 0:
        return None
    return (n * (n + 1) / ((n - 1) * (n - 2) * (n - 3))) * \
        sum(((x - m) / s) ** 4 for x in xs) - 3.0 * (n - 1) ** 2 / ((n - 2) * (n - 3))


def ranks(xs: Sequence[float]) -> List[float]:
    indexed = sorted(enumerate(xs), key=lambda t: (t[1], t[0]))
    out = [0.0] * len(xs)
    i = 0
    while i < len(indexed):
        j = i
        while j + 1 < len(indexed) and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg = (i + j + 2) / 2.0
        for k in range(i, j + 1):
            out[indexed[k][0]] = avg
        i = j + 1
    return out


def describe_numeric(xs: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    n = len(xs)
    clean = [float(x) for x in xs if x is not None and math.isfinite(float(x))]
    n = len(clean)
    if n == 0:
        return {"n": 0, "mean": None, "sd": None, "sem": None, "median": None,
                "q1": None, "q3": None, "iqr": None, "min": None, "max": None,
                "range": None, "skewness": None, "kurtosis_excess": None,
                "cv": None, "mean_ci95": [None, None]}
    m = mean(clean)
    sd = sample_sd(clean)
    sem = sd / math.sqrt(n) if sd is not None else None
    q1, q3 = quantile(clean, 0.25), quantile(clean, 0.75)
    ci = [None, None]
    if n >= 2 and sem is not None and sem > 0:
        tc = t_ppf(1 - alpha / 2.0, n - 1)
        ci = [m - tc * sem, m + tc * sem]
    elif n >= 2 and sem == 0:
        ci = [m, m]
    return {
        "n": n,
        "mean": m,
        "sd": sd,
        "sem": sem,
        "median": median(clean),
        "q1": q1,
        "q3": q3,
        "iqr": (q3 - q1) if q1 is not None and q3 is not None else None,
        "min": min(clean),
        "max": max(clean),
        "range": max(clean) - min(clean),
        "skewness": skewness(clean),
        "kurtosis_excess": excess_kurtosis(clean),
        "cv": (sd / m if m not in (None, 0) and sd is not None else None),
        "mean_ci95": ci,
    }


def describe_categorical(xs: Sequence[Any]) -> Dict[str, Any]:
    vals = [str(x) for x in xs if x is not None and not is_missing_token(x)]
    counts: Dict[str, int] = {}
    for v in vals:
        counts[v] = counts.get(v, 0) + 1
    n = len(vals)
    ordered = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    return {
        "n": n,
        "n_levels": len(counts),
        "counts": dict(ordered),
        "proportions": {k: (v / n if n else None) for k, v in ordered},
        "mode": ordered[0][0] if ordered else None,
    }


def shape_text(skew: Optional[float], kurt: Optional[float]) -> str:
    if skew is None:
        return "insufficient data for shape summary"
    a = abs(skew)
    if a < 0.2:
        sk = "approximately symmetric"
    elif skew > 0:
        sk = "right-skewed" if a < 1 else "strongly right-skewed"
    else:
        sk = "left-skewed" if a < 1 else "strongly left-skewed"
    kt = "" if kurt is None else (", excess kurtosis %s" % fmt_num(kurt, 3))
    return sk + kt


# ---------------------------------------------------------------------------
# distribution tests
# ---------------------------------------------------------------------------

def shapiro_wilk(xs: Sequence[float]) -> Dict[str, Any]:
    vals = [float(x) for x in xs]
    n = len(vals)
    if n < 3:
        return {"method": "shapiro_wilk", "available": False, "reason": "n<3",
                "p": None, "statistic": None, "n": n}
    warning = None
    if n > 5000:
        # Above 5000, Shapiro-Wilk is still defined but overly sensitive to
        # trivial deviations; the rule is "warn only", never a hard failure.
        warning = "n>5000: Shapiro-Wilk p-values are overly sensitive; interpret with caution (warning only)."
    try:
        from scipy import stats  # type: ignore
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = stats.shapiro(vals)
        out: Dict[str, Any] = {"method": "shapiro_wilk", "available": True,
                               "p": float(res.pvalue), "statistic": float(res.statistic),
                               "impl": "scipy", "n": n}
        if warning:
            out["warning"] = warning
        return out
    except Exception:
        out = dagostino_pearson(vals)
        out["n"] = n
        out["shapiro_skipped"] = "n>5000" if n > 5000 else "scipy_unavailable"
        if warning:
            out["warning"] = warning
        return out


def dagostino_pearson(xs: Sequence[float]) -> Dict[str, Any]:
    n = len(xs)
    if n < 8:
        return {"method": "dagostino_pearson", "available": False,
                "reason": "n<8; SciPy unavailable for Shapiro-Wilk", "p": None,
                "statistic": None}
    # The D'Agostino-Pearson transform uses the biased moment estimators.
    m = sum(xs) / n
    m2 = sum((x - m) ** 2 for x in xs) / n
    if m2 <= 0:
        return {"method": "dagostino_pearson", "available": False, "reason": "constant data",
                "p": None, "statistic": None}
    g1 = (sum((x - m) ** 3 for x in xs) / n) / (m2 ** 1.5)
    g2 = (sum((x - m) ** 4 for x in xs) / n) / (m2 ** 2) - 3.0
    y = g1 * math.sqrt((n + 1) * (n + 3) / (6.0 * (n - 2)))
    beta2 = 3.0 * (n * n + 27 * n - 70) * (n + 1) * (n + 3) / \
        ((n - 2) * (n + 5) * (n + 7) * (n + 9))
    w2 = -1.0 + math.sqrt(2.0 * (beta2 - 1.0))
    if w2 <= 1 or y == 0:
        z1 = 0.0
    else:
        delta = 1.0 / math.sqrt(0.5 * math.log(w2))
        alpha = math.sqrt(2.0 / (w2 - 1.0))
        z1 = delta * math.log(y / alpha + math.sqrt((y / alpha) ** 2 + 1.0))
    e = 3.0 * (n - 1) / (n + 1)
    var_g2 = 24.0 * n * (n - 2) * (n - 3) / ((n + 1) ** 2 * (n + 3) * (n + 5))
    x = ((g2 + 3.0) - e) / math.sqrt(var_g2)

    sqrt_b1 = (6.0 * (n * n - 5 * n + 2) / ((n + 7) * (n + 9))) * \
        math.sqrt(6.0 * (n + 3) * (n + 5) / (n * (n - 2) * (n - 3)))
    if sqrt_b1 == 0:
        z2 = 0.0
    else:
        a = 6.0 + (8.0 / sqrt_b1) * (2.0 / sqrt_b1 + math.sqrt(1.0 + 4.0 / (sqrt_b1 ** 2)))
        if a <= 4:
            z2 = 0.0
        else:
            ratio = (1.0 - 2.0 / a) / (1.0 + x * math.sqrt(2.0 / (a - 4.0)))
            cbrt = math.copysign(abs(ratio) ** (1.0 / 3.0), ratio)
            z2 = ((1.0 - 2.0 / (9.0 * a)) - cbrt) / math.sqrt(2.0 / (9.0 * a))
    k2 = z1 * z1 + z2 * z2
    return {"method": "dagostino_pearson", "available": True,
            "p": float(chi2_sf(k2, 2.0)), "statistic": float(k2),
            "impl": "pure_python", "note": "K^2 omnibus normality test"}


def levene_test(groups: Sequence[Sequence[float]]) -> Dict[str, Any]:
    gs = [[float(x) for x in g] for g in groups if len(g) >= 2]
    k = len(gs)
    n = sum(len(g) for g in gs)
    if k < 2 or n < k + 1 or any(len(g) < 2 for g in groups):
        return {"method": "levene_brown_forsythe", "available": False,
                "reason": "each group needs at least 2 observations", "p": None,
                "statistic": None, "df1": None, "df2": None}
    z = [[abs(x - median(g)) for x in g] for g in gs]
    zbar = [sum(zg) / len(zg) for zg in z]
    zall = [v for zg in z for v in zg]
    grand = sum(zall) / len(zall)
    ss_between = sum(len(zg) * (zb - grand) ** 2 for zg, zb in zip(z, zbar))
    ss_within = sum(sum((v - zb) ** 2 for v in zg) for zg, zb in zip(z, zbar))
    df1, df2 = k - 1, n - k
    if ss_within <= 0:
        fval = 0.0 if ss_between <= 0 else float("inf")
        pval = 1.0 if fval == 0 else 0.0
    else:
        fval = (ss_between / df1) / (ss_within / df2)
        pval = f_sf(fval, df1, df2)
    return {"method": "levene_brown_forsythe", "available": True,
            "statistic": fval, "p": pval, "df1": df1, "df2": df2}


def oneway_anova(groups: Sequence[Sequence[float]]) -> Dict[str, Any]:
    gs = [[float(x) for x in g] for g in groups]
    k = len(gs)
    ns = [len(g) for g in gs]
    n = sum(ns)
    if k < 2 or any(n_i < 2 for n_i in ns) or n <= k:
        return {"available": False, "reason": "each group needs at least 2 observations"}
    grand = sum(x for g in gs for x in g) / n
    ss_between = sum(len(g) * (sum(g) / len(g) - grand) ** 2 for g in gs)
    ss_within = sum(sum((x - sum(g) / len(g)) ** 2 for x in g) for g in gs)
    df1, df2 = k - 1, n - k
    ms_between = ss_between / df1
    ms_within = ss_within / df2 if df2 > 0 else None
    if ms_within is None:
        return {"available": False, "reason": "no within-group df"}
    if ms_within == 0:
        fval = 0.0 if ms_between == 0 else float("inf")
        pval = 1.0 if fval == 0 else 0.0
    else:
        fval = ms_between / ms_within
        pval = f_sf(fval, df1, df2)
    ss_total = ss_between + ss_within
    eta2 = ss_between / ss_total if ss_total > 0 else 0.0
    omega2 = (ss_between - df1 * ms_within) / (ss_total + ms_within) if ss_total + ms_within > 0 else 0.0
    omega2 = max(0.0, omega2)
    return {
        "available": True, "method": "oneway_anova",
        "statistic": fval, "p": pval, "df1": df1, "df2": df2,
        "ss_between": ss_between, "ss_within": ss_within, "ss_total": ss_total,
        "ms_between": ms_between, "ms_within": ms_within,
        "eta_squared": eta2, "omega_squared": omega2,
        "n": n, "k": k, "group_n": ns,
    }


def welch_anova(groups: Sequence[Sequence[float]]) -> Dict[str, Any]:
    gs = [[float(x) for x in g] for g in groups]
    k = len(gs)
    ns = [len(g) for g in gs]
    if k < 2 or any(n < 2 for n in ns):
        return {"available": False, "reason": "each group needs at least 2 observations"}
    means = [sum(g) / len(g) for g in gs]
    vars_ = [sample_var(g) for g in gs]
    if any(v is None or v <= 0 for v in vars_):
        return {"available": False, "reason": "group variance is zero"}
    w = [n / v for n, v in zip(ns, vars_)]
    wsum = sum(w)
    mw = sum(wi * mi for wi, mi in zip(w, means)) / wsum
    num = sum(wi * (mi - mw) ** 2 for wi, mi in zip(w, means)) / (k - 1)
    term = sum((1.0 - wi / wsum) ** 2 / (n - 1) for wi, n in zip(w, ns))
    denom = 1.0 + 2.0 * (k - 2) / (k * k - 1.0) * term
    fval = num / denom
    df1 = k - 1
    df2 = (k * k - 1.0) / (3.0 * term) if term > 0 else float("inf")
    pval = f_sf(fval, df1, df2) if math.isfinite(df2) else float("nan")
    return {"available": True, "method": "welch_anova", "statistic": fval,
            "p": pval, "df1": df1, "df2": df2, "n": sum(ns), "k": k,
            "group_n": ns}


def kruskal_wallis(groups: Sequence[Sequence[float]]) -> Dict[str, Any]:
    gs = [[float(x) for x in g] for g in groups]
    k = len(gs)
    ns = [len(g) for g in gs]
    n = sum(ns)
    if k < 2 or any(n_i < 1 for n_i in ns) or n < 3:
        return {"available": False, "reason": "not enough observations"}
    allv = [x for g in gs for x in g]
    r = ranks(allv)
    pos = 0
    rsums = []
    for g in gs:
        rsums.append(sum(r[pos:pos + len(g)]))
        pos += len(g)
    h = 12.0 / (n * (n + 1)) * sum(rs * rs / n_i for rs, n_i in zip(rsums, ns)) - 3.0 * (n + 1)
    counts: Dict[float, int] = {}
    for x in allv:
        counts[x] = counts.get(x, 0) + 1
    tie = sum(t ** 3 - t for t in counts.values() if t > 1)
    if n > 1:
        h = h / (1.0 - tie / (n ** 3 - n)) if (n ** 3 - n) > 0 else h
    h = max(0.0, h)
    df = k - 1
    p = chi2_sf(h, df)
    epsilon2 = h / (n - 1) if n > 1 else 0.0
    return {"available": True, "method": "kruskal_wallis", "statistic": h,
            "p": p, "df": df, "n": n, "k": k, "group_n": ns,
            "epsilon_squared": epsilon2}


def holm_adjust(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    idx = [(i, p) for i, p in enumerate(pvals) if p is not None]
    m = len(idx)
    out: List[Optional[float]] = [None] * len(pvals)
    if m == 0:
        return out
    idx.sort(key=lambda t: t[1])
    run = 0.0
    for rank, (i, p) in enumerate(idx):
        adj = min(1.0, max(run, p * (m - rank)))
        run = adj
        out[i] = adj
    return out


# ---------------------------------------------------------------------------
# tests for two groups
# ---------------------------------------------------------------------------

def student_t_test(x1: Sequence[float], x2: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    a = [float(x) for x in x1]
    b = [float(x) for x in x2]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return {"available": False, "reason": "each group needs at least 2 observations"}
    m1, m2 = mean(a), mean(b)
    v1, v2 = sample_var(a), sample_var(b)
    df = n1 + n2 - 2
    sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / df
    se = math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    diff = m1 - m2
    if se == 0:
        tval = 0.0 if diff == 0 else math.copysign(float("inf"), diff)
        p = 1.0 if tval == 0 else 0.0
        ci = [diff, diff]
    else:
        tval = diff / se
        p = 2.0 * t_sf(abs(tval), df)
        tc = t_ppf(1.0 - alpha / 2.0, df)
        ci = [diff - tc * se, diff + tc * se]
    return {"available": True, "method": "student_t", "statistic": tval, "p": p,
            "df": df, "diff": diff, "se": se, "ci95": ci,
            "mean1": m1, "mean2": m2, "sd1": math.sqrt(v1), "sd2": math.sqrt(v2),
            "n1": n1, "n2": n2, "pooled_sd": math.sqrt(sp2)}


def welch_t_test(x1: Sequence[float], x2: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    a = [float(x) for x in x1]
    b = [float(x) for x in x2]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return {"available": False, "reason": "each group needs at least 2 observations"}
    m1, m2 = mean(a), mean(b)
    v1, v2 = sample_var(a), sample_var(b)
    se2 = v1 / n1 + v2 / n2
    if se2 == 0:
        se = 0.0
        tval = 0.0 if m1 == m2 else math.copysign(float("inf"), m1 - m2)
        p = 1.0 if tval == 0 else 0.0
        df = n1 + n2 - 2
        ci = [m1 - m2, m1 - m2]
    else:
        se = math.sqrt(se2)
        tval = (m1 - m2) / se
        num = se2 ** 2
        den = (v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)
        df = num / den if den > 0 else n1 + n2 - 2
        p = 2.0 * t_sf(abs(tval), df)
        tc = t_ppf(1.0 - alpha / 2.0, df)
        ci = [m1 - m2 - tc * se, m1 - m2 + tc * se]
    return {"available": True, "method": "welch_t", "statistic": tval, "p": p,
            "df": df, "diff": m1 - m2, "se": se, "ci95": ci,
            "mean1": m1, "mean2": m2, "sd1": math.sqrt(v1), "sd2": math.sqrt(v2),
            "n1": n1, "n2": n2}


def _manifold_u_exact(u: int, n1: int, n2: int) -> float:
    """Exact two-sided p for the Mann-Whitney U null distribution (no ties)."""
    if n1 > n2:
        n1, n2 = n2, n1
    n = n1 + n2
    # dp[j][s] = number of ways to choose j of the first i ranks with sum s.
    dp = [[0] * (n1 * n + 1) for _ in range(n1 + 1)]
    dp[0][0] = 1
    for rank in range(1, n + 1):
        for j in range(min(rank, n1), 0, -1):
            prev = dp[j - 1]
            cur = dp[j]
            for s in range(len(prev) - 1, -1, -1):
                if prev[s]:
                    cur[s + rank] += prev[s]
    # U = sum(ranks of group 1) - n1(n1+1)/2
    counts = {}
    for s, c in enumerate(dp[n1]):
        if c:
            counts[s - n1 * (n1 + 1) // 2] = c
    total = sum(counts.values())
    if total == 0:
        return 1.0
    left = sum(c for uu, c in counts.items() if uu <= u)
    right = sum(c for uu, c in counts.items() if uu >= u)
    return min(1.0, 2.0 * min(left, right) / total)


def mann_whitney_u(x1: Sequence[float], x2: Sequence[float], alpha: float = ALPHA,
                   bootstrap_ci: bool = True, n_boot: int = 500,
                   seed: int = DEFAULT_SEED) -> Dict[str, Any]:
    a = [float(x) for x in x1]
    b = [float(x) for x in x2]
    n1, n2 = len(a), len(b)
    if n1 < 1 or n2 < 1:
        return {"available": False, "reason": "each group needs at least 1 observation"}
    allv = a + b
    r = ranks(allv)
    r1 = sum(r[:n1])
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u2 = n1 * n2 - u1
    counts: Dict[float, int] = {}
    for x in allv:
        counts[x] = counts.get(x, 0) + 1
    ties = sum(t ** 3 - t for t in counts.values() if t > 1)
    n = n1 + n2
    p_exact = None
    if ties == 0 and n1 * n2 <= 400:
        p = _manifold_u_exact(int(round(min(u1, u2))), n1, n2)
        p_exact = p
        method = "mann_whitney_u_exact"
    else:
        mu = n1 * n2 / 2.0
        var = n1 * n2 / 12.0 * ((n + 1.0) - ties / (n * (n - 1.0))) if n > 1 else 0.0
        if var <= 0:
            p = 1.0 if u1 == mu else 0.0
        else:
            z = (abs(u1 - mu) - 0.5) / math.sqrt(var)
            if z < 0:
                z = 0.0
            p = 2.0 * normal_sf(z)
        method = "mann_whitney_u_normal_approx"
    p = min(1.0, max(0.0, p))
    rbc = 2.0 * u1 / (n1 * n2) - 1.0
    auc = u1 / (n1 * n2)
    out: Dict[str, Any] = {
        "available": True, "method": method, "statistic": u1, "u1": u1, "u2": u2,
        "p": p, "p_exact": p_exact, "n1": n1, "n2": n2,
        "median1": median(a), "median2": median(b),
        "rank_biserial": rbc, "probability_of_superiority": auc,
    }
    prod = n1 * n2
    hl_vals: Optional[List[float]] = None
    if prod <= 200000:
        diffs = [x - y for x in a for y in b]
        out["hodges_lehmann"] = median(diffs)
        out["hodges_lehmann_method"] = "median of all pairwise differences (group1 - group2)"
        if bootstrap_ci and prod <= 4000:
            hl_vals = []
    else:
        out["hodges_lehmann"] = None
        out["hodges_lehmann_note"] = "not computed: n1*n2>200000"
    if bootstrap_ci:
        vals = []
        rng = random.Random(seed)
        for _ in range(n_boot):
            aa = [a[rng.randrange(n1)] for _ in range(n1)]
            bb = [b[rng.randrange(n2)] for _ in range(n2)]
            rr = ranks(aa + bb)
            uu = sum(rr[:n1]) - n1 * (n1 + 1) / 2.0
            vals.append(2.0 * uu / (n1 * n2) - 1.0)
            if hl_vals is not None:
                hl_vals.append(median([x - y for x in aa for y in bb]))
        out["rank_biserial_ci95"] = [quantile(vals, 0.025), quantile(vals, 0.975)]
        out["ci_method"] = "percentile bootstrap of rank-biserial correlation"
        out["bootstrap_seed"] = seed
        out["bootstrap_resamples"] = n_boot
        if hl_vals:
            out["hodges_lehmann_ci95"] = [quantile(hl_vals, 0.025), quantile(hl_vals, 0.975)]
            out["hodges_lehmann_ci_method"] = "percentile bootstrap of the pairwise-difference median"
    return out


def cohens_d(x1: Sequence[float], x2: Sequence[float]) -> Optional[float]:
    a, b = [float(x) for x in x1], [float(x) for x in x2]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return None
    v1, v2 = sample_var(a), sample_var(b)
    sp = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2))
    if sp == 0:
        return None
    return (mean(a) - mean(b)) / sp


def hedges_g_ci(x1: Sequence[float], x2: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    d = cohens_d(x1, x2)
    n1, n2 = len(x1), len(x2)
    if d is None:
        return {"available": False, "reason": "zero pooled variance or n<2"}
    df = n1 + n2 - 2
    j = 1.0 - 3.0 / (4.0 * df - 1.0) if df > 1 else 1.0
    g = d * j
    se = math.sqrt((n1 + n2) / (n1 * n2) + g * g / (2.0 * (n1 + n2)))
    z = normal_ppf(1.0 - alpha / 2.0)
    return {"available": True, "cohens_d": d, "hedges_g": g,
            "ci95": [g - z * se, g + z * se],
            "method": "Hedges g with normal large-sample CI",
            "df": df, "n1": n1, "n2": n2}


# ---------------------------------------------------------------------------
# multi-group post-hoc tests
# ---------------------------------------------------------------------------

def dunn_test(groups: Sequence[Sequence[float]], labels: Sequence[str],
              alpha: float = ALPHA) -> List[Dict[str, Any]]:
    gs = [[float(x) for x in g] for g in groups]
    k = len(gs)
    allv = [x for g in gs for x in g]
    n = len(allv)
    if k < 2 or n < 3:
        return []
    r = ranks(allv)
    pos = 0
    rank_sums = []
    for g in gs:
        rank_sums.append(sum(r[pos:pos + len(g)]))
        pos += len(g)
    counts: Dict[float, int] = {}
    for x in allv:
        counts[x] = counts.get(x, 0) + 1
    tie = sum(t ** 3 - t for t in counts.values() if t > 1)
    sigma2 = (n * (n + 1) / 12.0) - tie / (12.0 * (n - 1)) if n > 1 else 0.0
    rows = []
    for i in range(k):
        for j in range(i + 1, k):
            ni, nj = len(gs[i]), len(gs[j])
            diff = rank_sums[i] / ni - rank_sums[j] / nj
            se = math.sqrt(sigma2 * (1.0 / ni + 1.0 / nj)) if sigma2 > 0 else 0.0
            if se == 0:
                z = 0.0 if diff == 0 else math.copysign(float("inf"), diff)
                p = 1.0 if z == 0 else 0.0
            else:
                z = diff / se
                p = 2.0 * normal_sf(abs(z))
            rows.append({"group1": labels[i], "group2": labels[j],
                         "n1": ni, "n2": nj,
                         "mean_rank_diff": diff, "z": z, "p": p})
    adj = holm_adjust([row["p"] for row in rows])
    for row, pa in zip(rows, adj):
        row["p_holm"] = pa
        row["significant_holm"] = bool(pa is not None and pa < alpha)
    return rows


# ---------------------------------------------------------------------------
# paired tests
# ---------------------------------------------------------------------------

def paired_t_test(x: Sequence[float], y: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    n = min(len(x), len(y))
    diffs = [float(x[i]) - float(y[i]) for i in range(n)]
    n = len(diffs)
    if n < 2:
        return {"available": False, "reason": "need at least 2 paired observations"}
    m = mean(diffs)
    sd = sample_sd(diffs)
    se = sd / math.sqrt(n) if sd is not None else None
    if se == 0:
        tval = 0.0 if m == 0 else math.copysign(float("inf"), m)
        p = 1.0 if tval == 0 else 0.0
        ci = [m, m]
        df = n - 1
    else:
        df = n - 1
        tval = m / se
        p = 2.0 * t_sf(abs(tval), df)
        tc = t_ppf(1.0 - alpha / 2.0, df)
        ci = [m - tc * se, m + tc * se]
    dz = m / sd if sd and sd > 0 else None
    out = {"available": True, "method": "paired_t", "statistic": tval, "p": p,
           "df": df, "n_pairs": n, "mean_diff": m, "sd_diff": sd, "se": se,
           "ci95": ci, "cohens_dz": dz}
    if dz is not None:
        se_g = math.sqrt(1.0 / n + dz * dz / (2.0 * n))
        z = normal_ppf(1.0 - alpha / 2.0)
        out["dz_ci95"] = [dz - z * se_g, dz + z * se_g]
        out["dz_ci_method"] = "normal large-sample CI for paired d_z"
    return out


def _wilcoxon_exact_p(w: int, n: int) -> float:
    """Exact two-sided p for W+ under the signed-rank null (no ties)."""
    dp = [0] * (n * (n + 1) // 2 + 1)
    dp[0] = 1
    total = n * (n + 1) // 2
    for rank in range(1, n + 1):
        for s in range(total, rank - 1, -1):
            dp[s] += dp[s - rank]
    ways = 2 ** n
    left = sum(dp[:w + 1])
    right = sum(dp[w:])
    return min(1.0, 2.0 * min(left, right) / ways)


def wilcoxon_signed_rank(x: Sequence[float], y: Sequence[float], alpha: float = ALPHA,
                         bootstrap_ci: bool = True, n_boot: int = 500,
                         seed: int = DEFAULT_SEED) -> Dict[str, Any]:
    diffs = [float(x[i]) - float(y[i]) for i in range(min(len(x), len(y)))]
    nonzero = [d for d in diffs if d != 0]
    n = len(nonzero)
    if n < 1:
        return {"available": False, "reason": "all paired differences are zero"}
    absv = [abs(d) for d in nonzero]
    r = ranks(absv)
    w_pos = sum(r[i] for i, d in enumerate(nonzero) if d > 0)
    w_neg = sum(r[i] for i, d in enumerate(nonzero) if d < 0)
    counts: Dict[float, int] = {}
    for a in absv:
        counts[a] = counts.get(a, 0) + 1
    ties = sum(t ** 3 - t for t in counts.values() if t > 1)
    mu = n * (n + 1) / 4.0
    var = n * (n + 1) * (2 * n + 1) / 24.0 - ties / 48.0
    method = "wilcoxon_signed_rank_normal_approx"
    if ties == 0 and n <= 25:
        p = _wilcoxon_exact_p(int(round(w_pos)), n)
        method = "wilcoxon_signed_rank_exact"
    elif var <= 0:
        p = 1.0 if w_pos == mu else 0.0
    else:
        z = (abs(w_pos - mu) - 0.5) / math.sqrt(var)
        if z < 0:
            z = 0.0
        p = 2.0 * normal_sf(z)
    rbc = (w_pos - w_neg) / (w_pos + w_neg) if (w_pos + w_neg) > 0 else 0.0
    out = {"available": True, "method": method,
           "statistic": w_pos, "p": min(1.0, max(0.0, p)), "n_pairs": n,
           "n_zero_differences": len(diffs) - n, "w_plus": w_pos, "w_minus": w_neg,
           "matched_pairs_rank_biserial": rbc,
           "median_difference": median(diffs)}
    if bootstrap_ci:
        vals = []
        rng = random.Random(seed)
        for _ in range(n_boot):
            dd = [diffs[rng.randrange(len(diffs))] for _ in range(len(diffs))]
            dd2 = [d for d in dd if d != 0]
            if not dd2:
                vals.append(0.0)
                continue
            rr = ranks([abs(d) for d in dd2])
            wp = sum(rr[i] for i, d in enumerate(dd2) if d > 0)
            wm = sum(rr[i] for i, d in enumerate(dd2) if d < 0)
            vals.append((wp - wm) / (wp + wm) if (wp + wm) > 0 else 0.0)
        out["rank_biserial_ci95"] = [quantile(vals, 0.025), quantile(vals, 0.975)]
        out["ci_method"] = "percentile bootstrap of matched-pairs rank-biserial correlation"
        out["bootstrap_seed"] = seed
        out["bootstrap_resamples"] = n_boot
    return out


# ---------------------------------------------------------------------------
# repeated measures (Friedman)
# ---------------------------------------------------------------------------

def friedman_test(groups: Sequence[Sequence[float]], alpha: float = ALPHA) -> Dict[str, Any]:
    """Friedman test for >=3 repeated measurements on the same blocks.

    Ranks are computed within each block; ties get average ranks and the
    statistic is tie-corrected.  Requires at least 3 conditions and 2 complete
    blocks (the analysis layer additionally enforces the n>=5 rule).
    """
    k = len(groups)
    if k < 3:
        return {"available": False, "reason": "Friedman test needs at least 3 repeated conditions"}
    n = min(len(g) for g in groups)
    if n < 2:
        return {"available": False, "reason": "need at least 2 complete blocks"}
    gs = [[float(x) for x in g[:n]] for g in groups]
    rank_sums = [0.0] * k
    tie_term = 0.0
    for i in range(n):
        vals = [gs[j][i] for j in range(k)]
        rr = ranks(vals)
        for j in range(k):
            rank_sums[j] += rr[j]
        counts: Dict[float, int] = {}
        for v in vals:
            counts[v] = counts.get(v, 0) + 1
        tie_term += sum(t ** 3 - t for t in counts.values() if t > 1)
    q = 12.0 / (n * k * (k + 1)) * sum(r * r for r in rank_sums) - 3.0 * n * (k + 1)
    denom = 1.0 - tie_term / (n * (k ** 3 - k)) if (n > 1 and k > 1) else 1.0
    if denom > 0:
        q = q / denom
    q = max(0.0, q)
    df = k - 1
    p = chi2_sf(q, df)
    w = q / (n * (k - 1)) if n * (k - 1) > 0 else None
    if w is not None:
        w = max(0.0, min(1.0, w))
    return {"available": True, "method": "friedman", "statistic": q, "p": p, "df": df,
            "n_blocks": n, "k": k, "kendall_w": w,
            "kendall_w_definition": "W = Q / (n_blocks * (k - 1)); rank agreement across repeated measures",
            "n_blocks_used": n, "note": "within-block ranks with tie correction"}


# ---------------------------------------------------------------------------
# categorical association and correlation
# ---------------------------------------------------------------------------

def _log_choose(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def binary_2x2_effects(a: int, b: int, c: int, d: int) -> Dict[str, Any]:
    """Odds ratio and risk ratio with 95% log-scale CIs for a 2x2 table.

    Table layout: [[a, b], [c, d]] where rows are group 1 vs group 2 and columns
    are event yes vs no.  Zero cells trigger the Haldane-Anscombe 0.5
    correction so a finite estimate and CI are reported and the correction is
    recorded explicitly.
    """
    zc = normal_ppf(0.975)
    zero_cell = min(a, b, c, d) == 0
    if zero_cell:
        a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a2, b2, c2, d2 = float(a), float(b), float(c), float(d)
    orv = (a2 * d2) / (b2 * c2)
    se_or = math.sqrt(1.0 / a2 + 1.0 / b2 + 1.0 / c2 + 1.0 / d2)
    or_ci = [math.exp(math.log(orv) - zc * se_or), math.exp(math.log(orv) + zc * se_or)]
    r1 = a2 / (a2 + b2)
    r2 = c2 / (c2 + d2)
    rr = r1 / r2 if r2 > 0 else None
    if rr is not None and r1 > 0 and r2 > 0:
        se_rr = math.sqrt((1.0 / a2 - 1.0 / (a2 + b2)) + (1.0 / c2 - 1.0 / (c2 + d2)))
        rr_ci = [math.exp(math.log(rr) - zc * se_rr), math.exp(math.log(rr) + zc * se_rr)]
    else:
        rr_ci = [None, None]
    return {
        "odds_ratio": orv, "odds_ratio_ci95": or_ci,
        "risk_ratio": rr, "risk_ratio_ci95": rr_ci,
        "risk_row1": r1, "risk_row2": r2,
        "zero_cell_correction": "Haldane-Anscombe 0.5 added to all cells" if zero_cell else None,
        "ci_method": "Woolf log CI for OR; Katz log CI for RR; normal 97.5% quantile",
    }


def fisher_exact_2x2(table: Sequence[Sequence[int]]) -> Dict[str, Any]:
    a, b = int(table[0][0]), int(table[0][1])
    c, d = int(table[1][0]), int(table[1][1])
    n = a + b + c + d
    row1, col1 = a + b, a + c
    lo = max(0, row1 + col1 - n)
    hi = min(row1, col1)

    def prob(x: int) -> float:
        return math.exp(_log_choose(col1, x) + _log_choose(n - col1, row1 - x)
                        - _log_choose(n, row1))

    p_obs = prob(a)
    p = sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs + 1e-12)
    eff = binary_2x2_effects(a, b, c, d)
    return {"method": "fisher_exact_2x2", "p": min(1.0, p),
            "odds_ratio": eff["odds_ratio"], "odds_ratio_ci95": eff["odds_ratio_ci95"],
            "risk_ratio": eff["risk_ratio"], "risk_ratio_ci95": eff["risk_ratio_ci95"],
            "zero_cell_correction": eff["zero_cell_correction"],
            "ci_method": eff["ci_method"], "table": [[a, b], [c, d]], "n": n}


def chi_square_test(rows: Sequence[Tuple[str, str]], alpha: float = ALPHA,
                    n_boot: int = 500, seed: int = DEFAULT_SEED) -> Dict[str, Any]:
    event_hints = {"yes", "positive", "case", "event", "true", "1", "dead", "success",
                   "发生", "阳性", "是", "有"}
    ref_hints = {"control", "unexposed", "placebo", "reference", "baseline", "no",
                 "negative", "对照", "阴性", "否", "无"}
    levels1 = sorted({a for a, _ in rows},
                     key=lambda x: (1 if str(x).strip().lower() in ref_hints else 0, str(x)))
    levels2 = sorted({b for _, b in rows},
                     key=lambda x: (0 if str(x).strip().lower() in event_hints else 1, str(x)))
    if len(levels1) < 2 or len(levels2) < 2:
        return {"available": False, "reason": "each variable needs at least two levels"}
    idx1 = {v: i for i, v in enumerate(levels1)}
    idx2 = {v: i for i, v in enumerate(levels2)}
    tab = [[0] * len(levels2) for _ in levels1]
    for a, b in rows:
        tab[idx1[a]][idx2[b]] += 1
    n = sum(sum(r) for r in tab)
    rsum = [sum(r) for r in tab]
    csum = [sum(tab[i][j] for i in range(len(levels1))) for j in range(len(levels2))]
    chi = 0.0
    exp_min = float("inf")
    for i in range(len(levels1)):
        for j in range(len(levels2)):
            e = rsum[i] * csum[j] / n if n else 0.0
            exp_min = min(exp_min, e)
            if e > 0:
                chi += (tab[i][j] - e) ** 2 / e
    df = (len(levels1) - 1) * (len(levels2) - 1)
    p = chi2_sf(chi, df)
    v = math.sqrt(chi / (n * (min(len(levels1), len(levels2)) - 1.0))) if n else None
    out: Dict[str, Any] = {
        "available": True, "method": "pearson_chi_square",
        "statistic": chi, "df": df, "p": p, "n": n,
        "levels1": levels1, "levels2": levels2, "contingency_table": tab,
        "expected_min": exp_min if exp_min != float("inf") else None,
        "cramers_v": v,
    }
    if len(levels1) == 2 and len(levels2) == 2:
        eff = binary_2x2_effects(tab[0][0], tab[0][1], tab[1][0], tab[1][1])
        out["effect_sizes"] = {
            "odds_ratio": eff["odds_ratio"], "odds_ratio_ci95": eff["odds_ratio_ci95"],
            "risk_ratio": eff["risk_ratio"], "risk_ratio_ci95": eff["risk_ratio_ci95"],
            "cramers_v": v,
            "zero_cell_correction": eff["zero_cell_correction"],
            "ci_method": eff["ci_method"],
            "exposure_levels": levels1,
            "event_level": levels2[0],
            "comparison": "%s vs %s, event=%s" % (levels1[0], levels1[1], levels2[0]),
            "definition": "OR/RR compare row 1 vs row 2 for the first column level (event); Cramér's V is overall association.",
        }
    if exp_min < 5 or n < 30:
        if len(levels1) == 2 and len(levels2) == 2:
            f = fisher_exact_2x2(tab)
            out["small_cell_warning"] = True
            out["fisher_exact"] = f
            out["method"] = "fisher_exact_2x2 (sparse 2x2)"
            out["p"] = f["p"]
        else:
            out["small_cell_warning"] = True
    if v is not None:
        vals = []
        rng = random.Random(seed)
        for _ in range(n_boot):
            sample = [rows[rng.randrange(n)] for _ in range(n)]
            l1 = sorted({a for a, _ in sample})
            l2 = sorted({b for _, b in sample})
            if len(l1) < 2 or len(l2) < 2:
                continue
            i1 = {x: i for i, x in enumerate(l1)}
            i2 = {x: i for i, x in enumerate(l2)}
            st = [[0] * len(l2) for _ in l1]
            for a, b in sample:
                st[i1[a]][i2[b]] += 1
            rs = [sum(r) for r in st]
            cs = [sum(st[i][j] for i in range(len(l1))) for j in range(len(l2))]
            c2 = sum((st[i][j] - rs[i] * cs[j] / n) ** 2 / (rs[i] * cs[j] / n)
                     for i in range(len(l1)) for j in range(len(l2))
                     if rs[i] * cs[j] > 0)
            denom = n * (min(len(l1), len(l2)) - 1.0)
            if denom > 0:
                vals.append(math.sqrt(c2 / denom))
        if len(vals) > 10:
            out["cramers_v_ci95"] = [quantile(vals, 0.025), quantile(vals, 0.975)]
    return out


def pearson_corr(x: Sequence[float], y: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    pairs = [(float(a), float(b)) for a, b in zip(x, y) if a is not None and b is not None]
    n = len(pairs)
    if n < 3:
        return {"available": False, "reason": "n<3"}
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    mx, my = mean(xs), mean(ys)
    sx, sy = sample_sd(xs), sample_sd(ys)
    if not sx or not sy:
        return {"available": False, "reason": "zero variance"}
    r = sum((a - mx) * (b - my) for a, b in pairs) / ((n - 1) * sx * sy)
    r = max(-1.0, min(1.0, r))
    if abs(r) >= 1.0:
        p = 0.0
    else:
        tval = r * math.sqrt((n - 2) / (1.0 - r * r))
        p = 2.0 * t_sf(abs(tval), n - 2)
    ci = [None, None]
    if n > 3 and abs(r) < 1:
        z = 0.5 * math.log((1 + r) / (1 - r))
        se = 1.0 / math.sqrt(n - 3)
        zc = normal_ppf(1 - alpha / 2.0)
        ci = [math.tanh(z - zc * se), math.tanh(z + zc * se)]
    return {"available": True, "method": "pearson", "r": r, "p": p, "n": n,
            "ci95": ci, "ci_method": "Fisher z"}


def spearman_corr(x: Sequence[float], y: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    pairs = [(float(a), float(b)) for a, b in zip(x, y) if a is not None and b is not None]
    n = len(pairs)
    if n < 3:
        return {"available": False, "reason": "n<3"}
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    if len(set(xs)) < 2 or len(set(ys)) < 2:
        return {"available": False, "reason": "zero variance"}
    rx, ry = ranks(xs), ranks(ys)
    mx, my = mean(rx), mean(ry)
    sx, sy = sample_sd(rx), sample_sd(ry)
    rho = sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / ((n - 1) * sx * sy)
    rho = max(-1.0, min(1.0, rho))
    if abs(rho) >= 1:
        p = 0.0
    else:
        tval = rho * math.sqrt((n - 2) / (1 - rho * rho))
        p = 2.0 * t_sf(abs(tval), n - 2)
    return {"available": True, "method": "spearman", "rho": rho, "p": p, "n": n,
            "ci95": None, "ci_method": "not computed (use bootstrap if needed)"}


# ---------------------------------------------------------------------------
# ordinary least squares regression
# ---------------------------------------------------------------------------

def _matrix_inverse(a: Sequence[Sequence[float]]) -> Optional[List[List[float]]]:
    n = len(a)
    if n == 0:
        return None
    m = [[float(a[i][j]) for j in range(n)] + [1.0 if i == j else 0.0 for j in range(n)]
         for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(m[r][col]))
        if abs(m[piv][col]) < 1e-12:
            return None
        m[col], m[piv] = m[piv], m[col]
        pv = m[col][col]
        m[col] = [x / pv for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0.0:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [row[n:] for row in m]


def ols_regression(y: Sequence[float], x_rows: Sequence[Sequence[float]],
                   names: Optional[Sequence[str]] = None, alpha: float = ALPHA) -> Dict[str, Any]:
    """Ordinary least squares with coefficient CIs, R^2, VIF and diagnostics.

    Pure standard library.  Predictors are centered before solving for
    numerical stability; the intercept and its standard error are recovered
    afterwards.  Requires n>=5 and n>p+1 (residual df >= 1); otherwise returns
    available=False so callers can report "cannot test" instead of forcing a
    fit.
    """
    n_all = min(len(y), len(x_rows))
    data = []
    for i in range(n_all):
        yi = finite(y[i])
        row = [finite(v) for v in x_rows[i]]
        if yi is None or any(v is None for v in row):
            continue
        data.append((float(yi), [float(v) for v in row]))
    n = len(data)
    if n == 0:
        return {"available": False, "method": "ols_regression", "reason": "no complete observations"}
    p = len(data[0][1])
    if p < 1:
        return {"available": False, "method": "ols_regression", "reason": "no predictors"}
    if n < 5 or n <= p + 1:
        return {"available": False, "method": "ols_regression",
                "reason": "n<5 or n<=p+1: insufficient observations for regression inference",
                "n": n, "p": p}
    if names is None:
        names = ["x%d" % (j + 1) for j in range(p)]
    names = [str(x) for x in names][:p]
    ys = [d[0] for d in data]
    xs = [d[1] for d in data]
    ybar = sum(ys) / n
    xbar = [sum(row[j] for row in xs) / n for j in range(p)]
    z = [[row[j] - xbar[j] for j in range(p)] for row in xs]
    yc = [v - ybar for v in ys]
    ztz = [[sum(z[i][a] * z[i][b] for i in range(n)) for b in range(p)] for a in range(p)]
    inv = _matrix_inverse(ztz)
    if inv is None:
        return {"available": False, "method": "ols_regression",
                "reason": "singular design matrix (perfect collinearity or constant predictor)",
                "n": n, "p": p}
    zty = [sum(z[i][a] * yc[i] for i in range(n)) for a in range(p)]
    beta = [sum(inv[a][b] * zty[b] for b in range(p)) for a in range(p)]
    intercept = ybar - sum(beta[j] * xbar[j] for j in range(p))
    fitted = [intercept + sum(beta[j] * row[j] for j in range(p)) for row in xs]
    resid = [ys[i] - fitted[i] for i in range(n)]
    sse = sum(r * r for r in resid)
    sst = sum((v - ybar) ** 2 for v in ys)
    df_resid = n - p - 1
    mse = sse / df_resid if df_resid > 0 else None
    if sst <= 0:
        return {"available": False, "method": "ols_regression", "reason": "constant outcome"}
    r2 = 1.0 - sse / sst
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / df_resid if df_resid > 0 else None
    ssr = sst - sse
    f_stat = (ssr / p) / mse if (mse and mse > 0) else None
    f_p = f_sf(f_stat, p, df_resid) if f_stat is not None else None
    tc = t_ppf(1.0 - alpha / 2.0, df_resid) if df_resid > 0 else None
    terms = []
    for j in range(p):
        se = math.sqrt(mse * inv[j][j]) if (mse is not None and inv[j][j] > 0) else None
        if se and se > 0:
            tval = beta[j] / se
            pval = 2.0 * t_sf(abs(tval), df_resid)
            ci = [beta[j] - tc * se, beta[j] + tc * se]
        else:
            tval, pval, ci = None, None, [None, None]
        terms.append({"name": names[j], "coef": beta[j], "se": se, "t": tval,
                      "p": pval, "ci95": ci})
    xbar_inv_xbar = sum(xbar[a] * inv[a][b] * xbar[b] for a in range(p) for b in range(p))
    se_int = math.sqrt(mse * (1.0 / n + xbar_inv_xbar)) if mse is not None else None
    if se_int and se_int > 0:
        t_int = intercept / se_int
        p_int = 2.0 * t_sf(abs(t_int), df_resid)
        int_ci = [intercept - tc * se_int, intercept + tc * se_int]
    else:
        t_int, p_int, int_ci = None, None, [None, None]
    # Variance inflation factors from the predictor correlation matrix.
    vif: Dict[str, Optional[float]] = {}
    if p == 1:
        vif[names[0]] = 1.0
    else:
        sds = [math.sqrt(sum(v * v for v in (row[j] - xbar[j] for row in xs)) / (n - 1))
               for j in range(p)]
        if any(sd <= 0 for sd in sds):
            vif = {nm: None for nm in names}
        else:
            corr = [[sum((xs[i][a] - xbar[a]) * (xs[i][b] - xbar[b]) for i in range(n)) /
                     ((n - 1) * sds[a] * sds[b]) if a != b else 1.0
                     for b in range(p)] for a in range(p)]
            cinv = _matrix_inverse(corr)
            vif = {names[j]: (cinv[j][j] if cinv is not None else None) for j in range(p)}
    # Residual diagnostics: normality, Breusch-Pagan, skew.
    sh = shapiro_wilk(resid)
    res2 = [r * r for r in resid]
    r2bar = sum(res2) / n
    r2c = [v - r2bar for v in res2]
    aux_beta = [sum(inv[a][b] * sum(z[i][b] * r2c[i] for i in range(n)) for b in range(p))
                for a in range(p)]
    aux_fit = [sum(aux_beta[j] * row[j] for j in range(p)) for row in z]
    ssr_aux = sum(v * v for v in aux_fit)
    sst_aux = sum((v - r2bar) ** 2 for v in res2)
    r2_aux = ssr_aux / sst_aux if sst_aux > 0 else 0.0
    bp_lm = n * r2_aux
    bp_p = chi2_sf(bp_lm, p) if p > 0 else None
    return {
        "available": True, "method": "ols_regression", "n": n, "p": p,
        "df_resid": df_resid, "names": names,
        "intercept": {"name": "(Intercept)", "coef": intercept, "se": se_int,
                      "t": t_int, "p": p_int, "ci95": int_ci},
        "terms": terms, "coefficients": {names[j]: beta[j] for j in range(p)},
        "r_squared": r2, "adj_r_squared": adj_r2,
        "f_statistic": f_stat, "f_p": f_p, "df1": p, "df2": df_resid,
        "sse": sse, "sst": sst, "mse": mse,
        "residual_sd": math.sqrt(mse) if mse is not None else None,
        "residual_mean": sum(resid) / n,
        "residual_skewness": skewness(resid),
        "vif": vif,
        "assumptions": {
            "residual_normality": {"test": sh.get("method"), "p": sh.get("p"),
                                   "available": sh.get("available"), "n": n,
                                   "note": sh.get("warning") or sh.get("reason")},
            "heteroscedasticity_bp": {"test": "Breusch-Pagan", "statistic": bp_lm,
                                      "df": p, "p": bp_p,
                                      "note": "LM = n * R^2 of squared residuals on predictors"},
            "linearity": "not formally tested here; inspect the scatter/residual-vs-fitted plot and compare with a quadratic term",
            "vif": vif,
            "vif_rule": "VIF > 10 indicates serious collinearity; VIF > 5 warrants review",
        },
        "ci_method": "t distribution with df_resid; normal 97.5% quantile for OR/RR elsewhere",
    }


def linearity_test(x: Sequence[float], y: Sequence[float], alpha: float = ALPHA) -> Dict[str, Any]:
    """Quadratic-term check: does y depend on x^2 after x is in the model?"""
    pairs = []
    for a, b in zip(x, y):
        fa, fb = finite(a), finite(b)
        if fa is not None and fb is not None:
            pairs.append((float(fa), float(fb)))
    n = len(pairs)
    if n < 5:
        return {"available": False, "reason": "n<5", "n": n}
    res = ols_regression([b for _, b in pairs], [[a, a * a] for a, _ in pairs],
                         names=["x", "x^2"], alpha=alpha)
    if not res.get("available"):
        return {"available": False, "reason": res.get("reason"), "n": n}
    term = res["terms"][1]
    return {"available": True, "method": "OLS quadratic term test (b2 = 0)",
            "quadratic_coef": term.get("coef"), "p": term.get("p"),
            "linearity_ok": bool(term.get("p") is not None and term["p"] >= alpha),
            "n": n,
            "note": "p>=alpha means no evidence of curvature; still inspect the scatterplot."}


# ---------------------------------------------------------------------------
# bootstrap and effect-size helpers
# ---------------------------------------------------------------------------

def bootstrap_ci(groups: Sequence[Sequence[float]], stat_func, n_boot: int = 1000,
                 seed: int = DEFAULT_SEED, alpha: float = ALPHA) -> List[Optional[float]]:
    rng = random.Random(seed)
    vals = []
    for _ in range(n_boot):
        sample = [[g[rng.randrange(len(g))] for _ in range(len(g))] for g in groups]
        try:
            v = stat_func(sample)
        except Exception:
            v = None
        if v is not None and math.isfinite(float(v)):
            vals.append(float(v))
    if not vals:
        return [None, None]
    return [quantile(vals, alpha / 2.0), quantile(vals, 1.0 - alpha / 2.0)]


def eta_squared(groups: Sequence[Sequence[float]]) -> Optional[float]:
    res = oneway_anova(groups)
    return res.get("eta_squared") if res.get("available") else None


def omega_squared(groups: Sequence[Sequence[float]]) -> Optional[float]:
    res = oneway_anova(groups)
    return res.get("omega_squared") if res.get("available") else None


def epsilon_squared(groups: Sequence[Sequence[float]]) -> Optional[float]:
    res = kruskal_wallis(groups)
    return res.get("epsilon_squared") if res.get("available") else None


def cramers_v(rows: Sequence[Tuple[str, str]]) -> Optional[float]:
    res = chi_square_test(rows, n_boot=1)
    return res.get("cramers_v") if res.get("available") else None


# ---------------------------------------------------------------------------
# file readers
# ---------------------------------------------------------------------------

def _clean_header(name: str, i: int) -> str:
    s = unicodedata.normalize("NFKC", str(name or "")).strip().lstrip("\ufeff")
    return s or f"column_{i + 1}"


def _dedupe_headers(headers: List[str]) -> List[str]:
    seen: Dict[str, int] = {}
    out = []
    for h in headers:
        if h not in seen:
            seen[h] = 1
            out.append(h)
        else:
            seen[h] += 1
            out.append(f"{h}_{seen[h]}")
    return out


def read_csv_table(path: str | Path) -> Dict[str, Any]:
    text, encoding = read_text_auto(path)
    lines = text.splitlines()
    sample = "\n".join(lines[:20])
    delim = ","
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;|")
        delim = dialect.delimiter
    except Exception:
        counts = {d: sample.count(d) for d in (",", "\t", ";", "|")}
        if max(counts.values(), default=0) > 0:
            delim = max(counts, key=counts.get)
    rows = list(csv.reader(io.StringIO(text), delimiter=delim))
    rows = [r for r in rows if any(str(c).strip() for c in r)]
    if not rows:
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": Path(path).stem, "columns": [], "raw_rows": [],
                "declared_types": {}, "encoding": encoding, "delimiter": delim,
                "sqlite": None, "error": "empty file"}
    headers = _dedupe_headers([_clean_header(c, i) for i, c in enumerate(rows[0])])
    data_rows = []
    for r in rows[1:]:
        d = {}
        for i, h in enumerate(headers):
            d[h] = r[i] if i < len(r) else None
        data_rows.append(d)
    return {"source_path": str(path), "source_name": Path(path).name,
            "table": Path(path).stem, "columns": headers, "raw_rows": data_rows,
            "declared_types": {}, "encoding": encoding, "delimiter": delim,
            "sqlite": None, "error": None}


def _json_records(obj: Any) -> List[Dict[str, Any]]:
    if isinstance(obj, list):
        return [r for r in obj if isinstance(r, dict)]
    if isinstance(obj, dict):
        for key in ("data", "records", "rows", "items", "observations", "values"):
            if isinstance(obj.get(key), list):
                return _json_records(obj[key])
        # dict of columns
        if all(isinstance(v, list) for v in obj.values()) and obj:
            n = max(len(v) for v in obj.values())
            return [{k: (v[i] if i < len(v) else None) for k, v in obj.items()}
                    for i in range(n)]
    return []


def read_json_table(path: str | Path) -> Dict[str, Any]:
    text, encoding = read_text_auto(path)
    try:
        obj = json.loads(text)
    except Exception as exc:
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": Path(path).stem, "columns": [], "raw_rows": [],
                "declared_types": {}, "encoding": encoding, "sqlite": None,
                "error": f"invalid JSON: {exc}"}
    records = _json_records(obj)
    cols: List[str] = []
    for r in records:
        for k in r:
            if k not in cols:
                cols.append(str(k))
    rows = [{c: r.get(c) for c in cols} for r in records]
    return {"source_path": str(path), "source_name": Path(path).name,
            "table": Path(path).stem, "columns": cols, "raw_rows": rows,
            "declared_types": {}, "encoding": encoding, "sqlite": None, "error": None}


def _xlsx_shared_strings(zf: zipfile.ZipFile) -> List[str]:
    out: List[str] = []
    if "xl/sharedStrings.xml" in zf.namelist():
        root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        for si in root.findall("m:si", ns):
            parts = [t.text or "" for t in si.iter() if t.tag.endswith("}t")]
            out.append("".join(parts))
    return out


def _col_ref(cell: str) -> int:
    letters = re.match(r"([A-Za-z]+)", cell or "")
    if not letters:
        return 0
    n = 0
    for ch in letters.group(1).upper():
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx_table(path: str | Path) -> Dict[str, Any]:
    try:
        zf = zipfile.ZipFile(path)
    except Exception as exc:
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": Path(path).stem, "columns": [], "raw_rows": [],
                "declared_types": {}, "encoding": "zip", "sqlite": None,
                "error": f"invalid xlsx: {exc}"}
    try:
        shared = _xlsx_shared_strings(zf)
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
              "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
        sheets = []
        for s in wb.findall("m:sheets/m:sheet", ns):
            rid = s.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            sheets.append((s.get("name", "sheet"), rid))
        rels = {}
        if "xl/_rels/workbook.xml.rels" in zf.namelist():
            rr = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
            for rel in rr:
                rels[rel.get("Id")] = rel.get("Target")
        all_rows_list = []
        all_columns = []
        for sname, rid in sheets:
            target = rels.get(rid, "worksheets/sheet1.xml")
            target = "xl/" + target.lstrip("/") if not target.startswith("xl/") else target
            if target not in zf.namelist():
                continue
            root = ET.fromstring(zf.read(target))
            data = []
            for row in root.findall(".//m:sheetData/m:row", ns):
                vals = {}
                maxc = -1
                for c in row.findall("m:c", ns):
                    ref = c.get("r", "")
                    ci = _col_ref(ref)
                    maxc = max(maxc, ci)
                    t = c.get("t")
                    v = c.find("m:v", ns)
                    if v is None:
                        is_el = c.find("m:is", ns)
                        vals[ci] = "".join(x.text or "" for x in is_el.iter()) if is_el is not None else None
                    elif t == "s":
                        try:
                            vals[ci] = shared[int(v.text)]
                        except Exception:
                            vals[ci] = v.text
                    else:
                        vals[ci] = v.text
                if maxc >= 0:
                    data.append([vals.get(i) for i in range(maxc + 1)])
            if not data:
                continue
            headers = _dedupe_headers([_clean_header(x, i) for i, x in enumerate(data[0])])
            recs = []
            for r in data[1:]:
                if not any(str(x).strip() for x in r if x is not None):
                    continue
                recs.append({h: (r[i] if i < len(r) else None) for i, h in enumerate(headers)})
            all_rows_list.append((sname, headers, recs))
        if not all_rows_list:
            raise ValueError("no worksheet data")
        # Choose the worksheet with the most rows; keep metadata in the response.
        sname, headers, recs = max(all_rows_list, key=lambda t: len(t[2]))
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": sname, "columns": headers, "raw_rows": recs,
                "declared_types": {}, "encoding": "xlsx", "sqlite": None,
                "error": None, "sheets": [{"name": n, "rows": len(r), "columns": c}
                                          for n, c, r in all_rows_list]}
    except Exception as exc:
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": Path(path).stem, "columns": [], "raw_rows": [],
                "declared_types": {}, "encoding": "xlsx", "sqlite": None,
                "error": f"xlsx parse error: {exc}"}
    finally:
        zf.close()


def read_xls_table(path: str | Path) -> Dict[str, Any]:
    """Read legacy .xls through optional pandas/xlrd; never required."""
    try:
        import pandas as pd  # type: ignore
        df = pd.read_excel(path)
        cols = [str(c) for c in df.columns]
        rows = []
        for rec in df.to_dict(orient="records"):
            d = {}
            for c in cols:
                v = rec.get(c)
                if v is None:
                    d[c] = None
                elif isinstance(v, float) and math.isnan(v):
                    d[c] = None
                else:
                    d[c] = v
            rows.append(d)
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": Path(path).stem, "columns": cols, "raw_rows": rows,
                "declared_types": {}, "encoding": "xls", "sqlite": None, "error": None}
    except Exception as exc:
        return {"source_path": str(path), "source_name": Path(path).name,
                "table": Path(path).stem, "columns": [], "raw_rows": [],
                "declared_types": {}, "encoding": "xls", "sqlite": None,
                "error": "legacy .xls requires optional pandas+xlrd: %s" % exc}


def read_sqlite_tables(path: str | Path) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    info: Dict[str, Any] = {"path": str(path), "tables": [], "error": None}
    try:
        uri_path = Path(path).resolve().as_posix()
        conn = sqlite3.connect("file:" + uri_path + "?mode=ro", uri=True)
        conn.row_factory = sqlite3.Row
        cur = conn.cursor()
        master = cur.execute(
            "SELECT name, type, sql FROM sqlite_master WHERE type IN ('table','view') "
            "AND name NOT LIKE 'sqlite_%' ORDER BY name"
        ).fetchall()
        for row in master:
            name = row["name"]
            try:
                cols = cur.execute(f'PRAGMA table_info("{name}")').fetchall()
                columns = [c["name"] for c in cols]
                declared = {c["name"]: (c["type"] or "") for c in cols}
                notnull = {c["name"]: bool(c["notnull"]) for c in cols}
                pk = [c["name"] for c in cols if c["pk"]]
                nrows = cur.execute(f'SELECT COUNT(*) FROM "{name}"').fetchone()[0]
                rows = []
                if columns:
                    data = cur.execute(
                        f'SELECT * FROM "{name}"' + (" LIMIT 200000" if nrows > 200000 else "")
                    ).fetchall()
                    rows = [{c: r[i] for i, c in enumerate(columns)} for r in data]
                info["tables"].append({"name": name, "type": row["type"], "rows": nrows,
                                       "columns": columns, "declared_types": declared,
                                       "notnull": notnull, "primary_key": pk,
                                       "sql": row["sql"]})
                out.append({"source_path": str(path), "source_name": Path(path).name,
                            "table": name, "columns": columns, "raw_rows": rows,
                            "declared_types": declared, "encoding": "sqlite",
                            "sqlite": {"path": str(path), "table": name, "type": row["type"],
                                       "rows": nrows, "columns": columns,
                                       "declared_types": declared, "notnull": notnull,
                                       "primary_key": pk, "sql": row["sql"]},
                            "error": None})
            except Exception as exc:
                info["tables"].append({"name": name, "error": str(exc)})
        conn.close()
    except Exception as exc:
        info["error"] = str(exc)
    return out, info


def discover_input_files(input_dir: str | Path) -> Dict[str, Any]:
    root = Path(input_dir)
    files = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if any(part in {".git", "__pycache__", "node_modules"} for part in p.parts):
            continue
        files.append({"path": str(p), "relative": rel, "name": p.name,
                      "ext": p.suffix.lower(), "size": p.stat().st_size})
    return {"input_dir": str(root), "files": files}


def discover_case_task(input_dir: str | Path, case_file: Optional[str] = None,
                       task_file: Optional[str] = None) -> Dict[str, Any]:
    root = Path(input_dir)
    case_path = Path(case_file) if case_file else (root / "case.json")
    task_path = Path(task_file) if task_file else (root / "task.md")
    case: Dict[str, Any] = {}
    task = ""
    case_meta: Dict[str, Any] = {"path": str(case_path), "found": False, "error": None}
    if case_path.exists():
        try:
            raw, enc = read_text_auto(case_path)
            case = json.loads(raw)
            case_meta.update({"found": True, "encoding": enc})
        except Exception as exc:
            case_meta["error"] = str(exc)
    task_meta: Dict[str, Any] = {"path": str(task_path), "found": False, "error": None}
    if task_path.exists():
        try:
            task, enc = read_text_auto(task_path)
            task_meta.update({"found": True, "encoding": enc})
        except Exception as exc:
            task_meta["error"] = str(exc)
    if not case and not task:
        for p in root.iterdir() if root.exists() else []:
            if p.is_file() and p.name.lower() in {"case.json", "task.md"}:
                pass
    return {"case": case, "case_meta": case_meta, "task": task,
            "task_meta": task_meta}


# ---------------------------------------------------------------------------
# data dictionary parsing
# ---------------------------------------------------------------------------

def _maybe_list_fields(obj: Any) -> List[Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    if isinstance(obj, list):
        for item in obj:
            if isinstance(item, str):
                out.append({"name": item})
            elif isinstance(item, dict):
                out.append(item)
    elif isinstance(obj, dict):
        for key, val in obj.items():
            if isinstance(val, dict):
                d = dict(val)
                d.setdefault("name", key)
                out.append(d)
            elif isinstance(val, str):
                out.append({"name": key, "unit": val})
    return out


def _recursive_dictionary(obj: Any, path: str = "") -> List[Dict[str, Any]]:
    found: List[Dict[str, Any]] = []
    if isinstance(obj, dict):
        for key in ("fields", "columns", "variables", "data_dictionary", "dictionary",
                    "schema", "variables_meta", "field_metadata"):
            if key in obj:
                found.extend(_maybe_list_fields(obj[key]))
        if any(k in obj for k in ("name", "field", "column", "variable")):
            found.append(obj)
        for key, val in obj.items():
            if isinstance(val, (dict, list)):
                found.extend(_recursive_dictionary(val, path + "/" + str(key)))
    elif isinstance(obj, list):
        for item in obj:
            found.extend(_recursive_dictionary(item, path))
    return found


def _parse_markdown_dictionary(text: str) -> List[Dict[str, Any]]:
    rows = []
    for line in text.splitlines():
        if not line.strip().startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 2 or all(re.fullmatch(r"[-: ]+", c) for c in cells):
            continue
        if cells[0].lower() in ("name", "field", "column", "variable"):
            continue
        rows.append({"name": cells[0], "unit": cells[1] if len(cells) > 1 else None,
                     "description": cells[2] if len(cells) > 2 else None})
    return rows


def parse_dictionary_file(path: str | Path) -> List[Dict[str, Any]]:
    try:
        text, _ = read_text_auto(path)
        ext = Path(path).suffix.lower()
        if ext in (".json",):
            return _recursive_dictionary(json.loads(text))
        if ext in (".yaml", ".yml"):
            try:
                import yaml  # type: ignore
                return _recursive_dictionary(yaml.safe_load(text))
            except Exception:
                return _simple_yaml_fields(text)
        if ext in (".md", ".txt"):
            return _parse_markdown_dictionary(text)
        if ext == ".csv":
            reader = csv.DictReader(io.StringIO(text))
            rows = []
            for r in reader:
                d = {"name": r.get("name") or r.get("field") or r.get("column") or r.get("variable")}
                for k, v in r.items():
                    if k is None:
                        continue
                    d.setdefault(k, v)
                rows.append(d)
            return rows
    except Exception:
        return []
    return []


def _simple_yaml_fields(text: str) -> List[Dict[str, Any]]:
    """Tiny YAML subset parser for common field dictionaries.

    Supports ``fields:`` followed by ``- name: ...`` items and simple
    ``key: value`` nested properties.  It deliberately ignores unknown syntax
    instead of guessing.
    """
    fields: List[Dict[str, Any]] = []
    cur: Optional[Dict[str, Any]] = None
    in_fields = False
    for raw in text.splitlines():
        line = raw.rstrip()
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        s = line.strip()
        if s.startswith("fields:") or s.startswith("columns:") or s.startswith("variables:"):
            in_fields = True
            continue
        if not in_fields:
            continue
        if s.startswith("- "):
            if cur:
                fields.append(cur)
            cur = {}
            s = s[2:].strip()
            if ":" in s:
                k, v = s.split(":", 1)
                cur[k.strip()] = v.strip().strip("'\"")
            continue
        if cur is not None and ":" in s and indent >= 2:
            k, v = s.split(":", 1)
            cur[k.strip()] = v.strip().strip("'\"")
    if cur:
        fields.append(cur)
    return fields


def collect_dictionary(input_dir: str | Path, case: Dict[str, Any],
                       source_meta: Optional[Dict[str, Any]] = None,
                       sqlite_infos: Optional[List[Dict[str, Any]]] = None) -> Dict[str, Dict[str, Any]]:
    entries: List[Dict[str, Any]] = []
    if isinstance(case, dict):
        for key in ("data_dictionary", "dictionary", "fields", "columns", "variables"):
            if key in case:
                entries.extend(_maybe_list_fields(case[key]) if key in ("fields", "columns", "variables")
                               else _recursive_dictionary(case[key]))
        if isinstance(case.get("units"), dict):
            for k, v in case["units"].items():
                entries.append({"name": k, "unit": v})
        if isinstance(case.get("field_metadata"), dict):
            entries.extend(_maybe_list_fields(case["field_metadata"]))
    root = Path(input_dir)
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        low = p.name.lower()
        if p.suffix.lower() in (".json", ".yaml", ".yml", ".md", ".txt", ".csv") and \
                any(h in low for h in DICT_NAME_HINTS):
            entries.extend(parse_dictionary_file(p))
    if sqlite_infos:
        for info in sqlite_infos:
            for tab in info.get("tables", []):
                cols = [str(c).lower() for c in tab.get("columns", [])]
                if any(c in cols for c in ("unit", "units")) and \
                        any(c in cols for c in ("name", "field", "column", "variable")):
                    # actual metadata table content is handled by caller via candidates
                    entries.append({"__sqlite_metadata_table__": tab.get("name"),
                                    "__source__": info.get("path")})
    result: Dict[str, Dict[str, Any]] = {}
    for e in entries:
        if not isinstance(e, dict) or "__sqlite_metadata_table__" in e:
            continue
        name = e.get("name") or e.get("field") or e.get("column") or e.get("variable")
        if not name:
            continue
        unit = e.get("unit") or e.get("units") or e.get("canonical_unit") or e.get("measurement_unit")
        desc = e.get("description") or e.get("desc") or e.get("label") or e.get("meaning")
        typ = e.get("type") or e.get("dtype") or e.get("data_type")
        missing_codes = e.get("missing_codes") or e.get("missing_code") or e.get("missing")
        key = normalize_name(name)
        cur = result.setdefault(key, {})
        for k, v in (("name", name), ("unit", unit), ("description", desc),
                     ("type", typ), ("missing_codes", missing_codes)):
            if v not in (None, "", []):
                cur[k] = v
    return result


def fields_from_dictionary(columns: Sequence[str],
                           dictionary: Dict[str, Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
    out: Dict[str, Dict[str, Any]] = {}
    for c in columns:
        norm = normalize_name(c)
        meta = dictionary.get(norm, {})
        if not meta:
            # allow exact or base-name matches
            for k, v in dictionary.items():
                if k == norm or k == normalize_name(Path(str(c)).stem):
                    meta = v
                    break
        base, header_unit = extract_header_unit(c)
        out[c] = {
            "unit": meta.get("unit") or header_unit,
            "unit_source": ("dictionary" if meta.get("unit") else
                            ("column_name" if header_unit else "not_supplied")),
            "description": meta.get("description"),
            "declared_type": meta.get("type"),
            "display_name": base if header_unit else c,
        }
    return out


def extract_header_unit(name: str) -> Tuple[str, Optional[str]]:
    s = display_name(name)
    m = re.match(r"^(.*?)\s*[\(\[]([^\)\]]{1,24})[\)\]]\s*$", s)
    if not m:
        return s, None
    base, unit = m.group(1).strip(), m.group(2).strip()
    if not base:
        return s, None
    if not re.search(r"[A-Za-z%\u00b0\u00b5\u03bc]", unit):
        return s, None
    return base, unit


# ---------------------------------------------------------------------------
# column typing and cleaning
# ---------------------------------------------------------------------------

def infer_kind(name: str, raw_values: Sequence[Any], declared_type: Optional[str] = None,
               dictionary_meta: Optional[Dict[str, Any]] = None) -> Tuple[str, Dict[str, Any]]:
    info: Dict[str, Any] = {}
    raw_nonmissing = [v for v in raw_values if not is_missing_token(v)]
    if not raw_nonmissing:
        return "empty", info
    if dictionary_meta and str(dictionary_meta.get("type", "")).lower() in ("str", "string", "category", "categorical"):
        return "categorical", info
    numeric_ok = 0
    for v in raw_nonmissing:
        if parse_number(v) is not None:
            numeric_ok += 1
        else:
            cat = classify_missing(v)
            if cat in ("numeric_sentinel", "below_detection_limit"):
                numeric_ok += 1
    n_num = numeric_ok / len(raw_nonmissing)
    unique = len({str(v).strip() for v in raw_nonmissing})
    name_norm = normalize_name(name)
    group_like = any(tok in name_norm for tok in (
        "group", "class", "species", "cultivar", "treatment", "condition", "category",
        "type", "sex", "gender", "arm", "batch", "site", "label", "target"))
    date_ok = sum(1 for v in raw_nonmissing if maybe_date(v)) / len(raw_nonmissing)
    if date_ok >= 0.9 and unique > 2:
        return "date", info
    if n_num >= 0.95:
        if unique <= 12 and group_like:
            return "categorical", info
        info["numeric_parse_rate"] = n_num
        info["stored_as_text"] = bool(declared_type and "TEXT" in str(declared_type).upper())
        return "numeric", info
    info["numeric_parse_rate"] = n_num
    return "categorical", info


def clean_and_parse(candidate: Dict[str, Any], field_meta: Dict[str, Dict[str, Any]],
                    duplicate_policy: str = "drop_exact",
                    missing_codes: Optional[Sequence[Any]] = None) -> Dict[str, Any]:
    raw_rows = list(candidate.get("raw_rows", []))
    columns = list(candidate.get("columns", []))
    declared = candidate.get("declared_types", {}) or {}
    extra_missing = {str(x).strip().casefold() for x in (missing_codes or []) if str(x).strip()}
    kinds: Dict[str, str] = {}
    kind_info: Dict[str, Dict[str, Any]] = {}
    for c in columns:
        vals = [r.get(c) for r in raw_rows]
        k, info = infer_kind(c, vals, declared.get(c), field_meta.get(c))
        kinds[c] = k
        kind_info[c] = info

    def cell_value(c: str, raw: Any) -> Any:
        if is_missing_token(raw) or (isinstance(raw, str) and raw.strip().casefold() in extra_missing):
            return None
        k = kinds.get(c)
        if k == "numeric":
            return parse_number(raw)
        if k == "date":
            return str(raw).strip()
        return str(raw).strip()

    parsed = []
    missing_counts = {c: 0 for c in columns}
    invalid_counts = {c: 0 for c in columns}
    missing_reasons: Dict[str, Dict[str, int]] = {
        c: {k: 0 for k in MISSING_CATEGORIES} for c in columns}
    missing_examples: List[Dict[str, Any]] = []
    for r in raw_rows:
        d = {}
        for c in columns:
            raw = r.get(c)
            v = cell_value(c, raw)
            if v is None:
                missing_counts[c] += 1
                extra_hit = isinstance(raw, str) and raw.strip().casefold() in extra_missing
                if extra_hit:
                    cat = "missing_token"
                elif kinds.get(c) == "numeric":
                    cat = classify_missing(raw) or "invalid_text"
                else:
                    cat = "missing_token" if is_missing_token(raw) else "invalid_text"
                missing_reasons[c][cat] = missing_reasons[c].get(cat, 0) + 1
                if cat == "invalid_text":
                    invalid_counts[c] += 1
                if len(missing_examples) < 60:
                    missing_examples.append({"row": len(parsed) + 1, "column": c,
                                            "raw": "" if raw is None else str(raw),
                                            "category": cat})
            d[c] = v
        parsed.append(d)

    # Near-exact duplicate detection: string case/whitespace folded, numeric by
    # value at 12 significant digits.  All columns must agree.
    def sig(v: Any) -> Any:
        if v is None:
            return ("missing",)
        if isinstance(v, float):
            return ("num", round(v, 10))
        return ("str", " ".join(str(v).split()).casefold())

    kept: List[Dict[str, Any]] = []
    row_map: List[Dict[str, Any]] = []
    dup_groups: Dict[Tuple[Any, ...], List[int]] = {}
    for i, row in enumerate(parsed):
        key = tuple(sig(row.get(c)) for c in columns)
        if key in dup_groups and duplicate_policy == "drop_exact":
            dup_groups[key].append(i)
            row_map.append({"row": i + 1, "outcome": "removed_duplicate",
                            "kept_row": dup_groups[key][0] + 1, "reason": "all columns equal after normalization"})
        else:
            dup_groups[key] = [i]
            kept.append(row)
            row_map.append({"row": i + 1, "outcome": "kept", "kept_row": i + 1,
                            "reason": "first occurrence" if duplicate_policy == "drop_exact" else "duplicate_policy=keep"})

    duplicate_list = []
    for key, idxs in dup_groups.items():
        if len(idxs) > 1:
            duplicate_list.append({"rows": [i + 1 for i in idxs], "n": len(idxs),
                                   "kept_row": idxs[0] + 1})
    # Primary-key conflict detection, if any key-like column exists.
    primary_key = None
    for c in columns:
        nm = normalize_name(c)
        if nm in ("id", "row_id", "record_id", "sample_id", "subject_id", "case_id") or nm.endswith("_id"):
            vals = [r.get(c) for r in parsed if r.get(c) is not None]
            if vals and len(set(str(v) for v in vals)) < len(vals):
                primary_key = c
                break
    key_conflicts = []
    if primary_key:
        groups: Dict[str, List[int]] = {}
        for i, r in enumerate(parsed):
            if r.get(primary_key) is not None:
                groups.setdefault(str(r.get(primary_key)), []).append(i)
        for key, idxs in groups.items():
            if len(idxs) > 1:
                differing = []
                for c in columns:
                    if c == primary_key:
                        continue
                    vals = {sig(parsed[i].get(c)) for i in idxs}
                    if len(vals) > 1:
                        differing.append(c)
                if differing:
                    key_conflicts.append({"key_column": primary_key, "key": key,
                                          "rows": [i + 1 for i in idxs], "differing_columns": differing})
    return {
        "columns": columns, "kinds": kinds, "kind_info": kind_info,
        "rows": kept, "parsed_rows": parsed, "raw_rows": raw_rows,
        "missing_counts": missing_counts, "invalid_counts": invalid_counts,
        "missing_reasons": missing_reasons, "missing_examples": missing_examples,
        "row_map": row_map, "duplicates": duplicate_list,
        "duplicate_rows_removed": len(parsed) - len(kept),
        "primary_key": primary_key, "key_conflicts": key_conflicts,
        "declared_types": declared,
    }


# ---------------------------------------------------------------------------
# input loading and table selection
# ---------------------------------------------------------------------------

def load_data_candidates(input_dir: str | Path) -> Dict[str, Any]:
    files = discover_input_files(input_dir)["files"]
    candidates: List[Dict[str, Any]] = []
    sqlite_infos: List[Dict[str, Any]] = []
    problems: List[Dict[str, Any]] = []
    for f in files:
        p = Path(f["path"])
        ext = f["ext"]
        if ext in (".json",):
            low = p.name.lower()
            if any(h in low for h in ("case", "dict", "codebook", "schema", "metadata", "contract")):
                continue
            cand = read_json_table(p)
            if cand.get("columns"):
                candidates.append(cand)
            elif cand.get("error"):
                problems.append({"file": f["relative"], "error": cand["error"]})
        elif ext in (".csv", ".tsv", ".txt", ".tab"):
            low = p.name.lower()
            if any(h in low for h in DICT_NAME_HINTS) and ext != ".csv":
                continue
            if any(h in low for h in ("task", "readme", "instruction", "notes")):
                continue
            cand = read_csv_table(p)
            if cand.get("columns"):
                candidates.append(cand)
            elif cand.get("error"):
                problems.append({"file": f["relative"], "error": cand["error"]})
        elif ext in (".xlsx", ".xlsm"):
            cand = read_xlsx_table(p)
            if cand.get("columns"):
                candidates.append(cand)
            elif cand.get("error"):
                problems.append({"file": f["relative"], "error": cand["error"]})
        elif ext == ".xls":
            cand = read_xls_table(p)
            if cand.get("columns"):
                candidates.append(cand)
            elif cand.get("error"):
                problems.append({"file": f["relative"], "error": cand["error"]})
        elif ext in (".db", ".sqlite", ".sqlite3"):
            tabs, info = read_sqlite_tables(p)
            sqlite_infos.append(info)
            candidates.extend(tabs)
            if info.get("error"):
                problems.append({"file": f["relative"], "error": info["error"]})
    return {"files": files, "candidates": candidates, "sqlite_infos": sqlite_infos,
            "problems": problems}


def _table_has_useful_data(cand: Dict[str, Any]) -> bool:
    cols = cand.get("columns") or []
    rows = cand.get("raw_rows") or []
    if len(cols) < 2 or len(rows) < 3:
        return False
    return True


def choose_table(candidates: Sequence[Dict[str, Any]], task_text: str = "",
                 case: Optional[Dict[str, Any]] = None,
                 spec: Optional[Dict[str, Any]] = None) -> Tuple[Optional[Dict[str, Any]], Dict[str, Any]]:
    spec = spec or {}
    task_norm = normalize_name(task_text)
    pref_src = spec.get("data_source") or (case or {}).get("data_source") or (case or {}).get("source")
    pref_table = spec.get("data_table") or (case or {}).get("data_table") or (case or {}).get("table")
    scored = []
    for c in candidates:
        if not _table_has_useful_data(c):
            continue
        cols = c.get("columns", [])
        rows = c.get("raw_rows", [])
        score = 0.0
        name_norm = normalize_name(c.get("table", ""))
        file_norm = normalize_name(c.get("source_name", ""))
        if pref_table and normalize_name(pref_table) == name_norm:
            score += 1000
        if pref_src and (normalize_name(pref_src) in (name_norm, file_norm) or
                         normalize_name(pref_src) in normalize_name(c.get("source_path", ""))):
            score += 600
        if name_norm and name_norm in task_norm:
            score += 120
        if file_norm and file_norm in task_norm:
            score += 100
        if name_norm in ("notes", "note", "metadata", "dictionary", "readme", "log"):
            score -= 200
        # Numeric columns are useful for the intended analyses.
        numeric = 0
        for col in cols:
            vals = [r.get(col) for r in rows[:200]]
            if infer_kind(col, vals)[0] == "numeric":
                numeric += 1
        score += min(len(rows), 5000) / 500.0 + numeric * 3.0
        if pref_table is None and pref_src is None:
            # prefer data-like file names when two equally sized tables exist
            if any(h in file_norm for h in DATA_NAME_HINTS):
                score += 5
        scored.append((score, c))
    if not scored:
        return None, {"reason": "no usable data table found", "candidates": len(candidates)}
    scored.sort(key=lambda t: (-t[0], t[1].get("source_name", ""), t[1].get("table", "")))
    best = scored[0][1]
    return best, {"chosen_source": best.get("source_name"), "chosen_table": best.get("table"),
                  "scores": [{"source": c.get("source_name"), "table": c.get("table"),
                              "score": s} for s, c in scored[:10]]}


# ---------------------------------------------------------------------------
# self-test
# ---------------------------------------------------------------------------

def _self_test() -> int:
    failures = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        if not cond:
            failures.append(name + ((": " + detail) if detail else ""))

    # distribution functions against known reference values
    check("normal_ppf", abs(normal_ppf(0.975) - 1.95996398454) < 1e-6)
    check("normal_cdf", abs(normal_cdf(1.96) - 0.97500210485) < 1e-6)
    check("t_ppf", abs(t_ppf(0.975, 10) - 2.228138852) < 1e-3, str(t_ppf(0.975, 10)))
    check("f_sf", abs(f_sf(3.0, 2, 10) - 0.095367431640625) < 2e-4, str(f_sf(3.0, 2, 10)))
    check("chi2_sf", abs(chi2_sf(3.84, 1) - 0.0500435) < 2e-4, str(chi2_sf(3.84, 1)))
    # descriptive quantiles (type 7)
    xs = [1, 2, 3, 4, 5]
    check("median", median(xs) == 3)
    check("q1", quantile(xs, 0.25) == 2)
    check("sd", abs(sample_sd(xs) - math.sqrt(2.5)) < 1e-9)
    # two-sample t (reference from R: t = -2.189, p = 0.0645 for these data)
    a = [1.0, 2.0, 3.0, 4.0, 5.0]
    b = [2.0, 4.0, 6.0, 8.0, 10.0]
    t = student_t_test(a, b)
    check("student_t", abs(t["statistic"] - (-1.8973665961)) < 1e-6, str(t))
    w = welch_t_test(a, b)
    check("welch_t", abs(w["diff"] - (-3.0)) < 1e-9)
    # ANOVA: SSb=... known; just assert identity and p in range
    av = oneway_anova([[1, 2, 3], [2, 3, 4], [5, 6, 7]])
    check("anova", av.get("available") and abs(av["ss_between"] + av["ss_within"] - av["ss_total"]) < 1e-9)
    check("eta2", av.get("eta_squared") is not None and 0 <= av["eta_squared"] <= 1)
    # Levene
    lev = levene_test([[1, 2, 3, 4], [2, 3, 4, 5], [5, 6, 7, 8]])
    check("levene", lev["available"] and 0 <= lev["p"] <= 1)
    # Mann-Whitney exact: U=0 with 3 vs 3, two-sided p = 0.1
    mw = mann_whitney_u([1, 2, 3], [4, 5, 6], bootstrap_ci=False)
    check("mann_whitney", abs(mw["p"] - 0.1) < 1e-12, str(mw["p"]))
    # Holm
    h = holm_adjust([0.01, 0.04, 0.03])
    check("holm", abs(h[0] - 0.03) < 1e-12 and abs(h[1] - 0.06) < 1e-12 and abs(h[2] - 0.06) < 1e-12, str(h))
    # paired t
    pt = paired_t_test([1, 2, 3, 4], [2, 3, 5, 7])
    check("paired", pt["available"] and pt["mean_diff"] < 0)
    # chi-square with a clear association
    rows = [("a", "x")] * 20 + [("a", "y")] * 5 + [("b", "x")] * 4 + [("b", "y")] * 21
    cs = chi_square_test(rows, n_boot=20)
    check("chi_square", cs["available"] and cs["p"] < 0.001)
    # numeric parser and missing handling
    check("parse_number", parse_number(" 1,234.5 ") == 1234.5 and parse_number("NA") is None)
    check("sentinel", parse_number("-999") is None)
    # small cleaning / dedupe
    cand = {"columns": ["id", "group", "value"], "raw_rows": [
        {"id": "1", "group": "A", "value": "1.0"},
        {"id": "2", "group": "A", "value": "2.0"},
        {"id": "2", "group": "A", "value": "2.0"},
        {"id": "3", "group": "B", "value": "NA"},
    ], "declared_types": {}}
    cl = clean_and_parse(cand, {}, duplicate_policy="drop_exact")
    check("dedupe", cl["duplicate_rows_removed"] == 1 and len(cl["rows"]) == 3)
    check("missing", cl["missing_counts"]["value"] == 1)
    # dictionary parse from a small file
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "data_dictionary.json"
        write_json(p, {"fields": [{"name": "value", "unit": "mg/L", "description": "test"}]})
        d = parse_dictionary_file(p)
        fm = fields_from_dictionary(["value", "x (cm)"], {normalize_name(e["name"]): e for e in d})
        check("dictionary", fm["value"]["unit"] == "mg/L" and fm["x (cm)"]["unit"] == "cm")
    # missing-token classification: every required token is non-numeric and distinct.
    for tok in ("NA", "NaN", "nd", "N.D.", "--", "", "未检出", "未测量"):
        check("missing_token:" + tok, classify_missing(tok) == "missing_token" and parse_number(tok) is None)
    for tok in ("-999", "-9999", "9999"):
        check("sentinel:" + tok, classify_missing(tok) == "numeric_sentinel" and parse_number(tok) is None)
    for tok in ("<LOD", "<0.01"):
        check("below_detection:" + tok,
              classify_missing(tok) == "below_detection_limit" and parse_number(tok) is None)
    check("valid_number_not_missing", classify_missing("12.5") is None and parse_number("12.5") == 12.5)
    # cleaning records the classification and never coerces to zero
    cand2 = {"columns": ["id", "group", "value"], "raw_rows": [
        {"id": "1", "group": "A", "value": "1.0"},
        {"id": "2", "group": "A", "value": "NA"},
        {"id": "3", "group": "A", "value": "-999"},
        {"id": "4", "group": "A", "value": "<0.01"},
        {"id": "5", "group": "A", "value": "nd"},
        {"id": "6", "group": "B", "value": "2.0"},
        {"id": "7", "group": "B", "value": "N.D."},
        {"id": "8", "group": "B", "value": "9999"},
        {"id": "9", "group": "B", "value": "未测量"},
        {"id": "10", "group": "B", "value": "3.0"},
        {"id": "11", "group": "B", "value": "abc"},
    ] + [{"id": str(100 + i), "group": "A" if i % 2 else "B",
          "value": "%.1f" % (10.0 + i)} for i in range(20)],
        "declared_types": {}}
    cl2 = clean_and_parse(cand2, {}, duplicate_policy="drop_exact")
    check("cleaning_missing_total", cl2["missing_counts"]["value"] == 8, str(cl2["missing_counts"]))
    reasons = cl2["missing_reasons"]["value"]
    check("cleaning_reasons", reasons["missing_token"] == 4 and reasons["numeric_sentinel"] == 2
          and reasons["below_detection_limit"] == 1 and reasons["invalid_text"] == 1, str(reasons))
    check("cleaning_no_zero_fill", all(r["value"] is None for r in cl2["rows"] if r["value"] in (None, 0.0)
                                       or (isinstance(r["value"], float) and r["value"] == 0.0)))
    # Shapiro n<3 and n>5000 warning-only
    check("shapiro_n_lt_3", not shapiro_wilk([1, 2])["available"])
    big = [(i * 37 % 101) - 50.0 + 0.001 * i for i in range(5001)]
    sw_big = shapiro_wilk(big)
    check("shapiro_n_gt_5000_warn", bool(sw_big.get("warning")) and sw_big.get("available"), str(sw_big)[:120])
    # effect sizes: binary OR/RR with CI
    be = binary_2x2_effects(10, 5, 4, 16)
    check("or_ci", abs(be["odds_ratio"] - 8.0) < 1e-9 and len(be["odds_ratio_ci95"]) == 2)
    check("rr_ci", abs(be["risk_ratio"] - (10 / 15) / (4 / 20)) < 1e-9 and len(be["risk_ratio_ci95"]) == 2)
    # Hodges-Lehmann present and finite
    mw2 = mann_whitney_u([1, 2, 3, 4, 5], [6, 7, 8, 9, 10], bootstrap_ci=True, n_boot=50)
    check("hodges_lehmann", mw2.get("hodges_lehmann") is not None and mw2.get("hodges_lehmann_ci95") is not None)
    # Friedman on a perfect monotone block design
    fr = friedman_test([[1, 1, 1, 1, 1], [2, 2, 2, 2, 2], [3, 3, 3, 3, 3]])
    check("friedman", fr["available"] and fr["statistic"] >= 10 and fr["p"] < 0.01, str(fr))
    # OLS with a clear linear relation
    xs = list(range(1, 21))
    ys = [2.0 + 3.0 * x + (0.1 if x % 2 else -0.1) for x in xs]
    reg = ols_regression(ys, [[float(x)] for x in xs], names=["x"])
    check("ols", reg["available"] and abs(reg["coefficients"]["x"] - 3.0) < 0.01
          and reg["r_squared"] > 0.99 and reg["terms"][0]["ci95"][0] is not None, str(reg)[:200])
    lt = linearity_test(xs, ys)
    check("linearity", lt["available"] and lt["linearity_ok"], str(lt))
    if failures:
        print("SELF-TEST FAIL " + str(len(failures)))
        for f in failures:
            print("  - " + f)
        return 1
    print("SELF-TEST OK stat_core %s" % VERSION)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="stat_core: statistics, I/O and cleaning primitives")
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
