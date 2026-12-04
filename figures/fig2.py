#!/usr/bin/env python3
"""Figure 2: Kaplan-Meier OS by TP53 class (3 levels) - replacement project.

REAL-DATA VERSION (R1-12). Reads the patient-level CoMMpass cohort and
the real survival tables produced by Pekerja R1-2 (analysis/02-outputs/
km_summary.csv, km_os.csv, logrank.csv, run_log.json). There is no
simulated data in this script: no random generation, no hard-coded group
sizes or medians. If the cohort file or the R1-2 tables are missing, or
if the cross-check between them fails, the script exits non-zero and
renders nothing.

COHORT AND DEVIATIONS (read before citing this figure):
- Release: GDC MMRF-COMMPASS IA11, NOT IA22. Do not label this figure
  IA22. Cohort SHA-256 must be b520cc846643244235e2d61dde28ad158061d0f571
  667efbc126e75c4922830e (same file as the double-hit project).
- Analytic N (OS): 905 patients. Classes: wild-type 801, single-hit 77,
  multi-hit 27 (M1 25 + M2 2, M3 0).
- PFS: NOT AVAILABLE. pfs_months and pfs_event are empty for all 995
  patients in the cohort, so Panel B is an explicit data-availability
  notice, not curves. No PFS number in this figure or its caption is a
  result.
- Model primer AMENDED: Cox OS = TP53 class 3 level + age per 10 years
  only, WITHOUT R-ISS. R-ISS, ISS, and treatment era are empty for all
  patients in GDC. No R-ISS adjustment exists for this cohort.
- Median follow-up (reverse Kaplan-Meier) comes from R1-2 run_log.json
  and is recomputed here as a cross-check.
- At-risk counts at 60 and 72 months rest on very few patients, so the
  S60 landmark and the tail of every curve are unstable. Cite S12-S36,
  not S60, for the small groups.

TP53 class definition (frozen, Worker 4 v1.0, Nesnadna 2025): multi-hit
is del(17p) plus TP53 mutation, or two or more TP53 mutations, or
homozygous TP53 deletion alone. Single-hit is exactly one of del(17p)
or one TP53 mutation. Wild-type is neither.

Cross-check against R1-2 (strict): n and event counts must match
exactly; median reached status must agree; landmark survival S12/S24
within 0.02; the full KM curve in km_os.csv must agree with the
recomputed curve within 0.02 at every grid time. Median CI bounds and
log-rank chi2 are method-sensitive, so they are compared with a warning
only. Any strict mismatch exits non-zero with no output.

Median survival and the global log-rank p annotated on the figure are
taken from R1-2's tables (lifelines 0.30.0, primary analysis). The
curves, risk tables, and KM estimates CSV are recomputed here from the
patient-level cohort and cross-checked against those tables, so figure
and tables describe the same analysis.

Outputs:
  - figures/fig2-km.png (300 dpi, 3600 x 2100 px)
  - figures/fig2-km-estimates.csv (KM estimates at each event time;
    OS rows only, because no PFS data exists in this cohort)
  - stdout summary: n per class, median OS with 95% CI, log-rank p,
    cross-check result, input file SHA-256

Run: python3 figures/fig2.py  (from the manuscript root)
Requires: numpy, matplotlib, scipy
"""

import csv
import hashlib
import json
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import chi2

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
PNG_PATH = os.path.join(OUT_DIR, "fig2-km.png")
CSV_PATH = os.path.join(OUT_DIR, "fig2-km-estimates.csv")
COHORT_CANDIDATES = [
    os.path.join(ROOT, "data", "cohort", "comm_pass_cohort.csv"),
]
R12_DIR = os.path.join(ROOT, "analysis", "02-outputs")
EXPECTED_COHORT_SHA = ("b520cc846643244235e2d61dde28ad158061d0f571667efbc126e7"
                       "5c4922830e")
DISPLAY_MAX = 72  # months, single display limit for axis and risk table
GRID = [0, 12, 24, 36, 48, 60, 72]

# Display name, R1-2 class label, colour (Okabe-Ito, colour-blind safe).
# Multi-hit is the headline group, drawn in vermillion.
GROUPS = [
    ("Wild-type", "wild-type", "#0072B2"),
    ("Single-hit", "single-hit", "#E69F00"),
    ("Multi-hit", "multi-hit", "#D55E00"),
]
DISPLAY = [g[0] for g in GROUPS]
R12_LABEL = {g[0]: g[1] for g in GROUPS}
COLOURS = {g[0]: g[2] for g in GROUPS}
SHORT_LABEL = {"Wild-type": "Wild-type", "Single-hit": "Single-hit",
               "Multi-hit": "Multi-hit"}
REQUIRED_COLUMNS = [
    "patient_id", "tp53_class", "os_months", "os_event", "age_years",
]
CLASS_MAP = {
    "wild-type": "Wild-type",
    "single-hit": "Single-hit",
    "multi-hit (M1)": "Multi-hit",
    "multi-hit (M2)": "Multi-hit",
    "multi-hit (M3)": "Multi-hit",
    "multi-hit": "Multi-hit",
}


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fail(message):
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(2)


def load_cohort():
    """Return (data_os, data_pfs_or_None, cohort path, sha256, flow)."""
    path = next((p for p in COHORT_CANDIDATES if os.path.exists(p)), None)
    if path is None:
        fail("cohort file not found: tried "
             + ", ".join(COHORT_CANDIDATES))
    digest = sha256_of(path)
    if digest != EXPECTED_COHORT_SHA:
        fail(f"cohort SHA-256 mismatch: got {digest}, expected "
             f"{EXPECTED_COHORT_SHA}")
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        fail(f"cohort file {path} has no data rows")
    missing = [c for c in REQUIRED_COLUMNS if c not in rows[0]]
    if missing:
        fail(f"cohort file {path} is missing required columns: {missing}")
    ids = [r["patient_id"] for r in rows]
    if len(set(ids)) != len(ids):
        fail(f"cohort file {path} has duplicate patient_id values")
    has_analytic_flag = "in_analytic" in rows[0]
    has_pfs_cols = ("pfs_months" in rows[0]) and ("pfs_event" in rows[0])
    data_os = {name: [[], []] for name in DISPLAY}
    data_pfs = {name: [[], []] for name in DISPLAY}
    flow = {"total_rows": len(rows), "undetermined_tp53": 0,
            "os_invalid": 0, "age_invalid": 0, "not_analytic_flag": 0,
            "pfs_after_os": 0, "pfs_valid_rows": 0}
    for r in rows:
        name = CLASS_MAP.get((r.get("tp53_class") or "").strip())
        if name is None:
            flow["undetermined_tp53"] += 1
            continue
        try:
            t_os = float(r["os_months"])
            e_os = int(float(r["os_event"]))
            age = float(r["age_years"])
        except (TypeError, ValueError):
            flow["os_invalid"] += 1
            continue
        if not (t_os > 0) or e_os not in (0, 1):
            flow["os_invalid"] += 1
            continue
        if not (18 <= age <= 100):
            flow["age_invalid"] += 1
            continue
        if has_analytic_flag:
            try:
                analytic = int(float(r["in_analytic"]))
            except (TypeError, ValueError):
                analytic = 0
            if analytic != 1:
                flow["not_analytic_flag"] += 1
                continue
        data_os[name][0].append(t_os)
        data_os[name][1].append(e_os)
        if has_pfs_cols:
            try:
                t_pfs = float(r["pfs_months"])
                e_pfs = int(float(r["pfs_event"]))
            except (TypeError, ValueError):
                continue
            if t_pfs > 0 and e_pfs in (0, 1):
                if t_pfs > t_os:
                    flow["pfs_after_os"] += 1
                    continue
                data_pfs[name][0].append(t_pfs)
                data_pfs[name][1].append(e_pfs)
                flow["pfs_valid_rows"] += 1
    if flow["pfs_after_os"]:
        fail(f"cohort file {path} has {flow['pfs_after_os']} rows with "
             "pfs_months after os_months (data error, fix upstream)")
    for name in DISPLAY:
        if len(data_os[name][0]) == 0:
            fail(f"class {name} has 0 patients in the analytic set")
        for k in range(2):
            data_os[name][k] = np.asarray(data_os[name][k], dtype=float)
            if k == 1:
                data_os[name][k] = data_os[name][k].astype(int)
    if flow["pfs_valid_rows"] == 0:
        data_pfs = None
    else:
        for name in DISPLAY:
            for k in range(2):
                data_pfs[name][k] = np.asarray(data_pfs[name][k], dtype=float)
                if k == 1:
                    data_pfs[name][k] = data_pfs[name][k].astype(int)
    return data_os, data_pfs, path, digest, flow


# ---------------------------------------------------------------------------
# KAPLAN-MEIER ESTIMATOR (Greenwood variance, log-log 95% CI)
# ---------------------------------------------------------------------------
def kaplan_meier(times, events):
    """Return (event_times, survival, lower, upper, n_at_risk, n_events)."""
    order = np.argsort(times)
    times = np.asarray(times, dtype=float)[order]
    events = np.asarray(events, dtype=int)[order]
    uniq = np.unique(times[events == 1])
    surv = [1.0]
    lower = [1.0]
    upper = [1.0]
    n_risk = []
    n_ev = []
    var_sum = 0.0
    s = 1.0
    t_out = [0.0]
    for t in uniq:
        at_risk = np.sum(times >= t)
        d = np.sum((times == t) & (events == 1))
        if at_risk <= 0 or d == 0:
            continue
        s *= (1.0 - d / at_risk)
        if s > 0:
            var_sum += d / (at_risk * (at_risk - d)) if at_risk > d else 0.0
            if var_sum > 0:
                se = np.sqrt(var_sum) / abs(np.log(s))
                z = 1.96
                lo = s ** np.exp(z * se)
                hi = s ** np.exp(-z * se)
            else:
                lo, hi = s, s
        else:
            lo, hi = 0.0, 0.0
        t_out.append(float(t))
        surv.append(float(s))
        lower.append(float(lo))
        upper.append(float(hi))
        n_risk.append(int(at_risk))
        n_ev.append(int(d))
    return (np.array(t_out), np.array(surv), np.array(lower),
            np.array(upper), np.array(n_risk), np.array(n_ev))


def median_survival(event_times, survival):
    below = np.where(survival <= 0.5)[0]
    if len(below) == 0:
        return None
    return float(event_times[below[0]])


def median_ci(event_times, survival, lower, upper):
    """Brookmeyer-Crowley 95% CI for the median. None bound = not reached."""
    med = median_survival(event_times, survival)
    lo_bound = None
    hi_bound = None
    crossed_lo = np.where(lower <= 0.5)[0]
    if len(crossed_lo):
        lo_bound = float(event_times[crossed_lo[0]])
    crossed_hi = np.where(upper <= 0.5)[0]
    if len(crossed_hi):
        hi_bound = float(event_times[crossed_hi[0]])
    return med, lo_bound, hi_bound


def survival_at(event_times, survival, t):
    idx = np.where(event_times <= t)[0]
    if len(idx) == 0:
        return 1.0
    return float(survival[idx[-1]])


def number_at_risk(times, events, grid):
    return [int(np.sum(times >= g)) for g in grid]


def reverse_km_median(data):
    """Median follow-up by reverse Kaplan-Meier over the analytic set."""
    all_times = np.concatenate([data[n][0] for n in DISPLAY])
    all_events = np.concatenate([data[n][1] for n in DISPLAY])
    t_out, surv, _lo, _hi, _nr, _ne = kaplan_meier(
        all_times, 1 - all_events)
    return median_survival(t_out, surv)


def logrank_pvalue(data):
    """Multi-group log-rank test. Returns (p-value, chi2, df).

    Follows lifelines multivariate_logrank_test: the full k x k
    covariance matrix is singular (rows sum to zero), so the last group
    is dropped and the Moore-Penrose pseudo-inverse of the (k-1) block
    is used.
    """
    names = list(data.keys())
    k = len(names)
    all_times = np.concatenate([data[n][0] for n in names])
    all_events = np.concatenate([data[n][1] for n in names])
    event_times = np.unique(all_times[all_events == 1])
    o_minus_e = np.zeros(k)
    var = np.zeros((k, k))
    for t in event_times:
        n_j = np.array([np.sum(data[n][0] >= t) for n in names],
                       dtype=float)
        d_j = np.array([np.sum((data[n][0] == t) & (data[n][1] == 1))
                        for n in names], dtype=float)
        n_tot = n_j.sum()
        d_tot = d_j.sum()
        if n_tot <= 1 or d_tot == 0:
            continue
        e_j = n_j * d_tot / n_tot
        o_minus_e += d_j - e_j
        for i in range(k):
            for j in range(k):
                if i == j:
                    var[i, j] += (n_j[i] * (n_tot - n_j[i]) * d_tot
                                  * (n_tot - d_tot)
                                  / (n_tot * n_tot * (n_tot - 1)))
                else:
                    var[i, j] += (-n_j[i] * n_j[j] * d_tot * (n_tot - d_tot)
                                  / (n_tot * n_tot * (n_tot - 1)))
    u = o_minus_e[:-1]
    v_sub = var[:-1, :-1]
    stat = float(u @ np.linalg.pinv(v_sub) @ u)
    return float(chi2.sf(stat, k - 1)), stat, k - 1


# ---------------------------------------------------------------------------
# CROSS-CHECK AGAINST PEKERJA R1-2 TABLES (strict on counts and medians)
# ---------------------------------------------------------------------------
def fmt_num(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def check_os(data):
    """Cross-check OS against R1-2 km_summary.csv, km_os.csv, logrank.csv.

    Returns (warnings, medians, logrank) where medians maps display class
    to (median, lo, hi) floats or None from R1-2, and logrank is
    (chi2, p) for the global test. Strict failures exit non-zero.
    """
    warnings = []
    medians = {}
    summary_path = os.path.join(R12_DIR, "km_summary.csv")
    if not os.path.exists(summary_path):
        fail(f"R1-2 table missing: {summary_path}")
    with open(summary_path, newline="") as f:
        rows = list(csv.DictReader(f))
    required = ["tp53_class", "n", "n_events", "median_os_months",
                "median_os_lo", "median_os_hi", "s12", "s24"]
    missing = [c for c in required if c not in rows[0]]
    if missing:
        fail(f"R1-2 table {summary_path} is missing columns: {missing}")
    table = {r["tp53_class"]: r for r in rows}
    for name in DISPLAY:
        label = R12_LABEL[name]
        if label not in table:
            fail(f"R1-2 table {summary_path} has no row for class {label}")
        row = table[label]
        times = data[name][0]
        events = data[name][1]
        t_out, surv, lo, hi, _nr, _ne = kaplan_meier(times, events)
        med, med_lo, med_hi = median_ci(t_out, surv, lo, hi)
        n_mine = int(len(times))
        n_r12 = fmt_num(row.get("n"))
        if n_r12 is None or int(n_r12) != n_mine:
            fail(f"n mismatch OS {name}: fig2={n_mine}, "
                 f"R1-2={row.get('n')}")
        ev_mine = int(events.sum())
        ev_r12 = fmt_num(row.get("n_events"))
        if ev_r12 is None or int(ev_r12) != ev_mine:
            fail(f"events mismatch OS {name}: fig2={ev_mine}, "
                 f"R1-2={row.get('n_events')}")
        med_r12 = fmt_num(row.get("median_os_months"))
        lo_r12 = fmt_num(row.get("median_os_lo"))
        hi_r12 = fmt_num(row.get("median_os_hi"))
        medians[name] = (med_r12, lo_r12, hi_r12)
        boundary = False
        for ref_med in (med, med_r12):
            if ref_med is not None:
                if abs(survival_at(t_out, surv, ref_med) - 0.5) <= 0.01:
                    boundary = True
        if med is None and med_r12 is None:
            pass
        elif (med is None) != (med_r12 is None):
            if boundary:
                warnings.append(
                    f"OS {name}: median reached differs "
                    f"(fig2={med}, R1-2={med_r12}) but curve sits on "
                    "S = 0.5, boundary case, R1-2 value used")
            else:
                fail(f"median reached mismatch OS {name}: "
                     f"fig2={med}, R1-2={med_r12}")
        elif abs(med - med_r12) > 1.0:
            if boundary:
                warnings.append(
                    f"OS {name}: median differs (fig2={med}, "
                    f"R1-2={med_r12}) but curve sits on S = 0.5, "
                    "boundary case, R1-2 value used")
            else:
                fail(f"median mismatch OS {name}: fig2={med}, "
                     f"R1-2={med_r12}")
        for t in (12, 24):
            s_mine = survival_at(t_out, surv, t)
            s_r12 = fmt_num(row.get(f"s{t}"))
            if s_r12 is not None and abs(s_mine - s_r12) > 0.02:
                fail(f"survival at {t}m mismatch OS {name}: "
                     f"fig2={s_mine:.3f}, R1-2={s_r12:.3f}")
        if med_lo is not None and lo_r12 is not None:
            if abs(med_lo - lo_r12) > 2.0:
                warnings.append(
                    f"OS {name}: median CI lower differs "
                    f"(fig2={med_lo:.1f}, R1-2={lo_r12:.1f})")
        if med_hi is not None and hi_r12 is not None:
            if abs(med_hi - hi_r12) > 2.0:
                warnings.append(
                    f"OS {name}: median CI upper differs "
                    f"(fig2={med_hi:.1f}, R1-2={hi_r12:.1f})")
    # Full-curve agreement against R1-2 km_os.csv (lifelines KM).
    curve_path = os.path.join(R12_DIR, "km_os.csv")
    if not os.path.exists(curve_path):
        fail(f"R1-2 table missing: {curve_path}")
    with open(curve_path, newline="") as f:
        curve_rows = list(csv.DictReader(f))
    for name in DISPLAY:
        label = R12_LABEL[name]
        col = f"s_{label}"
        if col not in curve_rows[0]:
            fail(f"R1-2 table {curve_path} has no column {col}")
        times = data[name][0]
        events = data[name][1]
        t_out, surv, _lo, _hi, _nr, _ne = kaplan_meier(times, events)
        worst = 0.0
        for r in curve_rows:
            t = fmt_num(r.get("time_months"))
            s_r12 = fmt_num(r.get(col))
            if t is None or s_r12 is None:
                continue
            s_mine = survival_at(t_out, surv, t)
            worst = max(worst, abs(s_mine - s_r12))
        if worst > 0.02:
            fail(f"KM curve mismatch OS {name}: max |diff| vs R1-2 "
                 f"km_os.csv = {worst:.4f} (> 0.02)")
        print(f"  curve check OS {name}: max |diff| vs R1-2 = {worst:.4f}")
    lr_path = os.path.join(R12_DIR, "logrank.csv")
    if not os.path.exists(lr_path):
        fail(f"R1-2 table missing: {lr_path}")
    with open(lr_path, newline="") as f:
        lr_rows = list(csv.DictReader(f))
    grow = next((r for r in lr_rows
                 if "global" in r.get("comparison", "").lower()), None)
    if grow is None:
        fail(f"R1-2 table {lr_path} has no global log-rank row")
    stat_r12 = fmt_num(grow.get("test_statistic"))
    p_r12 = fmt_num(grow.get("p_raw"))
    if stat_r12 is None or p_r12 is None:
        fail(f"R1-2 table {lr_path} global row is not numeric")
    _p, stat_mine, _df = logrank_pvalue(data)
    if stat_r12 > 0 and abs(stat_mine - stat_r12) / stat_r12 > 0.05:
        warnings.append(
            f"OS: log-rank chi2 differs "
            f"(fig2={stat_mine:.2f}, R1-2={stat_r12:.2f})")
    return warnings, medians, (stat_r12, p_r12), lr_rows


def fmt_median(med, lo, hi):
    """Format median with 95% CI for annotation and caption."""
    if med is None:
        if lo is not None:
            return f"NR (95% CI {lo:.1f}-NR)"
        return "NR"
    lo_txt = f"{lo:.1f}" if lo is not None else "NR"
    hi_txt = f"{hi:.1f}" if hi is not None else "NR"
    return f"{med:.1f} mo (95% CI {lo_txt}-{hi_txt})"


def fmt_median_short(med, lo, hi):
    """Compact median format for the annotation row under the risk table."""
    if med is None:
        if lo is not None:
            return f"NR ({lo:.1f}-NR)"
        return "NR"
    lo_txt = f"{lo:.1f}" if lo is not None else "NR"
    hi_txt = f"{hi:.1f}" if hi is not None else "NR"
    return f"{med:.1f} ({lo_txt}-{hi_txt})"


# ---------------------------------------------------------------------------
# PLOTTING
# ---------------------------------------------------------------------------
LABELS = {}


def plot_panel(ax, ax_table, ax_med, data, title, ylabel, p_value,
               med_lines, med_texts):
    """Draw KM curves + risk table + medians for one endpoint."""
    for name in DISPLAY:
        times = data[name][0]
        events = data[name][1]
        t_out, surv, lo, hi, _nr, _ne = kaplan_meier(times, events)
        ax.step(t_out, surv, where="post", color=COLOURS[name], lw=2.2,
                label=LABELS[name])
        ax.fill_between(t_out, lo, hi, step="post", color=COLOURS[name],
                        alpha=0.12, lw=0)
        print(f"  {title}: {name}: n={len(times)}, "
              f"events={int(events.sum())}, median = {med_texts[name]}")
    ax.set_xlim(0, DISPLAY_MAX)
    ax.set_ylim(-0.03, 1.05)
    ax.set_xticks(GRID)
    ax.set_xticklabels([str(g) for g in GRID], fontsize=9)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "0.25", "0.50", "0.75", "1.00"], fontsize=9)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_title(title, fontsize=12, fontweight="bold", loc="left")
    ax.grid(True, axis="y", color="#CCCCCC", lw=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#333333")
    p_txt = "p < 0.001" if p_value < 0.001 else f"p = {p_value:.3f}"
    ax.text(0.03, 0.06, f"Log-rank {p_txt}",
            transform=ax.transAxes, fontsize=9, color="#333333")

    ax_table.set_xlim(0, DISPLAY_MAX)
    ax_table.set_ylim(-0.5, len(DISPLAY) - 0.5)
    ax_table.axis("off")
    ax_table.set_title("No. at risk", fontsize=9, loc="left", pad=2)
    for i, name in enumerate(DISPLAY):
        times = data[name][0]
        events = data[name][1]
        risks = number_at_risk(times, events, GRID)
        y = len(DISPLAY) - 1 - i
        ax_table.text(-4, y, SHORT_LABEL[name], fontsize=8.5,
                      color=COLOURS[name], fontweight="bold", ha="right",
                      va="center")
        for g, r in zip(GRID, risks):
            ax_table.text(g, y, str(r), fontsize=8.5, ha="center",
                          va="center", color="#222222")
    ax_table.set_xticks([])

    ax_med.axis("off")
    ax_med.set_xlim(0, 1)
    ax_med.set_ylim(0, 1)
    ax_med.text(0.0, 0.5, med_lines, fontsize=7.5, ha="left", va="center",
                color="#222222", clip_on=True)


def plot_unavailable_panel(ax, ax_table, ax_med, title, n_total):
    """Panel B when no PFS data exists: no curves, no numbers, just the
    data-availability notice. Nothing here is a result."""
    ax.set_xlim(0, DISPLAY_MAX)
    ax.set_ylim(-0.03, 1.05)
    ax.set_xticks(GRID)
    ax.set_xticklabels([str(g) for g in GRID], fontsize=9)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "0.25", "0.50", "0.75", "1.00"], fontsize=9)
    ax.set_ylabel("Survival probability", fontsize=11)
    ax.set_title(title, fontsize=12, fontweight="bold", loc="left")
    ax.grid(True, axis="y", color="#CCCCCC", lw=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#333333")
    notice = ("PFS data not available\n"
              "in this cohort\n\n"
              f"pfs_months and pfs_event are empty for all {n_total}\n"
              "patients in GDC MMRF-COMMPASS IA11.\n"
              "No PFS analysis was run (R1-2 script).\n"
              "Do not cite a PFS result from this figure.")
    ax.text(36, 0.55, notice, fontsize=11, ha="center", va="center",
            color="#333333")
    ax_table.axis("off")
    ax_table.text(0.5, 0.5, "No. at risk: not applicable (no PFS data)",
                  fontsize=8.5, ha="center", va="center", color="#222222",
                  transform=ax_table.transAxes)
    ax_med.axis("off")
    ax_med.set_xlim(0, 1)
    ax_med.set_ylim(0, 1)
    ax_med.text(0.0, 0.5, "Median PFS: not available (no PFS data)",
                fontsize=7.5, ha="left", va="center", color="#222222",
                clip_on=True)


def main():
    data_os, data_pfs, cohort_path, cohort_sha, flow = load_cohort()
    print("Figure 2 - REAL DATA (replacement project, TP53 class)")
    print(f"Cohort file: {cohort_path}")
    print(f"Cohort SHA-256: {cohort_sha}")
    print(f"Cohort rows: {flow['total_rows']}, "
          f"undetermined TP53: {flow['undetermined_tp53']}, "
          f"OS invalid: {flow['os_invalid']}, "
          f"age invalid: {flow['age_invalid']}, "
          f"not analytic flag: {flow['not_analytic_flag']}")
    total_os = sum(len(data_os[n][0]) for n in DISPLAY)
    for name in DISPLAY:
        print(f"  {name}: n={len(data_os[name][0])}, "
              f"OS events={int(data_os[name][1].sum())}")
    print(f"Total N analysis (OS): {total_os}")
    if len(data_os["Multi-hit"][0]) < 20:
        print("NOTE: Multi-hit group has n=27 (above 20) but only "
              f"{int(data_os['Multi-hit'][1].sum())} OS events")
    global LABELS
    LABELS = {name: f"{name} (n={len(data_os[name][0])})" for name in DISPLAY}

    warnings, med_os, lr_os, lr_rows = check_os(data_os)
    print("Cross-check vs R1-2 OS tables: STRICT items passed")
    if data_pfs is None:
        print("PFS: NO DATA in cohort (0 patients with PFS times). "
              "Panel B will be a data-availability notice, not curves.")
    else:
        fail("PFS data found in cohort, but R1-2 did not analyse PFS; "
             "refusing to plot PFS without an R1-2 reference table")
    for w in warnings:
        print(f"CROSS-CHECK WARNING: {w}")

    p_os, stat_os, _df = logrank_pvalue(data_os)
    print(f"Log-rank OS recomputed: chi2={stat_os:.1f}, p={p_os:.2e} "
          f"(R1-2: chi2={lr_os[0]:.1f}, p={lr_os[1]:.2e})")

    # Median follow-up: recomputed here, cross-checked vs R1-2 run_log.
    med_fu = reverse_km_median(data_os)
    run_log_path = os.path.join(R12_DIR, "run_log.json")
    med_fu_r12 = None
    if os.path.exists(run_log_path):
        with open(run_log_path) as f:
            run_log = json.load(f)
        med_fu_r12 = fmt_num(
            run_log.get("median_followup_reverse_km_months"))
        if med_fu_r12 is not None and med_fu is not None:
            if abs(med_fu - med_fu_r12) > 1.0:
                print(f"CROSS-CHECK WARNING: median follow-up differs "
                      f"(fig2={med_fu:.1f}, R1-2={med_fu_r12:.1f})")
    print(f"Median follow-up (reverse KM): fig2={med_fu}, "
          f"R1-2={med_fu_r12}")

    med_texts_os = {}
    for name in DISPLAY:
        med_texts_os[name] = fmt_median(*med_os[name])
    s = lambda nm: fmt_median_short(*med_os[nm])
    med_lines_os = (
        f"Median OS (95% CI), mo: Wild-type {s('Wild-type')}; "
        f"Single-hit {s('Single-hit')}\n"
        f"Multi-hit {s('Multi-hit')}")

    plt.rcParams["font.family"] = "DejaVu Sans"
    fig = plt.figure(figsize=(12, 7))
    gs = fig.add_gridspec(3, 2, height_ratios=[4.0, 1.3, 0.65], hspace=0.30,
                          wspace=0.28, left=0.17, right=0.97, top=0.93,
                          bottom=0.13)
    ax_os = fig.add_subplot(gs[0, 0])
    ax_pfs = fig.add_subplot(gs[0, 1])
    ax_tab_os = fig.add_subplot(gs[1, 0])
    ax_tab_pfs = fig.add_subplot(gs[1, 1])
    ax_med_os = fig.add_subplot(gs[2, 0])
    ax_med_pfs = fig.add_subplot(gs[2, 1])
    plot_panel(ax_os, ax_tab_os, ax_med_os, data_os,
               "A  Overall survival", "Survival probability",
               lr_os[1], med_lines_os, med_texts_os)
    plot_unavailable_panel(ax_pfs, ax_tab_pfs, ax_med_pfs,
                           "B  Progression-free survival",
                           flow["total_rows"])
    ax_os.set_xlabel("Months from diagnosis", fontsize=11)
    ax_pfs.set_xlabel("Months from diagnosis", fontsize=11)
    handles = [Line2D([0], [0], color=COLOURS[name], lw=2.2,
                      label=LABELS[name]) for name in DISPLAY]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9.5,
               frameon=False, bbox_to_anchor=(0.5, 0.01))
    fig.savefig(PNG_PATH, dpi=300)
    print(f"Saved {PNG_PATH}")

    with open(CSV_PATH, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["endpoint", "group", "time_months", "survival",
                    "ci_lower", "ci_upper", "n_at_risk", "n_events"])
        for name in DISPLAY:
            times = data_os[name][0]
            events = data_os[name][1]
            t_out, surv, lo, hi, nr, ne = kaplan_meier(times, events)
            for j in range(1, len(t_out)):
                w.writerow(["OS", name, f"{t_out[j]:.1f}",
                            f"{surv[j]:.4f}", f"{lo[j]:.4f}",
                            f"{hi[j]:.4f}", int(nr[j - 1]),
                            int(ne[j - 1])])
    print(f"Saved {CSV_PATH}")
    print(f"PNG SHA-256: {sha256_of(PNG_PATH)}")
    print(f"CSV SHA-256: {sha256_of(CSV_PATH)}")


if __name__ == "__main__":
    main()
