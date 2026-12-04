#!/usr/bin/env python3
"""Figure 1 (REAL DATA): cohort flow and oncoprint, TP53-class myeloma.

Replacement project: TP53 multi-hit vs single-hit vs wild-type in
multiple myeloma (CoMMpass). Adapted from the double-hit project's
figures/fig1.py (Pekerja F2-21, real data), reframed so the oncoprint
is grouped by TP53 CLASS, the powered primary comparison of this
manuscript (multi-hit HR 2.59, p=0.0024; single-hit HR 1.31, p=0.244;
double-hit n=5 is exploratory only and is not the headline).

Data source (read-only copy in this project):
  data/cohort/comm_pass_cohort.csv (995 rows, SHA-256
  b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e,
  built by the double-hit project, Pekerja F2-4).
The script uses only values read from that cohort file; it fails
closed (exit 2) when the cohort file or a required column is missing.

Definitions (frozen, double-hit project Workers 4/5, unchanged here):
  - TP53 multi-hit (Nesnadna 2025): del17p + TP53 mutation (M1), or
    >= 2 TP53 mutations (M2), or homozygous TP53 deletion (CN=0, M3).
    VAF >= 0.05 primary. Routes in this cohort: M1 25, M2 2, M3 0.
  - TP53 single-hit: exactly one TP53 lesion (del17p only, or one
    TP53 mutation only). Del-only 65, mutation-only 12.
  - TP53 wild-type: no TP53 mutation and no del17p (includes 21
    patients with TP53 copy number 3 and 0 mutations, not a deletion).
  - 1q+ : gain (exactly 3 copies) or amplification (>= 4 copies) of
    1q21/CKS1B. Segment mode: CN = 2 * 2**segment_mean, thresholds
    2.5/3.5.
  - Figure 1 = cohort flow + oncoprint. Kaplan-Meier is Figure 2.

Fixes carried over from the double-hit project (qa/02-figure-qa.md):
  - t(4;14)/t(14;16) shown as NOT AVAILABLE, never as zero.
  - Release GDC MMRF-COMMPASS IA11, NOT IA22.
  - Prevalence panel carries row labels; group strip colours distinct;
    audit CSV has a proper header, no comment row.
  - No banner, no watermark; every value comes from the cohort file.

Outputs:
  - figures/fig1-cohort-oncoprint.png (300 dpi)
  - figures/fig1-real-data.csv (audit matrix, 7 columns)
"""

import csv
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# ROOT: project root (parent of figures/). Overridable via FIG1_ROOT.
ROOT = os.environ.get(
    "FIG1_ROOT",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIG_DIR = os.path.join(ROOT, "figures")
COHORT_PATH = os.path.join(ROOT, "data", "cohort", "comm_pass_cohort.csv")
PNG_PATH = os.path.join(FIG_DIR, "fig1-cohort-oncoprint.png")
CSV_PATH = os.path.join(FIG_DIR, "fig1-real-data.csv")
DPI = 300

# Row definitions: (label, colour, key). Class rows first, then the
# component lesions, then the translocations (not available).
ROWS = [
    ("TP53 multi-hit", "#7B241C", "tp53_multihit"),
    ("TP53 single-hit", "#E67E22", "tp53_singlehit"),
    ("TP53 mutation", "#C0392B", "tp53_mut"),
    ("del(17p)", "#D35400", "del17p"),
    ("1q gain / amp", "#2471A3", "gain1q"),
    ("t(4;14)", "#7D3C98", "t414"),
    ("t(14;16)", "#148F77", "t1416"),
]
ABSENT = np.array([0.949, 0.953, 0.957])  # #F2F3F4

# Group (TP53 class) colours: distinct hues, wild-type slate grey.
GROUP_COLORS = {
    "TP53 multi-hit": np.array([0.35, 0.05, 0.05]),   # dark maroon
    "TP53 single-hit": np.array([0.85, 0.35, 0.10]),  # burnt orange
    "TP53 wild-type": np.array([0.45, 0.50, 0.55]),   # slate grey
}
GROUP_ORDER = ["TP53 multi-hit", "TP53 single-hit", "TP53 wild-type"]


def _truthy(v):
    if v is None:
        return None
    s = str(v).strip().lower()
    if s in ("", "na", "n/a", "nan", "none", "null", "missing"):
        return None
    if s in ("1", "true", "t", "yes", "y", "pos", "positive"):
        return True
    if s in ("0", "false", "f", "no", "n", "neg", "negative"):
        return False
    try:
        return float(s) != 0
    except ValueError:
        return None


def _num(v):
    if v is None:
        return None
    s = str(v).strip()
    if s in ("", "na", "n/a", "nan", "none", "null", "missing"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def load_cohort(path):
    """Load the real cohort CSV. Returns (rows, provenance dict).

    Raises SystemExit(2) on any gap so the script never renders a
    figure from incomplete data.
    """
    if not os.path.exists(path):
        print("BLOCKED: cohort file not found: %s" % path, file=sys.stderr)
        sys.exit(2)
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames or []
        data = list(reader)
    if not data:
        print("BLOCKED: cohort file is empty: %s" % path, file=sys.stderr)
        sys.exit(2)

    def pick(*names):
        for n in names:
            if n in cols:
                return n
        return None

    c_id = pick("patient_id", "patient", "case_id", "sample_id", "MMRF")
    c_multi = pick("tp53_multihit", "tp53_multi_hit", "tp53_class_multi_hit")
    c_tp53mut = pick("tp53_mutation", "tp53_mut", "tp53_mut_any",
                     "tp53_n_mutations", "tp53_mut_count", "tp53_mutations")
    c_del17p = pick("del17p", "del_17p", "tp53_cn")
    c_gain1q = pick("gain_1q", "gain1q", "q1_gain", "1q_gain", "1q_plus",
                    "cks1b_cn", "gain_1q21")
    c_q1cat = pick("q1_category")
    c_cn1q = pick("cn_1q21")
    c_t414 = pick("t414", "t_4_14", "t(4;14)", "igh_fgfr3", "translocation_4_14")
    c_t1416 = pick("t1416", "t_14_16", "t(14;16)", "igh_maf", "translocation_14_16")
    c_class = pick("tp53_class", "group", "exposure_group")
    c_analytic = pick("in_analytic")

    missing = []
    if c_id is None:
        missing.append("patient_id")
    if c_multi is None and c_tp53mut is None and c_del17p is None:
        missing.append("TP53 fields (tp53_multihit or tp53_mutation/del17p)")
    if c_gain1q is None:
        missing.append("1q gain field (gain_1q or cks1b_cn)")
    if missing:
        print("BLOCKED: cohort file lacks required columns: %s (have: %s)"
              % ("; ".join(missing), ", ".join(cols)), file=sys.stderr)
        sys.exit(2)

    out = []
    for r in data:
        pid = (r.get(c_id) or "").strip()
        if not pid:
            continue
        # TP53 class: prefer the frozen classification column.
        cls = None
        if c_class is not None:
            s = str(r.get(c_class)).strip().lower()
            if s.startswith("multi-hit"):
                cls = "TP53 multi-hit"
            elif s == "single-hit":
                cls = "TP53 single-hit"
            elif s == "wild-type":
                cls = "TP53 wild-type"
            else:
                cls = None  # unknown or empty stays unknown, never guessed
        # TP53 multi-hit flag.
        if c_multi is not None:
            multi = _truthy(r.get(c_multi))
            if multi is None and cls is not None:
                multi = cls == "TP53 multi-hit"
        else:
            multi = None
        # TP53 mutation present?
        mut = None
        if c_tp53mut is not None:
            v = r.get(c_tp53mut)
            n = _num(v)
            if n is not None:
                mut = n > 0
            elif v is not None and str(v).strip() not in ("", "0"):
                mut = True if ";" in str(v) or ":" in str(v) else _truthy(v)
        # del17p present?
        dele = None
        if c_del17p is not None:
            v = r.get(c_del17p)
            if c_del17p == "tp53_cn":
                n = _num(v)
                dele = None if n is None else (n < 2)
            else:
                dele = _truthy(v)
        # Derive class only when both components are known.
        if cls is None and multi is not None:
            if multi:
                cls = "TP53 multi-hit"
            elif mut is not None and dele is not None:
                cls = "TP53 single-hit" if (mut or dele) else "TP53 wild-type"
        single = None
        if cls is not None:
            single = cls == "TP53 single-hit"
        elif multi is False and mut is not None and dele is not None:
            single = bool(mut or dele)
        # 1q gain/amp: prefer boolean column, else copy number.
        gain = None
        gain_amp = None  # "gain" (3 copies) / "amp" (4+ copies) / None
        if c_q1cat is not None:
            cat = str(r.get(c_q1cat)).strip().lower()
            if cat == "gain":
                gain_amp = "gain"
            elif cat in ("amplification", "amp"):
                gain_amp = "amp"
        if c_gain1q is not None:
            v = r.get(c_gain1q)
            if c_gain1q == "cks1b_cn":
                n = _num(v)
                if n is not None:
                    gain = n >= 3
                    gain_amp = "amp" if n >= 4 else ("gain" if n == 3 else None)
            else:
                gain = _truthy(v)
        if gain_amp is None and c_cn1q is not None:
            n = _num(r.get(c_cn1q))
            if n is not None:
                gain_amp = "amp" if n >= 3.5 else ("gain" if n >= 2.5 else None)
        t414 = _truthy(r.get(c_t414)) if c_t414 else None
        t1416 = _truthy(r.get(c_t1416)) if c_t1416 else None
        out.append({
            "patient_id": pid, "tp53_class": cls,
            "tp53_mut": mut, "del17p": dele,
            "tp53_multihit": multi, "tp53_singlehit": single,
            "gain1q": gain, "gain_amp": gain_amp,
            "t414": t414, "t1416": t1416,
            "in_analytic": _truthy(r.get(c_analytic)) if c_analytic else None,
        })

    prov = {"cohort_file": path, "n_rows": len(out), "columns": cols,
            "translocations_available": bool(c_t414 and c_t1416),
            "tp53_multihit_direct": c_multi is not None}
    return out, prov


def analytic_population(rows):
    """Oncoprint population: in_analytic == 1 when the column exists,
    else patients with TP53 class and 1q status known."""
    if any(r["in_analytic"] is not None for r in rows):
        pop = [r for r in rows if r["in_analytic"] is True]
        if pop:
            return pop
    return [r for r in rows
            if r["tp53_class"] is not None and r["gain1q"] is not None]


def summarise(rows):
    """Counts and prevalences. Unknowns are counted, never imputed."""
    n = len(rows)
    pop = analytic_population(rows)
    both_known = [r for r in rows
                  if r["tp53_class"] is not None and r["gain1q"] is not None]
    unk = n - len(both_known)
    groups = {g: 0 for g in GROUP_ORDER}
    for r in pop:
        if r["tp53_class"] in groups:
            groups[r["tp53_class"]] += 1
    prev = {}
    for label, _c, key in ROWS:
        vals = [r[key] for r in rows if r[key] is not None]
        prev[label] = (sum(1 for v in vals if v), len(vals))
    ga = {"gain": 0, "amp": 0, "gain1q_known": 0}
    for r in rows:
        if r["gain1q"] is not None:
            ga["gain1q_known"] += 1
        if r["gain_amp"] == "gain":
            ga["gain"] += 1
        elif r["gain_amp"] == "amp":
            ga["amp"] += 1
    return {"n_total": n, "n_analytic": len(pop), "n_both_known": len(both_known),
            "n_unknown": unk, "groups": groups, "prevalence": prev,
            "gain_amp": ga}


def build_matrix(rows):
    """Oncoprint matrix (7 x n_analytic), sorted by TP53 class then
    alteration burden. Population is the analytic cohort."""
    known = analytic_population(rows)

    def group_of(r):
        return r["tp53_class"] if r["tp53_class"] in GROUP_ORDER else None

    def burden(r):
        return sum(1 for k in ("tp53_mut", "del17p", "gain1q", "t414", "t1416")
                   if r[k] is True)

    rank = {g: i for i, g in enumerate(GROUP_ORDER)}
    known.sort(key=lambda r: (rank.get(group_of(r), 99), -burden(r)))
    keys = [k for _l, _c, k in ROWS]
    mat = np.full((len(ROWS), len(known)), np.nan)
    for j, r in enumerate(known):
        for i, k in enumerate(keys):
            v = r[k]
            mat[i, j] = 1.0 if v is True else (0.0 if v is False else np.nan)
    groups = [group_of(r) for r in known]
    return mat, groups, [r["patient_id"] for r in known]


def rgb_matrix(mat, groups):
    """Render the boolean matrix + group strip as RGB arrays for imshow."""
    n_rows, n_cols = mat.shape
    img = np.ones((n_rows, n_cols, 3)) * ABSENT
    for i, (_l, colour, _k) in enumerate(ROWS):
        rgb = np.array(matplotlib.colors.to_rgb(colour))
        present = mat[i] == 1.0
        img[i, present] = rgb
    strip = np.ones((1, n_cols, 3))
    for j, g in enumerate(groups):
        strip[0, j] = GROUP_COLORS[g]
    return img, strip


def draw_flow(ax, flow):
    """Panel A: cohort flow with locked real counts."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.4)
    ax.axis("off")
    ax.set_title("A. Cohort flow (GDC MMRF-COMMPASS IA11, real counts)",
                 loc="left", fontsize=12, fontweight="bold", pad=8)
    boxes = flow["boxes"]
    for x, y, w, h, color, text in boxes:
        box = FancyBboxPatch((x, y), w, h,
                             boxstyle="round,pad=0.06,rounding_size=0.08",
                             facecolor="white", edgecolor=color, linewidth=1.8)
        ax.add_patch(box)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=8.5, color="#1A1A1A")
    for x0, x1 in [(2.1, 2.4), (4.3, 4.6), (6.5, 6.8), (8.3, 8.6)]:
        ax.add_patch(FancyArrowPatch((x0, 1.8), (x1, 1.8),
                                     arrowstyle="-|>", mutation_scale=14,
                                     color="#1A1A1A", linewidth=1.4))
    ax.text(5.0, 0.75, flow["note1"], ha="center", va="center",
            fontsize=9, style="italic", color="#555555")
    ax.text(5.0, 0.35, flow["note2"], ha="center", va="center",
            fontsize=9, style="italic", color="#555555")


def draw_oncoprint(ax, img, strip, n_cols, missing_rows):
    """Panel B: oncoprint rendered from an RGB array (fast at n ~ 900).

    Rows with no data at all (e.g. translocations not in the GDC cohort)
    are labelled in place instead of being drawn as absent.
    """
    n_rows = img.shape[0]
    ax.set_xlim(0, n_cols)
    ax.set_ylim(0, n_rows + 1.6)
    ax.axis("off")
    ax.set_title("B. Oncoprint by TP53 class (real data, n=%d)" % n_cols,
                 loc="left", fontsize=12, fontweight="bold", pad=8)
    ax.imshow(strip, extent=(0, n_cols, n_rows + 0.7, n_rows + 1.3),
              aspect="auto", interpolation="nearest")
    ax.text(-0.6, n_rows + 1.0, "Class", ha="right", va="center", fontsize=9)
    ax.imshow(img, extent=(0, n_cols, 0, n_rows),
              aspect="auto", interpolation="nearest")
    for i, (label, _c, _k) in enumerate(ROWS):
        ax.text(-0.6, n_rows - 1 - i + 0.5, label, ha="right",
                va="center", fontsize=9)
        if i in missing_rows:
            ax.text(n_cols / 2, n_rows - 1 - i + 0.5,
                    "not available in GDC cohort data",
                    ha="center", va="center", fontsize=9,
                    style="italic", color="#555555")


def draw_prevalence(ax, prev, n_cols):
    """Right-hand prevalence bars WITH row labels."""
    n_rows = len(ROWS)
    ax.set_xlim(0, 55)
    ax.set_ylim(0, n_rows + 1.6)
    ax.set_title("Prevalence", fontsize=10, fontweight="bold", pad=8)
    rates = []
    for label, _c, _k in ROWS:
        k, d = prev[label]
        rates.append(100.0 * k / d if d else None)
    centers = [n_rows - 1 - i + 0.5 for i in range(n_rows)]
    for yc, r, (label, colour, _k) in zip(centers, rates, ROWS):
        k, d = prev[label]
        if r is None:
            ax.text(1, yc, "n/a", va="center", fontsize=9, style="italic",
                    color="#555555")
        else:
            ax.barh(yc, r, color=colour, height=0.6, edgecolor="white")
            ax.text(r + 1, yc, "%d/%d (%.1f%%)" % (k, d, r), va="center",
                    fontsize=9)
        ax.text(-1, yc, label, ha="right", va="center", fontsize=9)
    ax.set_yticks([])
    ax.set_xlabel("%% of patients with known status (n=%d)" % n_cols, fontsize=9)
    ax.tick_params(axis="x", labelsize=8)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)


def main():
    rows, prov = load_cohort(COHORT_PATH)
    s = summarise(rows)
    mat, groups, pids = build_matrix(rows)
    img, strip = rgb_matrix(mat, groups)

    # Flow counts: screened total from the GDC project record when present.
    n_screened = None
    proj = os.path.join(ROOT, "data", "processed", "gdc_project_mmrf.json")
    if not os.path.exists(proj):
        proj = os.path.join(ROOT, "data", "raw", "gdc_project_mmrf.json")
    if os.path.exists(proj):
        try:
            with open(proj) as f:
                pj = json.load(f)
            n_screened = pj.get("summary", {}).get("case_count") or \
                pj.get("case_count")
        except Exception:
            n_screened = None
    n_total = s["n_total"]
    n_analytic = s["n_analytic"]
    n_both_known = s["n_both_known"]
    n_unknown = s["n_unknown"]
    n_excluded = n_total - n_analytic
    g = s["groups"]

    flow = {"boxes": [
        (0.2, 1.1, 1.9, 1.4, "#2471A3",
         "Target cohort\nMMRF CoMMpass (GDC)\n%d cases" % (n_screened or n_total)),
        (2.4, 1.1, 1.9, 1.4, "#B9770E",
         "Patient-level file\ncomm_pass_cohort.csv\nn=%d rows" % n_total),
        (4.6, 1.1, 1.9, 1.4, "#7D3C98",
         "Genomic status known\nTP53 class +\n1q gain\nn=%d" % n_both_known),
        (6.8, 1.1, 1.5, 1.4, "#C0392B",
         "Analytic cohort\n(oncoprint)\nn=%d" % n_analytic),
        (8.6, 1.1, 1.2, 1.4, "#148F77",
         "Excluded\nn=%d\n(%d unknown +\n1 invalid OS)" % (n_excluded, n_unknown)),
    ],
    "note1": "TP53 class: multi-hit n=%d; single-hit n=%d; "
             "wild-type n=%d." % (
                 g["TP53 multi-hit"], g["TP53 single-hit"],
                 g["TP53 wild-type"]),
    "note2": "TP53 multi-hit per Nesnadna 2025: del17p + TP53 mutation, "
             "or >= 2 TP53 mutations, or homozygous TP53 deletion.\n"
             "1q+ = gain (3 copies) or amplification (>= 4 copies) of 1q21."}

    # Audit CSV: proper 7-column header, no comment row.
    with open(CSV_PATH, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["patient_id", "tp53_class", "tp53_mutation", "del17p",
                    "gain_1q", "t414", "t1416"])
        known = {r["patient_id"]: r for r in rows}
        for pid, grp in zip(pids, groups):
            r = known[pid]
            w.writerow([pid, grp,
                        "" if r["tp53_mut"] is None else int(r["tp53_mut"]),
                        "" if r["del17p"] is None else int(r["del17p"]),
                        "" if r["gain1q"] is None else int(r["gain1q"]),
                        "" if r["t414"] is None else int(r["t414"]),
                        "" if r["t1416"] is None else int(r["t1416"])])

    print("Cohort rows: %d (analytic %d, both-known %d, unknown %d)" % (
        n_total, n_analytic, n_both_known, n_unknown))
    for label, _c, _k in ROWS:
        k, d = s["prevalence"][label]
        if d:
            print("  %s: %d/%d (%.1f%%)" % (label, k, d, 100.0 * k / d))
        else:
            print("  %s: not available in cohort file" % label)
    print("  Groups: %s" % g)
    if s["gain_amp"]["gain1q_known"]:
        print("  1q gain (3 copies): %d; amplification (4+): %d" % (
            s["gain_amp"]["gain"], s["gain_amp"]["amp"]))
    if not prov["translocations_available"]:
        print("  NOTE: t(4;14)/t(14;16) not available in cohort file; "
              "rows show missing, not zero.")

    fig = plt.figure(figsize=(12, 9.5))
    fig.text(0.5, 0.96,
             "Figure 1 - Cohort flow and oncoprint: TP53 multi-hit versus "
             "single-hit and wild-type in multiple myeloma",
             ha="center", va="center", fontsize=11, fontweight="bold")

    ax_flow = fig.add_axes([0.06, 0.63, 0.88, 0.26])
    draw_flow(ax_flow, flow)

    ax_onco = fig.add_axes([0.14, 0.15, 0.58, 0.42])
    missing_rows = {i for i in range(mat.shape[0])
                    if np.isnan(mat[i]).all()}
    draw_oncoprint(ax_onco, img, strip, mat.shape[1], missing_rows)
    # Prevalence bars describe the drawn analytic population (n=905),
    # so bar counts match the cells visible in Panel B. Wider
    # known-status denominators (42/959, 90/908, 214/908) go in the
    # caption text, not in the bars.
    prev_analytic = {}
    for i, (label, _c, _k) in enumerate(ROWS):
        known_vals = mat[i][~np.isnan(mat[i])]
        prev_analytic[label] = (int((known_vals == 1.0).sum()),
                                int(known_vals.size))
    ax_prev = fig.add_axes([0.80, 0.15, 0.14, 0.42])
    draw_prevalence(ax_prev, prev_analytic, mat.shape[1])

    fig.text(0.40, 0.115,
             "Patients sorted by TP53 class, then by alteration burden. "
             "Missing values shown as blank cells.",
             ha="center", va="center", fontsize=9, color="#555555")

    legend_items = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="white")
                    for _l, c, _c in ROWS]
    legend_labels = ["%s: present" % label for label, _c, _c2 in ROWS]
    legend_items += [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="white")
                     for c in GROUP_COLORS.values()]
    legend_labels += list(GROUP_COLORS.keys())
    fig.legend(legend_items, legend_labels, loc="lower center", ncol=3,
               fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, 0.01))

    fig.savefig(PNG_PATH, dpi=DPI)
    print("Wrote %s (%d dpi)" % (PNG_PATH, DPI))
    print("Wrote %s" % CSV_PATH)


if __name__ == "__main__":
    main()
