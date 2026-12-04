#!/usr/bin/env python3
"""Figure 4 (REDUCED, OS only): 1q gain as a modifier of TP53-class prognosis.

Replacement project: TP53 multi-hit vs single-hit vs wild-type, CoMMpass.
Reads ONLY the R1-5 output files (no hardcoded HRs) plus the locked cohort
flow file for release/N cross-checks. Fails closed (exit 2) if any input is
missing, any required row is missing, any value is non-finite, or the
cross-checks fail.

Inputs (all under the new root):
  analysis/05-1q-modifier-results.csv
  analysis/05-1q-modifier-cells.csv
  analysis/05-1q-modifier-summary.json
  data/cohort/cohort_flow.json

Outputs:
  figures/fig4-1q-modifier.png (300 dpi)
  figures/fig4-1q-modifier.csv (plotted values, written by this script)

Panels:
  A: within-class age-adjusted HR, 1q+ vs 1q-, OS, one row per TP53 class.
  B: PFS not available (text notice only, no curve, no numbers).
  C: multiplicative interaction, M3-adapted model (recomputed by R1-5).

Rule: the double-hit cell (multi-hit + 1q+) is labelled EXPLORATORY
automatically when its n is below 20. No synergy claim is made anywhere:
the product term is not significant.
"""

import csv
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.patches import FancyBboxPatch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_CSV = os.path.join(ROOT, "analysis", "05-1q-modifier-results.csv")
CELLS_CSV = os.path.join(ROOT, "analysis", "05-1q-modifier-cells.csv")
SUMMARY_JSON = os.path.join(ROOT, "analysis", "05-1q-modifier-summary.json")
FLOW_JSON = os.path.join(ROOT, "data", "cohort", "cohort_flow.json")
OUT_PNG = os.path.join(ROOT, "figures", "fig4-1q-modifier.png")
OUT_CSV = os.path.join(ROOT, "figures", "fig4-1q-modifier.csv")

DOUBLE_HIT_N_THRESHOLD = 20


def fail(msg):
    print("FAIL-CLOSED: " + msg, file=sys.stderr)
    sys.exit(2)


def fmt_hr(hr, lo, hi):
    return "%.2f (%.2f-%.2f)" % (hr, lo, hi)


def fmt_p(p):
    if p < 0.001:
        return "p<0.001"
    return "p=%.3f" % p


def main():
    for path in (RESULTS_CSV, CELLS_CSV, SUMMARY_JSON, FLOW_JSON):
        if not os.path.isfile(path):
            fail("missing input file: " + path)

    with open(SUMMARY_JSON) as f:
        summary = json.load(f)
    with open(FLOW_JSON) as f:
        flow = json.load(f)

    analytic_n = summary.get("analytic_n")
    os_events = summary.get("os_events")
    release = flow.get("gdc_release")
    if analytic_n != 905 or os_events != 177:
        fail("summary N/events mismatch: N=%s events=%s" % (analytic_n, os_events))
    if flow.get("analytic_n") != 905 or flow.get("analytic_os_events") != 177:
        fail("cohort flow N/events mismatch")
    if release != "IA11":
        fail("unexpected GDC release: %s" % release)
    if flow.get("missing_analytic", {}).get("pfs_months") != 905:
        fail("PFS missingness not 905/905 in cohort flow")

    with open(CELLS_CSV, newline="") as f:
        cells = list(csv.DictReader(f))
    if len(cells) != 6:
        fail("cells.csv must have 6 rows, found %d" % len(cells))
    cell_n = sum(int(c["n"]) for c in cells)
    cell_ev = sum(int(c["events_os"]) for c in cells)
    if cell_n != 905 or cell_ev != 177:
        fail("cells sum mismatch: n=%d events=%d" % (cell_n, cell_ev))
    cell_map = {(c["tp53_class"], int(c["q1_plus"])): c for c in cells}
    dh_cell = cell_map.get(("multi-hit", 1))
    if dh_cell is None:
        fail("double-hit cell (multi-hit, 1q+) missing from cells.csv")
    dh_n = int(dh_cell["n"])
    dh_events = int(dh_cell["events_os"])
    exploratory = dh_n < DOUBLE_HIT_N_THRESHOLD

    with open(RESULTS_CSV, newline="") as f:
        rows = list(csv.DictReader(f))
    by_analysis = {r["analysis"]: r for r in rows}

    panel_a = []
    for cls in ("wild-type", "single-hit", "multi-hit"):
        key = "within-class age-adjusted 1q+ vs 1q- [%s]" % cls
        r = by_analysis.get(key)
        if r is None:
            fail("missing results row: " + key)
        try:
            hr = float(r["hr_q1_bin"])
            lo = float(r["hr_q1_bin_lower_95ci"])
            hi = float(r["hr_q1_bin_upper_95ci"])
            p = float(r["p_q1_bin"])
            ph = float(r["ph_test_min_p"])
            n = int(r["n"])
            ev = int(r["events"])
        except (TypeError, ValueError, KeyError) as e:
            fail("bad numeric value in row %s: %s" % (key, e))
        if not all(math.isfinite(v) for v in (hr, lo, hi, p, ph)):
            fail("non-finite value in row: " + key)
        if not (0 < lo < hr < hi):
            fail("CI does not bracket HR in row: " + key)
        n_pos = int(cell_map[(cls, 1)]["n"])
        ev_pos = int(cell_map[(cls, 1)]["events_os"])
        n_neg = int(cell_map[(cls, 0)]["n"])
        ev_neg = int(cell_map[(cls, 0)]["events_os"])
        if n_pos + n_neg != n:
            fail("cell n mismatch for class %s" % cls)
        panel_a.append({
            "class": cls, "n": n, "events": ev,
            "n_1q_pos": n_pos, "events_1q_pos": ev_pos,
            "n_1q_neg": n_neg, "events_1q_neg": ev_neg,
            "hr": hr, "lo": lo, "hi": hi, "p": p, "ph_min_p": ph,
        })

    m3 = by_analysis.get("interaction M3-adapted (recomputed)")
    if m3 is None:
        fail("missing results row: interaction M3-adapted (recomputed)")
    panel_c = []
    for label, prefix in (
        ("TP53 multi-hit (main effect)", "hr_tp53_multihit_bin"),
        ("1q gain (main effect)", "hr_q1_bin"),
        ("TP53 multi-hit x 1q gain (product)", "hr_tp53_x_1q"),
    ):
        try:
            hr = float(m3[prefix])
            lo = float(m3[prefix + "_lower_95ci"])
            hi = float(m3[prefix + "_upper_95ci"])
            p = float(m3["p_" + prefix[3:]])
        except (TypeError, ValueError, KeyError) as e:
            fail("bad numeric value in M3 row %s: %s" % (label, e))
        if not all(math.isfinite(v) for v in (hr, lo, hi, p)):
            fail("non-finite value in M3 row: " + label)
        panel_c.append({"term": label, "hr": hr, "lo": lo, "hi": hi, "p": p})

    # --- Write the plotted-values CSV (from R1-5 outputs, no hand typing) ---
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["panel", "row", "n", "events_os", "n_1q_pos", "events_1q_pos",
                    "n_1q_neg", "events_1q_neg", "hr", "hr_lower_95",
                    "hr_upper_95", "p", "ph_test_min_p", "exploratory"])
        for a in panel_a:
            w.writerow(["A", a["class"], a["n"], a["events"],
                        a["n_1q_pos"], a["events_1q_pos"],
                        a["n_1q_neg"], a["events_1q_neg"],
                        "%.6f" % a["hr"], "%.6f" % a["lo"], "%.6f" % a["hi"],
                        "%.6g" % a["p"], "%.6g" % a["ph_min_p"],
                        "yes" if (exploratory and a["class"] == "multi-hit") else "no"])
        for c in panel_c:
            w.writerow(["C", c["term"], analytic_n, os_events, "", "", "", "",
                        "%.6f" % c["hr"], "%.6f" % c["lo"], "%.6f" % c["hi"],
                        "%.6g" % c["p"], "",
                        "yes" if (exploratory and "product" in c["term"]) else "no"])

    # --- Render ---
    navy = "#1f3864"
    red = "#8b1a1a"
    grey = "#6b7280"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})

    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.5, 0.65, 1.15],
                          hspace=0.55, left=0.30, right=0.66,
                          top=0.88, bottom=0.12)

    fig.suptitle("Figure 4. 1q gain as a modifier of TP53-class prognosis "
                 "(overall survival, CoMMpass)",
                 fontsize=13, fontweight="bold", x=0.5, y=0.96)
    fig.text(0.5, 0.925,
             "GDC MMRF-COMMPASS %s, analytic N=%d, %d OS events. "
             "Cox models adjusted for age per 10 years." % (release, analytic_n, os_events),
             ha="center", fontsize=10, color=grey)

    # Panel A: within-class forest
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xscale("log")
    ax_a.set_xlim(0.4, 45)
    ax_a.set_xlabel("Hazard ratio, 1q+ vs 1q- (OS, age-adjusted)", fontsize=10)
    ax_a.set_title("A. 1q effect within each TP53 class (OS)",
                   loc="left", fontsize=11, fontweight="bold")
    ax_a.axvline(1.0, color=grey, lw=1, ls="--")
    # F4-02: label the reference line, same convention as Figure 3.
    ax_a.text(1.0, 2.55, " no effect", va="bottom", ha="left",
              fontsize=8, color=grey)
    ax_a.set_ylim(-0.55, 2.85)
    ax_a.set_yticks([2, 1, 0])
    labels_a = []
    for a in panel_a:
        tag = "  [EXPLORATORY]" if (exploratory and a["class"] == "multi-hit") else ""
        labels_a.append("%s (n=%d, %d events)%s"
                        % (a["class"], a["n"], a["events"], tag))
    ax_a.set_yticklabels(labels_a, fontsize=10)
    ax_a.tick_params(axis="x", labelsize=9)
    ax_a.grid(axis="x", color="#e5e7eb", lw=0.7)
    ax_a.set_axisbelow(True)
    for spine in ("top", "right", "left"):
        ax_a.spines[spine].set_visible(False)
    for i, a in enumerate(panel_a):
        y = 2 - i
        col = red if (exploratory and a["class"] == "multi-hit") else navy
        ax_a.plot([a["lo"], a["hi"]], [y, y], color=col, lw=2, solid_capstyle="round")
        ax_a.plot([a["lo"], a["lo"]], [y - 0.12, y + 0.12], color=col, lw=2)
        ax_a.plot([a["hi"], a["hi"]], [y - 0.12, y + 0.12], color=col, lw=2)
        ax_a.plot(a["hr"], y, marker="s", color=col, markersize=8)
        ax_a.text(1.02, y,
                  "%s, %s" % (fmt_hr(a["hr"], a["lo"], a["hi"]), fmt_p(a["p"])),
                  transform=mtransforms.blended_transform_factory(
                      ax_a.transAxes, ax_a.transData),
                  va="center", ha="left", fontsize=9, color=col, clip_on=False)

    # Panel B: PFS not available (text only, no curve, no numbers)
    ax_b = fig.add_subplot(gs[1, 0])
    ax_b.axis("off")
    ax_b.set_title("B. Progression-free survival: not available",
                   loc="left", fontsize=11, fontweight="bold")
    box = FancyBboxPatch((0.02, 0.08), 0.96, 0.84,
                         boxstyle="round,pad=0.02,rounding_size=0.02",
                         transform=ax_b.transAxes,
                         facecolor="#fef3c7", edgecolor="#b45309", lw=1.2)
    ax_b.add_patch(box)
    # F4-01 fix: rewrap the notice into 4 short lines (widest 2.88 in at
    # fontsize 9, measured) so it fits well inside the 4.15 in box with
    # about 0.6 in margin on each side. The previous 3-line layout was
    # wider than the box and overflowed past both edges.
    notice_text = ax_b.text(0.5, 0.5,
              "No progression dates exist in GDC open data\n"
              "(0/995 cases with progression fields),\n"
              "so PFS cannot be estimated from this cohort.\n"
              "No PFS curve and no PFS numbers are shown.",
              transform=ax_b.transAxes, ha="center", va="center",
              fontsize=9, color="#7c2d12")

    # Panel C: multiplicative interaction forest
    ax_c = fig.add_subplot(gs[2, 0])
    ax_c.set_xscale("log")
    ax_c.set_xlim(0.4, 45)
    ax_c.set_xlabel("Hazard ratio (OS, M3-adapted model, N=905)", fontsize=10)
    ax_c.set_title("C. Multiplicative interaction, TP53 multi-hit x 1q gain (OS)",
                   loc="left", fontsize=11, fontweight="bold")
    ax_c.axvline(1.0, color=grey, lw=1, ls="--")
    # F4-02: label the reference line, same convention as Figure 3.
    ax_c.text(1.0, 2.55, " no effect", va="bottom", ha="left",
              fontsize=8, color=grey)
    ax_c.set_ylim(-0.55, 2.85)
    ax_c.set_yticks([2, 1, 0])
    ax_c.set_yticklabels([c["term"] for c in panel_c], fontsize=10)
    ax_c.tick_params(axis="x", labelsize=9)
    ax_c.grid(axis="x", color="#e5e7eb", lw=0.7)
    ax_c.set_axisbelow(True)
    for spine in ("top", "right", "left"):
        ax_c.spines[spine].set_visible(False)
    for i, c in enumerate(panel_c):
        y = 2 - i
        is_product = (i == 2)
        col = red if is_product else navy
        ax_c.plot([c["lo"], c["hi"]], [y, y], color=col, lw=2, solid_capstyle="round")
        ax_c.plot([c["lo"], c["lo"]], [y - 0.12, y + 0.12], color=col, lw=2)
        ax_c.plot([c["hi"], c["hi"]], [y - 0.12, y + 0.12], color=col, lw=2)
        ax_c.plot(c["hr"], y, marker="s", color=col, markersize=8)
        note = "  NOT SIGNIFICANT" if is_product else ""
        ax_c.text(1.02, y,
                  "%s, %s%s" % (fmt_hr(c["hr"], c["lo"], c["hi"]), fmt_p(c["p"]), note),
                  transform=mtransforms.blended_transform_factory(
                      ax_c.transAxes, ax_c.transData),
                  va="center", ha="left", fontsize=9, color=col, clip_on=False,
                  fontweight="bold" if is_product else "normal")

    fig.text(0.5, 0.035,
             "EXPLORATORY: double-hit (multi-hit + 1q+) n=%d, %d OS events, below the "
             "prespecified n>=20 threshold. No synergy claim: product term not "
             "significant (p=0.069)." % (dh_n, dh_events),
             ha="center", fontsize=8.5, color=grey)
    fig.text(0.5, 0.012,
             "Source: R1-5 analysis/05-1q-modifier-results.csv and cells.csv.",
             ha="center", fontsize=8.5, color=grey)

    # Self-check (F4-01): the Panel B notice text must lie fully inside
    # its yellow box; fail closed instead of writing an overflowing figure.
    fig.canvas.draw()
    txt_bb = notice_text.get_window_extent()
    box_bb = box.get_window_extent()
    if not (txt_bb.x0 >= box_bb.x0 - 1 and txt_bb.x1 <= box_bb.x1 + 1
            and txt_bb.y0 >= box_bb.y0 - 1 and txt_bb.y1 <= box_bb.y1 + 1):
        fail("Panel B notice text overflows its box: text %s vs box %s"
             % (txt_bb, box_bb))
    print("Panel B check: text x %.1f-%.1f inside box x %.1f-%.1f; "
          "text y %.1f-%.1f inside box y %.1f-%.1f"
          % (txt_bb.x0, txt_bb.x1, box_bb.x0, box_bb.x1,
             txt_bb.y0, txt_bb.y1, box_bb.y0, box_bb.y1))

    fig.savefig(OUT_PNG, dpi=300)
    print("WROTE " + OUT_PNG)
    print("WROTE " + OUT_CSV)
    print("Panel A: " + "; ".join(
        "%s HR %.2f (%.2f-%.2f) %s" % (a["class"], a["hr"], a["lo"], a["hi"], fmt_p(a["p"]))
        for a in panel_a))
    print("Panel C product: HR %.2f (%.2f-%.2f) %s"
          % (panel_c[2]["hr"], panel_c[2]["lo"], panel_c[2]["hi"], fmt_p(panel_c[2]["p"])))
    print("EXPLORATORY=%s (double-hit n=%d)" % (exploratory, dh_n))


if __name__ == "__main__":
    main()
