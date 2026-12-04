#!/usr/bin/env python3
"""Figure 7: Violin plots of CKS1B expression and TP53 signature by subgroup.

Replacement project: TP53 Multi-Hit Versus Single-Hit and
Wild-Type in Multiple Myeloma: A CoMMpass Prognostic Analysis.
Pekerja R1-16, fase 1 proyek pengganti. Adapted from the F2-26
render of the double-hit project; input data are unchanged real
data, only labels and framing are adapted.

DATA: GSE136337 (GPL27143, Affymetrix U133 Plus 2.0, CD138+ myeloma
plasma cells, log2 RMA intensities, n = 426, PMID 33147277). Built
by figures/build_fig6_fig7_real.py in the double-hit project from
data/validation/GSE136337_series_matrix.txt.gz using the group
definitions of analysis/11-de-analysis.py (Worker 11). It is a
GSE136337 figure, labelled as such. It is NOT a CoMMpass figure.

WHY A PROXY FIGURE: the CoMMpass primary exposure of this
manuscript is the TP53 class (multi-hit n = 27, single-hit n = 77,
wild-type n = 801, analytic N = 905, GDC MMRF-COMMPASS IA11).
GSE136337 has no TP53 mutation data, so the CoMMpass TP53 classes
cannot be derived there. The four groups below are del17p/1q
proxies, and the mapping to the CoMMpass classes is approximate
only:
  - DH proxy = del17p AND amp1q (n = 4): closest observable
    analogue of multi-hit plus 1q, but it is NOT multi-hit.
  - del17p only (n = 14): closest analogue of del-only single-hit
    (65 of the 77 CoMMpass single-hit patients are del-only).
  - 1q+ only (n = 99) and Neither (n = 309): no del17p, so
    wild-type-enriched, but mutation status is unknown, so they
    are NOT wild-type.
Do not read this figure as a comparison of the CoMMpass TP53
classes. It is supporting evidence only.

NO DOUBLE-HIT SIGNATURE IS CLAIMED: Worker 11 found 0 genes passing
both tests (limma FDR < 0.05 AND Welch FDR < 0.05) for DH vs rest
(C1) and DH vs neither (C2) at n = 4. The DH proxy violin (n = 4)
is not interpretable as a distribution shape; individual patient
values are plotted as dots in every group so the n = 4 group can
be read as four points. Kruskal-Wallis p values are computed across
the four groups and are not significant in either panel; with the
DH proxy group at n = 4 they must not be overinterpreted.

PANELS:
  A. CKS1B expression, log2 RMA intensity. The 1q21 dose control
     FAILED in Worker 11 (CKS1B log2FC -0.05, C4 amp1q vs rest,
     p = 0.62), so no dose effect is claimed.
  B. TP53 signature score, mean z-score of CDKN1A, MDM2 and BAX
     only. BBC3 is ABSENT from the GPL27143 gene annotation in this
     matrix, so the planned 4-gene list could not be used as written.

CoMMpass RNA-seq note: gene-level CoMMpass counts are open in GDC
(F2-10: 859 Gene Expression Quantification files, all open), so the
old "CoMMpass DE is BLOCKED" claim no longer holds for gene-level
counts. The counts matrix had not been downloaded and built when
this figure was made, so GSE136337 is the expression cohort for
now; a CoMMpass DE rerun is pending in this project.

INPUT: figures/fig7-input.csv (long format, required). Columns:
    sample_id, subgroup, cks1b, tp53_signature
If the CSV is missing or unreadable the script FAILS (exit 2).
There is no synthetic fallback in this version.

OUTPUT: figures/fig7-violin.png (300 dpi, ~10 x 5.2 in).

RUN: python3 figures/fig7.py

STYLE: journal-ready, no em dash anywhere, sans-serif, two panels,
median dot plus interquartile bar inside each violin, individual
patient values as dots.
"""

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT_CSV = os.path.join(HERE, "fig7-input.csv")
OUTPUT_PNG = os.path.join(HERE, "fig7-violin.png")

SUBGROUPS = [
    "DH proxy",
    "del17p only",
    "1q+ only",
    "Neither",
]
GROUP_N = {"DH proxy": 4, "del17p only": 14, "1q+ only": 99, "Neither": 309}

GROUP_COLORS = ["#1F4E79", "#7BA7CC", "#C55A11", "#9AA0A6"]


def load_data():
    """Return data {panel: {group: values}}. Fail hard without real input."""
    if not os.path.exists(INPUT_CSV):
        print(f"ERROR: real input {INPUT_CSV} not found. It is committed in "
              "figures/ of this repository; if it is missing, rebuild it from "
              "the GSE136337 series matrix.",
              file=sys.stderr)
        sys.exit(2)
    data = {"cks1b": {g: [] for g in SUBGROUPS},
            "tp53_signature": {g: [] for g in SUBGROUPS}}
    with open(INPUT_CSV, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            group = rec["subgroup"].strip()
            if group not in SUBGROUPS:
                continue
            data["cks1b"][group].append(float(rec["cks1b"]))
            data["tp53_signature"][group].append(
                float(rec["tp53_signature"]))
    if not all(data["cks1b"][g] for g in SUBGROUPS):
        print(f"ERROR: {INPUT_CSV} is missing a subgroup.", file=sys.stderr)
        sys.exit(2)
    return {p: {g: np.array(v) for g, v in groups.items()}
            for p, groups in data.items()}


def kruskal_p(values_by_group):
    """Kruskal-Wallis p-value across groups, or None if scipy is absent."""
    try:
        from scipy import stats
    except Exception:  # noqa: BLE001 - annotation is optional
        return None
    try:
        result = stats.kruskal(*values_by_group)
        return float(result.pvalue)
    except Exception:  # noqa: BLE001 - annotation is optional
        return None


def draw_panel(ax, data, panel, title, ylabel):
    """Draw one violin panel for the four subgroups, with raw points."""
    values = [data[panel][g] for g in SUBGROUPS]
    positions = np.arange(1, len(SUBGROUPS) + 1)
    rng = np.random.default_rng(20261203)

    parts = ax.violinplot(values, positions=positions, widths=0.7,
                          showmeans=False, showmedians=False,
                          showextrema=False)
    for body, color in zip(parts["bodies"], GROUP_COLORS):
        body.set_facecolor(color)
        body.set_edgecolor("#333333")
        body.set_linewidth(0.8)
        body.set_alpha(0.85)

    for pos, vals, color in zip(positions, values, GROUP_COLORS):
        q1, median, q3 = np.percentile(vals, [25, 50, 75])
        ax.plot([pos, pos], [q1, q3], color="#222222", linewidth=3.0,
                solid_capstyle="round", zorder=3)
        ax.scatter([pos], [median], s=48, color="white",
                   edgecolor="#222222", linewidth=1.2, zorder=4)
        # Individual patient values as dots (jittered horizontally).
        # Essential for the DH proxy group (n = 4): its violin shape
        # is not interpretable, so the four points carry the reading.
        jitter = rng.normal(0, 0.07, size=len(vals))
        ax.scatter(pos + jitter, vals, s=12, color="#222222",
                   alpha=0.55, linewidths=0, zorder=2)

    wrapped = ["DH proxy", "del17p\nonly", "1q+\nonly", "Neither"]
    ax.set_xticks(positions)
    ax.set_xticklabels(
        [f"{lab}\n(n = {GROUP_N[g]})" for lab, g in zip(wrapped, SUBGROUPS)],
        fontsize=9)
    ax.set_xlim(0.4, len(SUBGROUPS) + 0.6)
    # Headroom above the data so violin tops and the p-value annotation
    # do not collide with the axes edge.
    all_vals = np.concatenate(values)
    lo, hi = float(all_vals.min()), float(all_vals.max())
    span = hi - lo
    ax.set_ylim(lo - 0.08 * span, hi + 0.22 * span)
    ax.tick_params(axis="y", labelsize=9)
    ax.tick_params(axis="x", labelsize=9, length=0)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#999999")
    ax.spines["bottom"].set_color("#999999")
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=11, fontweight="bold", loc="left", pad=10)
    ax.set_ylabel(ylabel, fontsize=10)

    p = kruskal_p(values)
    p_text = f"Kruskal-Wallis p = {p:.3g}" if p is not None \
        else "Kruskal-Wallis p = n/a"
    ax.text(0.98, 0.96, p_text, transform=ax.transAxes,
            ha="right", va="top", fontsize=9, color="#333333",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none",
                      pad=2))


def main():
    data = load_data()

    fig, axes = plt.subplots(1, 2, figsize=(10.0, 5.2), sharey=False)
    fig.subplots_adjust(left=0.08, right=0.97, top=0.80, bottom=0.22,
                        wspace=0.30)

    draw_panel(axes[0], data, "cks1b",
               "A. CKS1B expression",
               "CKS1B expression (log2 RMA intensity)")
    draw_panel(axes[1], data, "tp53_signature",
               "B. TP53 signature score",
               "TP53 signature score (mean z-score, 3 genes)")

    fig.suptitle("Figure 7. CKS1B expression and TP53 signature by subgroup "
                 "(GSE136337, del17p/1q proxy groups)",
                 fontsize=12, fontweight="bold", x=0.08, ha="left")
    fig.text(0.08, 0.92,
             "GSE136337, n = 426, proxy groups, not CoMMpass classes  |  "
             "dots are individual patients; bar is IQR, white dot is median",
             fontsize=9.5, color="#555555", ha="left", va="top")
    fig.text(0.08, 0.015,
             "Groups are del17p/1q proxies (no TP53 mutation data). "
             "DH proxy n = 4: violin shape not interpretable, read the "
             "four dots. TP53 signature = CDKN1A, MDM2, BAX (BBC3 absent "
             "from matrix). No validated double-hit signature.",
             fontsize=8, color="#555555", ha="left", va="bottom",
             wrap=True)

    fig.savefig(OUTPUT_PNG, dpi=300, bbox_inches="tight")
    counts = {panel: {g: len(data[panel][g]) for g in SUBGROUPS}
              for panel in ("cks1b", "tp53_signature")}
    print(f"Wrote {OUTPUT_PNG} (real data, "
          f"n per group={counts['cks1b']})")


if __name__ == "__main__":
    main()
