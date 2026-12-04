#!/usr/bin/env python3
"""Figure 6: Heatmap of mean expression (z-score) of 12 genes by subgroup.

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
classes. It is supporting evidence only: TP53-pathway genes are
lower in the del17p groups, and the 1q21 dose control failed.

CoMMpass RNA-seq note: gene-level CoMMpass counts are open in GDC
(F2-10: 859 Gene Expression Quantification files, all open), so the
old "CoMMpass DE is BLOCKED" claim no longer holds for gene-level
counts. The counts matrix had not been downloaded and built when
this figure was made, so GSE136337 is the expression cohort for
now; a CoMMpass DE rerun is pending in this project.

NO DOUBLE-HIT SIGNATURE IS CLAIMED: Worker 11 found 0 genes passing
both tests (limma FDR < 0.05 AND Welch FDR < 0.05) for DH vs rest
(C1) and DH vs neither (C2) at n = 4. This heatmap shows observed
mean z-scores only. The DH proxy column (n = 4) is noisy and must
not be read as a signature. The 1q21 dose control FAILED in
Worker 11 (CKS1B log2FC -0.05, C4 amp1q vs rest, p = 0.62).

GENES: 12 rows. BBC3 is ABSENT from the GPL27143 gene annotation in
this matrix and is replaced by TP53 (17p13.1); the replacement is
stated in the caption. Z-score is per gene across all 426 samples
(sample SD, ddof = 1), then averaged within each group. Values were
cross-checked against the Worker 11 DE tables (max abs error
0.00000 log2 units).

INPUT: figures/fig6-input.csv (wide format, required). Columns:
    gene, pathway, DH proxy, del17p only, 1q+ only, Neither
If the CSV is missing or unreadable the script FAILS (exit 2).
There is no synthetic fallback in this version.

OUTPUT: figures/fig6-heatmap.png (300 dpi, ~9.5 x 7.0 in).

RUN: python3 figures/fig6.py

STYLE: journal-ready, no em dash anywhere, sans-serif, diverging
colour scale centred at 0, values annotated in each cell. Colour
scale limits are set from the data (symmetric, rounded up to the
next 0.1) and printed to stdout, never clipped silently.
"""

import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT_CSV = os.path.join(HERE, "fig6-input.csv")
OUTPUT_PNG = os.path.join(HERE, "fig6-heatmap.png")

SUBGROUPS = [
    "DH proxy",
    "del17p only",
    "1q+ only",
    "Neither",
]
GROUP_N = {"DH proxy": 4, "del17p only": 14, "1q+ only": 99, "Neither": 309}

PATHWAY_COLORS = {
    "1q21": "#1F4E79",
    "TP53 pathway": "#C55A11",
    "Proliferation": "#548235",
}


def load_rows():
    """Return rows (gene, pathway, values). Fail hard without real input."""
    if not os.path.exists(INPUT_CSV):
        print(f"ERROR: real input {INPUT_CSV} not found. It is committed in "
              "figures/ of this repository; if it is missing, rebuild it from "
              "the GSE136337 series matrix.",
              file=sys.stderr)
        sys.exit(2)
    rows = []
    with open(INPUT_CSV, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            values = [float(rec[s]) for s in SUBGROUPS]
            rows.append((rec["gene"].strip(),
                         rec["pathway"].strip(), values))
    if not rows:
        print(f"ERROR: {INPUT_CSV} has no rows.", file=sys.stderr)
        sys.exit(2)
    return rows


def main():
    rows = load_rows()
    genes = [r[0] for r in rows]
    pathways = [r[1] for r in rows]
    data = np.array([r[2] for r in rows], dtype=float)

    vmax = math.ceil(float(np.abs(data).max()) * 10) / 10.0
    vmax = max(vmax, 0.5)

    fig, ax = plt.subplots(figsize=(9.5, 7.0))
    fig.subplots_adjust(left=0.22, right=0.88, top=0.82, bottom=0.16)

    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    cmap = plt.get_cmap("RdBu_r")
    im = ax.imshow(data, cmap=cmap, norm=norm, aspect="auto")

    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            color = "white" if abs(v) > 0.55 * vmax else "#222222"
            ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                    fontsize=9, color=color)

    ax.set_xticks(np.arange(len(SUBGROUPS)))
    ax.set_xticklabels([f"{s}\n(n = {GROUP_N[s]})" for s in SUBGROUPS],
                       fontsize=10)
    ax.set_yticks(np.arange(len(genes)))
    ax.set_yticklabels(genes, fontsize=10)
    for label, pathway in zip(ax.get_yticklabels(), pathways):
        label.set_color(PATHWAY_COLORS.get(pathway, "#333333"))
    ax.tick_params(axis="x", length=0, pad=8)
    ax.tick_params(axis="y", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(SUBGROUPS), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.tick_params(which="minor", length=0)

    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c)
               for c in PATHWAY_COLORS.values()]
    ax.legend(handles, list(PATHWAY_COLORS.keys()),
              loc="upper center", bbox_to_anchor=(0.5, -0.10),
              ncol=3, frameon=False, fontsize=9)

    cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label("Mean z-score", fontsize=10)
    cbar.ax.tick_params(labelsize=9)

    fig.suptitle("Figure 6. Expression heatmap by subgroup "
                 "(GSE136337, del17p/1q proxy groups)",
                 fontsize=12, fontweight="bold", x=0.22, ha="left")
    fig.text(0.22, 0.93,
             "Mean z-score of log2 RMA expression per group  |  "
             "GSE136337, n = 426, proxy groups, not CoMMpass classes",
             fontsize=9.5, color="#555555", ha="left", va="top")
    fig.text(0.22, 0.015,
             "Groups are del17p/1q proxies (no TP53 mutation data), "
             "not the CoMMpass TP53 classes. DH proxy n = 4: no "
             "validated signature (0 genes passed both DE tests). "
             "BBC3 absent from matrix; TP53 plotted instead.",
             fontsize=8, color="#555555", ha="left", va="bottom",
             wrap=True)

    fig.savefig(OUTPUT_PNG, dpi=300, bbox_inches="tight")
    print(f"Wrote {OUTPUT_PNG} (real data, genes={len(rows)}, "
          f"subgroups={len(SUBGROUPS)}, colour scale -{vmax:.1f} "
          f"to +{vmax:.1f})")


if __name__ == "__main__":
    main()
