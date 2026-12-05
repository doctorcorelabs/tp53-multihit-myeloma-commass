#!/usr/bin/env python3
"""Figure 8. Volcano plots of differential expression by TP53 class.

Input: real DESeq2 output tables from the CoMMpass RNA-seq analysis
(worker DEGSEA, completion wave, 2026-12-04):
  analysis/degsea/de-multihit_vs_wildtype-primary.csv
  analysis/degsea/de-singlehit_vs_wildtype-primary.csv
  (44,068 genes each; model DESeq2 ~ age + tp53_class)

Panels: (A) multi-hit vs wild-type, (B) single-hit vs wild-type.
x = log2 fold change (DESeq2 Wald estimate, unshrunk; lfc_shrink failed
in pydeseq2 0.7.0, see analysis/degsea-results.md).
y = -log10 FDR (DESeq2 padj). Genes with padj NaN are not plotted
(12,929 in panel A, 7,077 in panel B; DESeq2 independent filtering).

Validated gene = FDR < 0.05 in DESeq2 AND in Welch AND |log2FC| >= 0.5.
Expected counts (analysis/degsea/de-summary.json, asserted below):
  multi-hit vs wild-type: 726 validated (265 up, 461 down)
  single-hit vs wild-type: 385 validated (139 up, 246 down)
Labels: top 5 validated up + top 5 validated down by padj per panel,
plus FXR2 forced in both panels (replicated in both contrasts vs WT).

Output: figures/fig8-volcano.png, 300 dpi.
Regenerate: python3 figures/fig8-volcano.py (fails hard on missing
input or on a count mismatch; no synthetic fallback).
Style: 0 em dash throughout; no AI-use statement in the figure.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DEGSEA = ROOT / "analysis" / "degsea"
OUT = Path(__file__).resolve().parent / "fig8-volcano.png"

TABLES = {
    "A": DEGSEA / "de-multihit_vs_wildtype-primary.csv",
    "B": DEGSEA / "de-singlehit_vs_wildtype-primary.csv",
}
TITLES = {
    "A": "A. Multi-hit vs wild-type (n = 22 vs 638)",
    "B": "B. Single-hit vs wild-type (n = 64 vs 638)",
}
EXPECTED = {"A": (726, 265, 461), "B": (385, 139, 246)}

COL_UP = "#C1272D"
COL_DOWN = "#1F77B4"
COL_NS = "#C9C9C9"
FDR_LINE = -np.log10(0.05)
LFC_LINE = 0.5

# Candidate label offsets in points, tried in order per label.
OFFSETS = [
    (10, 6), (-10, 6), (10, -12), (-10, -12), (16, 12), (-16, 12),
    (0, 14), (0, -16), (20, -2), (-20, -2), (12, 16), (-12, 16),
    (24, 8), (-24, 8), (10, 22), (-10, 22), (10, -22), (-10, -22),
    (16, 30), (-16, 30), (16, -30), (-16, -30), (28, 16), (-28, 16),
    (28, -16), (-28, -16),
    # Far horizontal slots: escape a tight cluster into empty space.
    (40, 6), (-40, 6), (40, -12), (-40, -12), (60, 6), (-60, 6),
    (60, -12), (-60, -12), (80, 0), (-80, 0), (0, 40), (0, -40),
    (40, 22), (-40, 22), (40, -22), (-40, -22),
]


def load(panel):
    path = TABLES[panel]
    if not path.is_file():
        print(f"ERROR: missing input table {path}", file=sys.stderr)
        sys.exit(2)
    df = pd.read_csv(path)
    need = {"gene_name", "log2FoldChange", "padj", "validated"}
    if not need.issubset(df.columns):
        print(f"ERROR: {path} lacks columns {need - set(df.columns)}",
              file=sys.stderr)
        sys.exit(2)
    return df


def check_counts(panel, df):
    v = df[df["validated"] == True]
    n_up = int(((v["log2FoldChange"] >= LFC_LINE)).sum())
    n_down = int(((v["log2FoldChange"] <= -LFC_LINE)).sum())
    exp_total, exp_up, exp_down = EXPECTED[panel]
    got = (len(v), n_up, n_down)
    print(f"Panel {panel}: validated {got[0]} (up {got[1]}, down {got[2]}), "
          f"expected {(exp_total, exp_up, exp_down)}")
    if got != (exp_total, exp_up, exp_down):
        print(f"ERROR: count mismatch in panel {panel}", file=sys.stderr)
        sys.exit(2)
    return v


def pick_labels(v):
    up = v[v["log2FoldChange"] >= LFC_LINE].nsmallest(5, "padj")
    down = v[v["log2FoldChange"] <= -LFC_LINE].nsmallest(5, "padj")
    labels = pd.concat([up, down])
    fxr2 = v[v["gene_name"] == "FXR2"]
    if fxr2.empty:
        print("ERROR: FXR2 not found among validated genes", file=sys.stderr)
        sys.exit(2)
    labels = pd.concat([labels, fxr2]).drop_duplicates(subset=["gene_name"])
    return labels


def place_labels(ax, fig, labels, renderer):
    """Greedy non-overlapping label placement. Returns skipped genes.

    The figure is drawn once by the caller; the cached renderer is
    reused for every candidate bbox, so no redraw happens per label.
    """
    placed = []
    skipped = []
    for _, row in labels.iterrows():
        x, y = row["log2FoldChange"], row["y"]
        done = False
        for dx, dy in OFFSETS:
            ann = ax.annotate(
                row["gene_name"], xy=(x, y), xytext=(dx, dy),
                textcoords="offset points", fontsize=8.5,
                ha="left" if dx >= 0 else "right", va="center",
                arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6),
                zorder=5,
            )
            # Text-only bbox: Annotation.get_window_extent unions the
            # leader arrow, which would poison the overlap test.
            bbox = Text.get_window_extent(ann, renderer=renderer)
            bbox = bbox.expanded(1.08, 1.25)
            if not any(bbox.overlaps(p) for p in placed):
                placed.append(bbox)
                done = True
                break
            ann.remove()
        if not done:
            skipped.append(row["gene_name"])
    return skipped


def main():
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.6), sharex=True,
                             sharey=True)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.79, bottom=0.15,
                        wspace=0.12)
    label_frames = {}
    for ax, panel in zip(axes, ["A", "B"]):
        df = load(panel)
        v = check_counts(panel, df)
        d = df.dropna(subset=["padj"]).copy()
        d["y"] = -np.log10(d["padj"])
        ns = d[d["validated"] != True]
        up = d[(d["validated"] == True) & (d["log2FoldChange"] >= LFC_LINE)]
        down = d[(d["validated"] == True)
                 & (d["log2FoldChange"] <= -LFC_LINE)]
        ax.scatter(ns["log2FoldChange"], ns["y"], s=6, c=COL_NS,
                   alpha=0.55, linewidths=0, zorder=2)
        ax.scatter(down["log2FoldChange"], down["y"], s=10, c=COL_DOWN,
                   alpha=0.85, linewidths=0, zorder=3)
        ax.scatter(up["log2FoldChange"], up["y"], s=10, c=COL_UP,
                   alpha=0.85, linewidths=0, zorder=3)
        ax.axvline(LFC_LINE, color="#888888", lw=0.8, ls=(0, (4, 3)),
                   zorder=1)
        ax.axvline(-LFC_LINE, color="#888888", lw=0.8, ls=(0, (4, 3)),
                   zorder=1)
        ax.axhline(FDR_LINE, color="#888888", lw=0.8, ls=(0, (4, 3)),
                   zorder=1)
        ax.set_title(TITLES[panel], fontsize=11, fontweight="bold",
                     loc="left")
        ax.set_xlabel("log2 fold change", fontsize=10)
        ax.set_xlim(-6, 6)
        ax.set_ylim(0, 30)
        ax.text(0.03, 0.97,
                f"Validated: {EXPECTED[panel][0]} "
                f"({EXPECTED[panel][1]} up, {EXPECTED[panel][2]} down)",
                transform=ax.transAxes, fontsize=9, va="top", ha="left")
        labels = pick_labels(v)
        labels = labels.assign(y=-np.log10(labels["padj"]))
        # FXR2 is required in the figure: place it first so it always
        # gets a slot, then the remaining top genes by significance.
        labels = labels.sort_values("y", ascending=False)
        fx = labels[labels["gene_name"] == "FXR2"]
        labels = pd.concat([fx, labels[labels["gene_name"] != "FXR2"]])
        label_frames[panel] = labels
    # One draw only; the cached renderer serves all label bboxes.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    skipped_all = {}
    for ax, panel in zip(axes, ["A", "B"]):
        skipped_all[panel] = place_labels(ax, fig, label_frames[panel],
                                          renderer)
    axes[0].set_ylabel("-log10 FDR (DESeq2)", fontsize=10)
    fig.suptitle(
        "Figure 8. Volcano plots of differential expression by TP53 class",
        fontsize=13, fontweight="bold", x=0.07, ha="left", y=0.98)
    fig.text(0.07, 0.935,
             "CoMMpass RNA-seq, N = 724 (22 multi-hit, 64 single-hit, "
             "638 wild-type).",
             fontsize=9, ha="left", va="center", color="#444444")
    fig.text(0.07, 0.895,
             "DESeq2 ~ age + tp53_class; validated = FDR < 0.05 in "
             "DESeq2 and Welch with |log2FC| >= 0.5; log2FC is the "
             "unshrunk Wald estimate.",
             fontsize=9, ha="left", va="center", color="#444444")
    from matplotlib.lines import Line2D
    legend = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_UP,
               markersize=7, label="Validated up"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_DOWN,
               markersize=7, label="Validated down"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_NS,
               markersize=7, label="Not validated"),
    ]
    axes[1].legend(handles=legend, loc="upper right", fontsize=9,
                   frameon=False)
    for panel, skipped in skipped_all.items():
        if skipped:
            print(f"Panel {panel}: skipped labels (no free slot): "
                  f"{', '.join(skipped)}")
        else:
            print(f"Panel {panel}: all labels placed")
    fig.savefig(OUT, dpi=300)
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
