#!/usr/bin/env python3
"""Figure 9. GSEA enrichment plots from real CoMMpass RNA-seq GSEA (N = 724).

Worker: GSEA-PLOT (pengganti), gelombang residu, 5 Dec 2026.
Run with the project venv python (gseapy 1.3.2, matplotlib 3.11.2):
  ~/workspace/myeloma-double-hit-manuscript/.venv/bin/python fig9-gsea.py

Inputs (read-only):
  ~/workspace/myeloma-tp53-class-manuscript/analysis/degsea/
    gsea-<contrast>-primary.csv            (gseapy prerank tables, 50 sets)
    gsea-<contrast>-primary/prerank_data.rnk (exact ranked list gseapy used)
    de-<contrast>-primary.csv              (DESeq2 tables, cross-check only)
  ~/workspace/myeloma-double-hit-manuscript/data/raw/
    h.all.v2024.1.Hs.symbols.gmt           (MSigDB Hallmark v2024.1)
Contrasts: multihit_vs_wildtype, singlehit_vs_wildtype, multihit_vs_singlehit.

Method: preranked GSEA, gseapy 1.3.2, Hallmark v2024.1, ranking = DESeq2
Wald statistic, 43,556 ranked genes, permutation_num 1000, seed 42,
min_size 15, max_size 500. Panel A recomputes the weighted (p = 1)
running enrichment score for HALLMARK_P53_PATHWAY from the ranked list
and the GMT, and FAILS HARD unless the recomputed ES, leading-edge tag
count, leading-edge gene fraction and leading-edge gene set all match
the gseapy table. Panel B plots the NES values straight from the gseapy
tables (checked against gsea-summary.json).

DO NOT USE analysis/10-gsea-tp53class-summary.csv / 10-gsea-tp53class.md:
those are the old GSE136337 proxy GSEA (n = 426), not this CoMMpass run.

Output: fig9-gsea.png (300 dpi) in this directory.
Style: 0 em dash. No statement on the use of AI.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

HERE = os.path.dirname(os.path.abspath(__file__))
DEGSEA = os.path.expanduser("~/workspace/myeloma-tp53-class-manuscript/analysis/degsea")
GMT_PATH = os.path.expanduser(
    "~/workspace/myeloma-double-hit-manuscript/data/raw/h.all.v2024.1.Hs.symbols.gmt")
OUT_PNG = os.path.join(HERE, "fig9-gsea.png")

CONTRASTS = ["multihit_vs_wildtype", "singlehit_vs_wildtype", "multihit_vs_singlehit"]
LABELS = {
    "multihit_vs_wildtype": "Multi-hit vs WT",
    "singlehit_vs_wildtype": "Single-hit vs WT",
    "multihit_vs_singlehit": "Multi-hit vs single-hit",
}
COLORS = {
    "multihit_vs_wildtype": "#B33A3A",
    "singlehit_vs_wildtype": "#2E6EA6",
    "multihit_vs_singlehit": "#1B7A6E",
}
P53_SET = "HALLMARK_P53_PATHWAY"
PROLIF_SETS = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
               "HALLMARK_MYC_TARGETS_V1"]
PROLIF_LABELS = ["E2F targets", "G2M checkpoint", "MYC targets V1"]

failures = []


def check(cond, msg):
    print(("  PASS " if cond else "  FAIL ") + msg)
    if not cond:
        failures.append(msg)


def load_ranked(contrast):
    """Ranked list exactly as gseapy consumed it, cross-checked vs DE table."""
    rnk_path = os.path.join(DEGSEA, "gsea-%s-primary" % contrast, "prerank_data.rnk")
    rnk = pd.read_csv(rnk_path, sep="\t", header=None, names=["gene", "stat"])
    check(len(rnk) == 43556, "%s: prerank_data.rnk has 43,556 genes (got %d)"
          % (contrast, len(rnk)))
    check(rnk["stat"].is_monotonic_decreasing, "%s: rnk sorted desc by stat" % contrast)
    # Rebuild from the DE table the same way 03-gsea.py did.
    df = pd.read_csv(os.path.join(DEGSEA, "de-%s-primary.csv" % contrast))
    df = df[df["gene_name"].notna() & (df["gene_name"] != "")]
    df = df.sort_values("stat", key=lambda s: s.abs(), ascending=False)
    rebuilt = df.drop_duplicates("gene_name").set_index("gene_name")["stat"]
    rebuilt = rebuilt.sort_values(ascending=False).reset_index()
    rebuilt.columns = ["gene", "stat"]
    check(len(rebuilt) == len(rnk), "%s: DE-table rebuild length matches rnk" % contrast)
    check((rebuilt["gene"].values == rnk["gene"].values).all(),
          "%s: DE-table rebuild gene order matches rnk" % contrast)
    maxdiff = float(np.max(np.abs(rebuilt["stat"].values - rnk["stat"].values)))
    check(maxdiff < 1e-9, "%s: DE-table rebuild stat matches rnk (max diff %.2e)"
          % (contrast, maxdiff))
    return rnk


def load_gmt():
    sets = {}
    with open(GMT_PATH) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            sets[parts[0]] = [g for g in parts[2:] if g]
    check(len(sets) == 50, "GMT has 50 Hallmark sets (got %d)" % len(sets))
    return sets


def weighted_running_es(genes, stats, members):
    """Weighted (p = 1) running enrichment score, gseapy prerank definition.

    Returns (es, running, es_pos, lead_genes) where running has length
    N + 1 with running[0] = 0, es_pos is the index of max |running|, and
    lead_genes is the set of member genes in the leading edge.
    """
    genes = np.asarray(genes)
    stats = np.asarray(stats, dtype=float)
    n = len(genes)
    in_set = np.isin(genes, members)
    nh = int(in_set.sum())
    w = np.abs(stats)
    hit = np.where(in_set, w, 0.0)
    hit = hit / hit.sum()
    miss = np.where(in_set, 0.0, 1.0) / (n - nh)
    running = np.concatenate([[0.0], np.cumsum(hit - miss)])
    pos = int(np.argmax(np.abs(running)))
    es = float(running[pos])
    if es >= 0:
        lead = set(genes[:pos][in_set[:pos]])
        gene_frac = pos / n * 100.0
    else:
        lead = set(genes[pos:][in_set[pos:]])
        gene_frac = (n - pos) / n * 100.0
    return es, running, pos, lead, gene_frac, nh


def main():
    gmt = load_gmt()
    p53_members = gmt[P53_SET]
    print("P53 set in GMT: %d genes" % len(p53_members))

    summary = json.load(open(os.path.join(DEGSEA, "gsea-summary.json")))
    curves = {}
    table_rows = {}
    for cn in CONTRASTS:
        print("Contrast: %s" % cn)
        rnk = load_ranked(cn)
        table = pd.read_csv(os.path.join(DEGSEA, "gsea-%s-primary.csv" % cn))
        table_rows[cn] = table
        row = table[table["term"] == P53_SET].iloc[0]
        es_csv = float(row["es"])
        nes_csv = float(row["nes"])
        tag_csv = str(row["tag_%"])
        tag_n, tag_denom = (int(x) for x in tag_csv.split("/"))
        gene_pct_csv = float(str(row["gene_%"]).rstrip("%"))
        lead_csv = set(str(row["lead_genes"]).split(";"))
        es, running, pos, lead, gene_frac, nh = weighted_running_es(
            rnk["gene"].values, rnk["stat"].values, p53_members)
        check(nh == tag_denom, "%s: P53 members in ranked list %d == tag denom %d"
              % (cn, nh, tag_denom))
        check(abs(es - es_csv) < 1e-6, "%s: recomputed ES %.6f == CSV ES %.6f (diff %.2e)"
              % (cn, es, es_csv, abs(es - es_csv)))
        check(len(lead) == tag_n, "%s: leading-edge tag count %d == CSV %d"
              % (cn, len(lead), tag_n))
        check(abs(gene_frac - gene_pct_csv) < 0.05,
              "%s: leading-edge gene fraction %.2f%% == CSV %.2f%%"
              % (cn, gene_frac, gene_pct_csv))
        check(lead == lead_csv, "%s: leading-edge gene set identical to CSV (%d genes)"
              % (cn, len(lead)))
        # NES values checked against gsea-summary.json
        for s in [P53_SET] + PROLIF_SETS:
            r = table[table["term"] == s].iloc[0]
            nes_sum = summary["contrasts"][cn]["key_sets"][s]["nes"]
            check(abs(float(r["nes"]) - nes_sum) < 5e-5,
                  "%s %s: NES %.4f matches summary %.4f"
                  % (cn, s, float(r["nes"]), nes_sum))
        curves[cn] = dict(running=running, pos=pos, es=es, nes=nes_csv,
                          fdr=float(row["fdr"]), pval=float(row["pval"]),
                          n=len(rnk), lead_n=len(lead), gene_frac=gene_frac)

    if failures:
        print("VERIFICATION FAILED (%d checks):" % len(failures))
        for f in failures:
            print("  - " + f)
        sys.exit(2)
    print("All verification checks passed.")

    # ---- Plot ----
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.linewidth": 0.8,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
    })
    fig = plt.figure(figsize=(13.5, 6.4))
    gs = GridSpec(1, 2, width_ratios=[1.75, 1.0], wspace=0.28,
                  left=0.105, right=0.985, top=0.84, bottom=0.20)

    # Panel A: running ES curves + hit strip
    gs_a = gs[0].subgridspec(2, 1, height_ratios=[4.2, 1.0], hspace=0.12)
    ax_a = fig.add_subplot(gs_a[0])
    ax_hit = fig.add_subplot(gs_a[1], sharex=ax_a)
    n = curves[CONTRASTS[0]]["n"]
    x = np.arange(n + 1)
    for cn in CONTRASTS:
        c = curves[cn]
        ax_a.plot(x, c["running"], color=COLORS[cn], lw=1.8,
                  label="%s (ES %.2f, NES %.2f, FDR %.3f)"
                  % (LABELS[cn], c["es"], c["nes"], c["fdr"]))
        ax_a.plot([c["pos"]], [c["es"]], "o", color=COLORS[cn], ms=6,
                  markeredgecolor="white", markeredgewidth=0.8, zorder=5)
    ax_a.axhline(0, color="#666666", lw=0.9, ls="--", zorder=1)
    ax_a.set_xlim(0, n)
    ax_a.set_ylim(-0.48, 0.14)
    ax_a.set_ylabel("Running enrichment score")
    ax_a.set_title("A. HALLMARK_P53_PATHWAY running enrichment score", loc="left")
    ax_a.tick_params(labelbottom=False)
    ax_a.legend(loc="upper right", fontsize=8.5, frameon=False)
    # Hit strip: member positions per contrast (p53_members is a list;
    # np.isin must not receive a set, it would match nothing).
    for i, cn in enumerate(CONTRASTS):
        rnk = pd.read_csv(os.path.join(DEGSEA, "gsea-%s-primary" % cn,
                                       "prerank_data.rnk"),
                          sep="\t", header=None, names=["gene", "stat"])
        pos_idx = np.where(np.isin(rnk["gene"].values, p53_members))[0]
        if len(pos_idx) != 198:
            print("FAIL %s: hit strip has %d P53 member ticks, expected 198"
                  % (cn, len(pos_idx)))
            sys.exit(2)
        y = 2 - i
        ax_hit.vlines(pos_idx, y - 0.32, y + 0.32, colors=COLORS[cn],
                      linewidths=0.5, alpha=0.7)
    ax_hit.set_ylim(-0.5, 2.5)
    ax_hit.set_yticks([2, 1, 0])
    ax_hit.set_yticklabels([LABELS[cn] for cn in CONTRASTS], fontsize=8)
    ax_hit.set_xlabel("Rank (DESeq2 Wald statistic, high to low)")
    ax_hit.set_xlim(0, n)
    ax_hit.tick_params(axis="x", labelsize=9)
    for s in ["top", "right", "left"]:
        ax_hit.spines[s].set_visible(False)
    ax_hit.tick_params(axis="y", length=0)

    # Panel B: proliferation NES grouped bars
    ax_b = fig.add_subplot(gs[1])
    xs = np.arange(len(PROLIF_SETS))
    width = 0.24
    for j, cn in enumerate(CONTRASTS):
        vals = []
        for s in PROLIF_SETS:
            r = table_rows[cn]
            vals.append(float(r[r["term"] == s].iloc[0]["nes"]))
        bars = ax_b.bar(xs + (j - 1) * width, vals, width,
                        color=COLORS[cn], label=LABELS[cn], zorder=3)
        for b, v in zip(bars, vals):
            ax_b.text(b.get_x() + b.get_width() / 2, v + 0.09, "%.2f" % v,
                      ha="center", va="bottom", fontsize=8.5)
    ax_b.set_xticks(xs)
    ax_b.set_xticklabels(PROLIF_LABELS, fontsize=9)
    ax_b.set_ylabel("Normalized enrichment score (NES)")
    ax_b.set_title("B. Proliferation gene sets (NES)", loc="left")
    ax_b.set_ylim(0, 4.5)
    ax_b.set_axisbelow(True)
    ax_b.yaxis.grid(True, color="#E5E5E5", lw=0.7)
    ax_b.set_axisbelow(True)
    for s in ["top", "right"]:
        ax_b.spines[s].set_visible(False)
    ax_b.legend(loc="upper right", fontsize=8.5, frameon=False)

    fig.suptitle("Figure 9. GSEA: P53 pathway down, proliferation up "
                 "(CoMMpass RNA-seq, N = 724)",
                 fontsize=13, fontweight="bold", x=0.105, ha="left")
    fig.text(0.105, 0.075,
             "Preranked GSEA (gseapy 1.3.2), MSigDB Hallmark v2024.1, 50 sets, "
             "ranking DESeq2 Wald statistic, 43,556 ranked genes, seed 42.",
             fontsize=8, color="#444444")
    fig.text(0.105, 0.035,
             "CoMMpass RNA-seq N = 724 (multi-hit 22, single-hit 64, wild-type 638). "
             "Panel A: running enrichment score for HALLMARK_P53_PATHWAY; ticks mark "
             "member genes; dots mark the enrichment score.",
             fontsize=8, color="#444444")
    fig.text(0.105, 0.005,
             "Panel B: NES for proliferation sets; all FDR q < 0.001.",
             fontsize=8, color="#444444")
    fig.savefig(OUT_PNG, dpi=300)
    print("Wrote %s" % OUT_PNG)


if __name__ == "__main__":
    main()
