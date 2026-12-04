#!/usr/bin/env python3
"""Figure 5: TP53-class discovery in CoMMpass, external validation of
single lesions in UAMS cohorts, and DepMap dependency ranking.
REAL DATA version, proyek pengganti (Pekerja R1-15).

Manuscript: TP53 multi-hit versus single-hit and wild-type in
multiple myeloma, CoMMpass prognostic analysis. Working title:
"TP53 Multi-Hit Versus Single-Hit and Wild-Type in Multiple
Myeloma: A CoMMpass Prognostic Analysis".

Panel A: forest plot of Cox hazard ratios (HR) for overall survival
(OS), in three blocks.
  Discovery (CoMMpass IA11, N=905, 177 OS events): the primary
  TP53-class model, multivariable adjusted for age per 10 years
  only (R-ISS, ISS and treatment era are not available in GDC open
  data). Multi-hit vs wild-type HR 2.59 (1.40-4.79, p=0.0024);
  single-hit vs wild-type HR 1.31 (0.83-2.05, p=0.244).
  Validation (GSE136337, n=426): single-lesion HRs from Worker 8.
  The TP53-related rows use del17p by FISH, a copy-number proxy,
  because neither GEO cohort has TP53 sequencing.
  Context only (GSE24080, n=554): any cytogenetic abnormality.
No pooled estimate is drawn: exposures and endpoints differ across
cohorts, and the two UAMS cohorts share 138 patients, so they are
not independent. The adapted double-hit group (del17p FISH plus 1q+
cytogenetic) in GSE136337 has n=2 and its HR is not estimable; it is
shown as a text-only row, never as a point estimate.
Panel B: top 10 dependencies of the curated 43-gene panel plus MDM2
(highlighted), median Chronos across 19 myeloma cell lines, DepMap
24Q4, from Worker 9 (analysis/09-panel-results.csv). MDM2 is shown
because it is the only panel gene with a BH-significant WT-selective
effect (p=0.00028, q=0.012); its median Chronos is -0.34 overall
(WT -1.31 vs mutant -0.23). For the TP53-class question this is the
mechanistic anchor: TP53 status determines MDM2 dependency.

Data sources (read from CSV, no values hard-coded in this script):
  data/processed/fig5_validation.csv
  data/processed/fig5_depmap.csv
The script FAILS (exit 2) if either CSV is missing, has no data
rows, or lacks the expected blocks. There is no placeholder
fallback in this version.

Adapted from figures/fig5.py of the double-hit project (F2-25).
Changes vs that version:
  - New discovery block (CoMMpass TP53-class HRs) on top of Panel A.
  - Section headers carry a white background so the HR=1 dashed
    line cannot strike through the header text.
  - Titles, footer and caption reframed to the TP53-class question.
  - Footer states the honest limit: primary validation of the
    mutation-based TP53 class is not possible in the GEO cohorts.
QA fixes inherited from the double-hit version (Worker 27):
  F5-01: no banner at all, so nothing can be truncated.
  F5-02: Chronos value labels are dark navy text placed OUTSIDE the
    bar tip on the white background, never white text outside a bar.
  F5-03: footer lines sit at the very bottom with a clear bottom
    margin (bottom=0.14); they cannot overlap the Panel B x-label.
  F5-04: table headers shortened to "HR (95% CI)", "N", "n exp".
  F5-05: pooled N removed entirely. No pooled row, no pooled diamond.
  F5-06: GSE24080 status is explicit (context only).
  F5-07: the "Chronos -0.5" label sits above the Panel B axes with
    headroom and does not touch the panel title.

Definitions (locked; must match Methods):
- TP53 multi-hit: del(17p) plus TP53 mutation, or two or more TP53
  mutations, or homozygous TP53 deletion (copy number 0). Cumulative
  TP53 VAF above 50 percent is a sensitivity analysis only (S2), not
  part of the primary definition.
- TP53 single-hit: exactly one TP53 lesion (del(17p) alone or one
  TP53 mutation alone).
- TP53 wild-type: no TP53 mutation and no del(17p).
- 1q gain: exactly 3 copies of 1q21; amplification: 4 or more copies.
  1q+ (primary): gain or amplification.
- Validation uses ADAPTED definitions (no TP53 sequencing in either
  GEO cohort): del17p by FISH and 1q+ by cytogenetics in GSE136337;
  any cytogenetic abnormality in GSE24080 (context only).
- Reference group: wild-type (discovery) or neither lesion
  (validation).
- DepMap release: 24Q4. Chronos -0.5 is the dependency threshold
  used in the P1A/P1E pipeline.

Output: figures/fig5-validation.png, 300 dpi.
Style: 0 em dash in all text. Plain hyphens only.
"""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VAL_CSV = os.path.join(ROOT, "data", "processed", "fig5_validation.csv")
DEP_CSV = os.path.join(ROOT, "data", "processed", "fig5_depmap.csv")
OUT_PNG = os.path.join(ROOT, "figures", "fig5-validation.png")

NAVY = "#1f3a5f"
TEAL = "#0e7c7b"
LIGHT_BLUE = "#7fb3d5"
GREY = "#5a5a5a"
CTX_GREY = "#8a8a8a"
BANNER_RED = "#b42318"

BLOCK_HEADERS = {
    "discovery": "Discovery, CoMMpass IA11, OS  (N=905, 177 deaths)",
    "validation": "Validation, GSE136337, OS  (n=426, 183 deaths)",
    "context": "Context only, GSE24080, OS  (n=554, 169 deaths)",
}
BLOCK_ORDER = ["discovery", "validation", "context"]


def load_validation(path):
    if not os.path.exists(path):
        print("ERROR: missing %s, refusing to render" % path, file=sys.stderr)
        sys.exit(2)
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh)
                if any((v or "").strip() for v in r.values())]
    if not rows:
        print("ERROR: no data rows in %s, refusing to render" % path,
              file=sys.stderr)
        sys.exit(2)
    out = []
    for r in rows:
        kind = r["kind"].strip().lower()
        block = r["block"].strip().lower()
        if block not in BLOCK_HEADERS:
            print("ERROR: unknown block %r in %s" % (block, path),
                  file=sys.stderr)
            sys.exit(2)
        item = {
            "block": block,
            "cohort": (r.get("cohort") or "").strip(),
            "endpoint": (r.get("endpoint") or "").strip(),
            "exposure": (r.get("exposure") or "").strip(),
            "model": (r.get("model") or "").strip(),
            "n_cohort": (r.get("n_cohort") or "").strip(),
            "n_exposed": (r.get("n_exposed") or "").strip(),
            "kind": kind,
            "note": (r.get("note") or "").strip(),
        }
        if kind in ("cohort", "context"):
            item["hr"] = float(r["hr"])
            item["ci_lo"] = float(r["ci_lo"])
            item["ci_hi"] = float(r["ci_hi"])
            item["p"] = (r.get("p") or "").strip()
        out.append(item)
    blocks = [b for b in BLOCK_ORDER if any(r["block"] == b for r in out)]
    if blocks != BLOCK_ORDER:
        print("ERROR: expected blocks %s, found %s in %s"
              % (BLOCK_ORDER, blocks, path), file=sys.stderr)
        sys.exit(2)
    if not any(r["kind"] == "not_estimable" for r in out):
        print("ERROR: no not_estimable row in %s, refusing to render"
              % path, file=sys.stderr)
        sys.exit(2)
    return out


def load_depmap(path):
    if not os.path.exists(path):
        print("ERROR: missing %s, refusing to render" % path, file=sys.stderr)
        sys.exit(2)
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh)
                if any((v or "").strip() for v in r.values())]
    if not rows:
        print("ERROR: no data rows in %s, refusing to render" % path,
              file=sys.stderr)
        sys.exit(2)
    return [{
        "gene": r["gene"].strip(),
        "median_chronos": float(r["median_chronos"]),
        "gdsc_drug": r["gdsc_drug"].strip(),
        "highlight": r["highlight"].strip() == "1",
    } for r in rows]


def draw_forest(ax, ax_table, rows):
    """Panel A. Rows plotted top to bottom in CSV order, grouped by
    block with a section header above each block."""
    n_sec = len(set(r["block"] for r in rows))
    top = len(rows) + n_sec + 0.8
    y = top
    ys = []
    header_y = {}
    seen = set()
    for r in rows:
        if r["block"] not in seen:
            seen.add(r["block"])
            y -= 1.3  # band for the section header (clear of row text)
            header_y[r["block"]] = y + 0.65
        y -= 1.0
        ys.append(y)
    ax.set_xlim(0.35, 5.0)
    ax.set_xscale("log")
    ax.set_ylim(0.2, top)
    ax.set_yticks(ys)
    ax.set_yticklabels(
        ["%s, %s" % (r["exposure"], r["model"]) for r in rows],
        fontsize=8.5)
    ax.set_xlabel("Hazard ratio for OS (log scale), exposed vs reference",
                  fontsize=9)
    ax.axvline(1.0, color=GREY, linewidth=1.0, linestyle="--")
    ax.set_xticks([0.5, 1, 2, 4])
    ax.set_xticklabels(["0.5", "1", "2", "4"], fontsize=9)
    ax.tick_params(axis="y", length=0)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color(GREY)
    ax.grid(axis="x", color="#e5e5e5", linewidth=0.7)
    ax.set_axisbelow(True)

    for r, yy in zip(rows, ys):
        if r["kind"] == "not_estimable":
            ax.text(1.0, yy, "not estimable (n=2)",
                    fontsize=8.5, color=BANNER_RED, ha="center",
                    va="center", fontweight="bold")
            continue
        color = NAVY if r["kind"] == "cohort" else CTX_GREY
        marker = "s" if r["kind"] == "cohort" else "o"
        ax.plot([r["ci_lo"], r["ci_hi"]], [yy, yy],
                color=color, linewidth=1.6, zorder=3)
        ax.plot([r["hr"]], [yy], marker=marker, markersize=8,
                color=color, markeredgecolor="white",
                markeredgewidth=0.8, zorder=4)
    for block, hy in header_y.items():
        # White background behind the header text so the HR=1 dashed
        # line and the grid cannot strike through the words.
        ax.text(0.01, hy, BLOCK_HEADERS[block],
                transform=matplotlib.transforms.blended_transform_factory(
                    ax.transAxes, ax.transData),
                fontsize=9, fontweight="bold", color=NAVY,
                ha="left", va="center",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.5))

    ax_table.set_xlim(0, 1.0)
    ax_table.set_ylim(0.2, top)
    ax_table.axis("off")
    ax_table.text(0.0, top - 0.15, "HR (95% CI)", fontsize=8.5,
                  fontweight="bold", va="center")
    ax_table.text(0.58, top - 0.15, "N", fontsize=8.5,
                  fontweight="bold", va="center")
    ax_table.text(0.76, top - 0.15, "n exp", fontsize=8.5,
                  fontweight="bold", va="center")
    for r, yy in zip(rows, ys):
        if r["kind"] == "not_estimable":
            ax_table.text(0.0, yy, "not estimable", fontsize=8.5,
                          color=BANNER_RED, fontweight="bold", va="center")
        else:
            hr_txt = "%.2f (%.2f-%.2f)" % (r["hr"], r["ci_lo"], r["ci_hi"])
            color = NAVY if r["kind"] == "cohort" else CTX_GREY
            ax_table.text(0.0, yy, hr_txt, fontsize=8.5,
                          color=color, va="center")
        ax_table.text(0.58, yy, r["n_cohort"], fontsize=8.5, va="center")
        ax_table.text(0.76, yy, r["n_exposed"], fontsize=8.5, va="center")


def draw_depmap(ax, ax_table, genes):
    """Panel B. Genes plotted strongest dependency at the top. The
    highlighted MDM2 row sits at the bottom, separated by a gap."""
    normal = [g for g in genes if not g["highlight"]]
    extra = [g for g in genes if g["highlight"]]
    ordered = sorted(normal, key=lambda g: g["median_chronos"])
    n = len(ordered) + len(extra)
    ys = []
    y = n + 1.0
    for _ in ordered:
        ys.append(y)
        y -= 1.0
    y -= 0.6  # gap before the highlighted row
    extra_ys = []
    for _ in extra:
        extra_ys.append(y)
        y -= 1.0
    all_genes = ordered + extra
    all_ys = ys + extra_ys
    top = n + 2.3
    ax.set_xlim(-2.85, 0.35)
    ax.set_ylim(0.2, top)
    ax.set_yticks(all_ys)
    ax.set_yticklabels([g["gene"] for g in all_genes], fontsize=9,
                       fontweight="bold")
    ax.set_xlabel("Median Chronos score across 19 myeloma cell lines "
                  "(more negative = stronger dependency)", fontsize=9)
    ax.axvline(-0.5, color=BANNER_RED, linewidth=1.2, linestyle="--")
    ax.text(-0.5, top - 0.35, "Chronos -0.5", fontsize=8.5,
            color=BANNER_RED, ha="center", va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    ax.set_xticks([-2.5, -2.0, -1.5, -1.0, -0.5, 0.0])
    ax.set_xticklabels(["-2.5", "-2.0", "-1.5", "-1.0", "-0.5", "0"],
                       fontsize=9)
    ax.tick_params(axis="y", length=0)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color(GREY)
    ax.grid(axis="x", color="#e5e5e5", linewidth=0.7)
    ax.set_axisbelow(True)
    for g, yy in zip(all_genes, all_ys):
        color = TEAL if g["highlight"] else (
            NAVY if g["median_chronos"] <= -0.6 else LIGHT_BLUE)
        ax.barh(yy, g["median_chronos"], height=0.62, color=color,
                edgecolor="white", linewidth=0.8, zorder=3)
        # Value label in dark navy OUTSIDE the bar tip, on the white
        # background (F5-02 fix: never white text outside a bar).
        ax.text(g["median_chronos"] - 0.07, yy,
                "%.2f" % g["median_chronos"], fontsize=8.5,
                ha="right", va="center", color=NAVY,
                fontweight="bold", zorder=4)
    ax_table.set_xlim(0, 1)
    ax_table.set_ylim(0.2, top)
    ax_table.axis("off")
    ax_table.text(0.02, top - 0.35, "GDSC matched drug", fontsize=9,
                  fontweight="bold", va="center")
    for g, yy in zip(all_genes, all_ys):
        weight = "bold" if g["highlight"] else "normal"
        ax_table.text(0.02, yy, g["gdsc_drug"], fontsize=9,
                      fontweight=weight, va="center")


def main():
    val_rows = load_validation(VAL_CSV)
    dep_rows = load_depmap(DEP_CSV)

    fig = plt.figure(figsize=(11.5, 9.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.75, 1.0],
                          width_ratios=[1.6, 1.0],
                          hspace=0.55, wspace=0.06)
    fig.subplots_adjust(left=0.36, right=0.985, top=0.915, bottom=0.14)

    fig.text(0.5, 0.968,
             "Figure 5. TP53-class discovery and external validation, "
             "and DepMap dependency ranking",
             fontsize=11.5, fontweight="bold", ha="center", va="center")

    ax_a = fig.add_subplot(gs[0, 0])
    ax_a_table = fig.add_subplot(gs[0, 1])
    ax_a.set_title("A. TP53-class HRs for OS: CoMMpass discovery and "
                   "UAMS validation",
                   fontsize=10.5, fontweight="bold", loc="left", pad=8)
    draw_forest(ax_a, ax_a_table, val_rows)

    ax_b = fig.add_subplot(gs[1, 0])
    ax_b_table = fig.add_subplot(gs[1, 1])
    ax_b.set_title("B. Top 10 panel dependencies, DepMap 24Q4 "
                   "(MDM2 highlighted: TP53 WT-selective)",
                   fontsize=10.5, fontweight="bold", loc="left", pad=8)
    draw_depmap(ax_b, ax_b_table, dep_rows)

    # Footer: three short lines, well below the Panel B x-label.
    fig.text(0.02, 0.080,
             "Primary validation of the mutation-based TP53 class is not "
             "possible: neither GEO cohort has TP53 sequencing.",
             fontsize=7.5, color=GREY, ha="left", va="bottom")
    fig.text(0.02, 0.050,
             "No pooled estimate: exposures differ across cohorts, and "
             "GSE136337 and GSE24080 share 138 patients.",
             fontsize=7.5, color=GREY, ha="left", va="bottom")
    fig.text(0.02, 0.020,
             "Sources: F2-7 CoMMpass TP53-class Cox (IA11, N=905), "
             "Worker 8 validation, Worker 9 DepMap 24Q4 (19 lines). "
             "See fig5-caption.md.",
             fontsize=7.5, color=GREY, ha="left", va="bottom")

    os.makedirs(os.path.dirname(OUT_PNG), exist_ok=True)
    fig.savefig(OUT_PNG, dpi=300)
    plt.close(fig)
    print("Wrote %s (300 dpi, real data: %d validation rows, %d genes)"
          % (OUT_PNG, len(val_rows), len(dep_rows)))


if __name__ == "__main__":
    main()
