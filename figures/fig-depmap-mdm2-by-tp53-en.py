#!/usr/bin/env python3
"""Re-render the DepMap MDM2-by-TP53 dot plot in English.

Source figure (Indonesian):
  figures/fig-depmap-mdm2-by-tp53-source.png
  (byte-identical copy of figures/09-mdm2-by-tp53.png from the
  double-hit project; builder analysis/09-depmap-myeloma.py)

This script rebuilds the SAME plot from the SAME verified inputs,
changing only the language of titles and labels. No number changes.

Verified inputs (fail closed, exit 2, on any mismatch):
  - DepMap Public 24Q4 CRISPRGeneEffect.csv, Figshare article
    27993248, MD5 6edf7ade09b9b34199210b559d4745d3. Place it at
    data/validation/CRISPRGeneEffect.csv (428 MB, not included in
    this repository); the script refuses to render without it.
  - Frozen myeloma cohort data/processed/09-myeloma-cohort.csv
    (in this repository): n=19, TP53 mutant 12, WT 7
  - Frozen panel results data/processed/09-panel-results.csv (in
    this repository), MDM2 row: median WT -1.3107643322842482,
    median mutant -0.2277775312241547, p exact
    0.0002778439310947051, q panel 0.011947289037072319

Layout kept identical to the source builder: figsize (7.5, 4.5),
jitter rng seed 9, marker size 55, median bars, Chronos -0.5
dashed line. Only the dpi is raised 200 -> 300 for manuscript use.

English strings (0 em dash):
  - Title: "MDM2 dependency in DepMap 24Q4 myeloma cell lines /
    median WT -1.31 vs mutant -0.23, nominal exact p = 0.0002778"
  - Y label: "MDM2 Chronos score"
  - X labels: "TP53 WT", "TP53 mutant"
  - Legend: "TP53 WT (n=7)", "TP53 mutant (n=12)"
  - Threshold annotation: "Chronos -0.5 (dependency threshold)"

Output: figures/fig-depmap-mdm2-by-tp53-en.png (300 dpi).
"""

import hashlib
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CE_PATH = os.path.join(ROOT, "data", "validation", "CRISPRGeneEffect.csv")
COHORT_PATH = os.path.join(ROOT, "data", "processed", "09-myeloma-cohort.csv")
PANEL_PATH = os.path.join(ROOT, "data", "processed", "09-panel-results.csv")
OUT_PNG = os.path.join(
    ROOT, "figures", "fig-depmap-mdm2-by-tp53-en.png")

EXPECTED_MD5 = "6edf7ade09b9b34199210b559d4745d3"
FROZEN_MED_WT = -1.3107643322842482
FROZEN_MED_MUT = -0.2277775312241547
FROZEN_P = 0.0002778439310947051


def fail(msg):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(2)


def main():
    for path in (CE_PATH, COHORT_PATH, PANEL_PATH):
        if not os.path.exists(path):
            fail("missing input %s, refusing to render" % path)

    h = hashlib.md5()
    with open(CE_PATH, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    if h.hexdigest() != EXPECTED_MD5:
        fail("CRISPRGeneEffect.csv MD5 %s != expected %s"
             % (h.hexdigest(), EXPECTED_MD5))
    print("CRISPRGeneEffect.csv MD5 OK: " + EXPECTED_MD5)

    cohort = pd.read_csv(COHORT_PATH)
    if len(cohort) != 19:
        fail("cohort n=%d, expected 19" % len(cohort))
    mut_mask = cohort["TP53_mut"].values == 1
    wt_mask = ~mut_mask
    if int(mut_mask.sum()) != 12 or int(wt_mask.sum()) != 7:
        fail("cohort split mut=%d WT=%d, expected 12/7"
             % (int(mut_mask.sum()), int(wt_mask.sum())))
    print("Cohort OK: n=19, TP53 mutant 12, WT 7")

    ce = pd.read_csv(CE_PATH, index_col=0)
    ce.columns = [c.split(" (")[0] for c in ce.columns]
    mdm2 = ce.loc[cohort["ModelID"].tolist(), "MDM2"].astype(float).values
    med_wt = float(np.median(mdm2[wt_mask]))
    med_mut = float(np.median(mdm2[mut_mask]))
    if abs(med_wt - FROZEN_MED_WT) > 1e-9:
        fail("median WT %.12f != frozen %.12f" % (med_wt, FROZEN_MED_WT))
    if abs(med_mut - FROZEN_MED_MUT) > 1e-9:
        fail("median mutant %.12f != frozen %.12f"
             % (med_mut, FROZEN_MED_MUT))
    p_exact = float(mannwhitneyu(mdm2[mut_mask], mdm2[wt_mask],
                                 alternative="two-sided",
                                 method="exact").pvalue)
    if abs(p_exact - FROZEN_P) > 1e-12:
        fail("recomputed p %.12g != frozen %.12g" % (p_exact, FROZEN_P))
    frac_wt = float(np.mean(mdm2[wt_mask] < -0.5))
    frac_mut = float(np.mean(mdm2[mut_mask] < -0.5))
    if int((mdm2[wt_mask] < -0.5).sum()) != 5:
        fail("WT dependent count != 5/7")
    if int((mdm2[mut_mask] < -0.5).sum()) != 0:
        fail("mutant dependent count != 0/12")
    print("Medians OK: WT %.4f, mutant %.4f, p exact %.7g, "
          "dependent WT 5/7, mutant 0/12"
          % (med_wt, med_mut, p_exact))

    panel = pd.read_csv(PANEL_PATH)
    row = panel.loc[panel["gene"] == "MDM2"]
    if len(row) != 1:
        fail("MDM2 row not found exactly once in panel results")
    row = row.iloc[0]
    if abs(float(row["median_chronos_wt"]) - FROZEN_MED_WT) > 1e-9:
        fail("panel CSV median_chronos_wt mismatch")
    if abs(float(row["median_chronos_mut"]) - FROZEN_MED_MUT) > 1e-9:
        fail("panel CSV median_chronos_mut mismatch")
    if abs(float(row["p_wilcox_exact"]) - FROZEN_P) > 1e-12:
        fail("panel CSV p mismatch")
    if abs(float(row["frac_dependent_wt"]) - 5.0 / 7.0) > 1e-12:
        fail("panel CSV frac_dependent_wt mismatch")
    if abs(float(row["frac_dependent_mut"]) - 0.0) > 1e-12:
        fail("panel CSV frac_dependent_mut mismatch")
    print("Panel results CSV cross-check OK (MDM2 row)")

    plt.rcParams.update({"font.size": 10})
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    x_wt = np.random.default_rng(9).normal(0, 0.08, size=int(wt_mask.sum()))
    x_mut = np.random.default_rng(9).normal(1, 0.08,
                                            size=int(mut_mask.sum()))
    ax.scatter(x_wt, mdm2[wt_mask], s=55, label="TP53 WT (n=7)")
    ax.scatter(x_mut, mdm2[mut_mask], s=55, label="TP53 mutant (n=12)")
    ax.plot([-0.25, 0.25], [med_wt] * 2, color="black", lw=2)
    ax.plot([0.75, 1.25], [med_mut] * 2, color="black", lw=2)
    ax.axhline(-0.5, color="grey", ls="--", lw=1)
    ax.text(1.32, -0.44, "Chronos -0.5 (dependency threshold)",
            ha="right", va="bottom", fontsize=8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["TP53 WT", "TP53 mutant"])
    ax.set_ylabel("MDM2 Chronos score")
    ax.set_title("MDM2 dependency in DepMap 24Q4 myeloma cell lines\n"
                 "median WT %.2f vs mutant %.2f, nominal exact p = %.4g"
                 % (med_wt, med_mut, p_exact))
    ax.legend(frameon=False)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_PNG), exist_ok=True)
    fig.savefig(OUT_PNG, dpi=300)
    plt.close(fig)

    sha = hashlib.sha256()
    with open(OUT_PNG, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            sha.update(chunk)
    print("Wrote %s (300 dpi, SHA-256 %s)"
          % (OUT_PNG, sha.hexdigest()))


if __name__ == "__main__":
    main()
