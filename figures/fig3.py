#!/usr/bin/env python3
"""Figure 3: Forest plot of multivariable Cox hazard ratios for overall
survival (OS, primary endpoint).

TP53-class myeloma manuscript (TP53 multi-hit vs single-hit vs
wild-type, CoMMpass). Worker R1-13 of 35, replacement project.
Adapted from Worker F2-23 fig3.py (double-hit manuscript, v2).

STATUS: REAL DATA once rendered from Worker R1-2 output. No number in
this figure is dummy, placeholder, or imputed.

INPUT (both required, script FAILS CLOSED with exit 2 otherwise):
  - figures/fig3-input.csv  (Cox HRs, built programmatically from the
    R1-2 output; see the builder script)
  - figures/fig3-meta.json  (cohort, analytic N, OS events, median
    follow-up, models, software, source output files)

DESIGN: ONE panel (OS), FIVE rows in two sections.
  Primary section - TP53-class model (3 levels + age per 10 years):
    1. TP53 multi-hit vs wild-type (primary comparison)
    2. TP53 single-hit vs wild-type
    3. Age, per 10 years (from the TP53-class model)
  Secondary-context section - four-group model (double-hit analysis):
    4. 1q gain only vs neither
    5. Double-hit: TP53 multi-hit + 1q gain (exploratory)
  The age row is taken from the TP53-class model, not from the
  four-group model; the two fits give slightly different age HRs
  (1.609 vs 1.615) and the figure uses the primary-model value.
  Context rows are drawn in a muted colour and labelled as secondary
  context; they are not part of the primary model.

There is NO PFS panel: PFS was not analyzable because progression
fields are empty for all 995 patients in the GDC release (Methods
2.5.2 gate). There are NO R-ISS rows: R-ISS, ISS, and treatment era
are not available in the GDC release, so neither the frozen M1 nor
the M2 sensitivity model could run. The script REJECTS any R-ISS, LDH,
IgH-translocation, age>=65, sex, induction, or ASCT row, and any PFS
row, with an error.

EXPLORATORY FLAG: the double-hit context row is based on n=5 patients
with 4 OS events, below the pre-specified threshold (Group D <20
patients or <10 OS events). It is plotted with its exact 95% CI and
labelled exploratory in the footer; the manuscript must not claim a
definitive effect from it.

QA FIXES CARRIED OVER (Worker 27 / F2-23, qa/02-figure-qa.md):
  - F3-01 BLOCKING: HR text is drawn in a dedicated text axis, never
    at x=8.4 outside the plot x-range. The x-axis limit expands
    dynamically (next power-of-2 tick) if a real upper CI exceeds 8;
    here the double-hit upper CI is 40.340, so the axis runs to 64.
  - F3-02: the HR=1.0 reference line carries a small "no effect" label.
  - Display rounding: HRs are printed with round-half-up on the CSV
    decimal strings (Decimal), so the printed digits match Table 2
    exactly. Binary-float formatting would disagree with the table.

OUTPUT: figures/fig3-forest.png (300 dpi).

RUN: python3 figures/fig3.py
  from the manuscript root: python3 ~/workspace/myeloma-tp53-class-manuscript/figures/fig3.py

STYLE: journal-ready, no em dash anywhere, sans-serif, log-scale x-axis.
"""

import csv
import json
import os
import sys
import textwrap
from decimal import Decimal, ROUND_HALF_UP

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT_CSV = os.path.join(HERE, "fig3-input.csv")
META_JSON = os.path.join(HERE, "fig3-meta.json")
OUTPUT_PNG = os.path.join(HERE, "fig3-forest.png")

# Rows of the models actually fitted. No other rows exist.
PRIMARY_COVARIATES = [
    "TP53 multi-hit vs wild-type",
    "TP53 single-hit vs wild-type",
    "Age, per 10 years",
]
CONTEXT_COVARIATES = [
    "1q gain only vs neither",
    "Double-hit: TP53 multi-hit + 1q gain",
]
ALL_COVARIATES = PRIMARY_COVARIATES + CONTEXT_COVARIATES

FORBIDDEN_LABELS = {
    "Age >= 65 years": "age is modelled per 10 years, not dichotomised",
    "High LDH": "LDH is an R-ISS component and is not entered separately",
    "High-risk IgH translocation": "high-risk translocation is an R-ISS component and is not entered separately",
    "R-ISS II vs I": "R-ISS is not available in the GDC release and is not in the fitted model",
    "R-ISS III vs I": "R-ISS is not available in the GDC release and is not in the fitted model",
    "R-ISS III vs I-II": "R-ISS is not available in the GDC release and is not in the fitted model",
    "Sex: male vs female": "sex is not in the fitted models",
    "Induction: PI + IMiD triplet/quadruplet vs other": "induction is not in the fitted models",
    "Frontline ASCT: yes vs no (landmark)": "ASCT is not in the fitted models",
    "Double-hit: TP53 multi-hit + 1q gain (primary)": "double-hit is a secondary-context row here, not the primary exposure",
}

META_REQUIRED = [
    "cohort", "analytic_n", "os_events",
    "median_followup_months", "model", "software", "source_file",
    "context_source_file",
]


def fail(message):
    print(f"ERROR: {message}", file=sys.stderr)
    print("Figure 3 NOT rendered. Supply real Worker R1-2 output first.",
          file=sys.stderr)
    sys.exit(2)


def load_meta():
    if not os.path.exists(META_JSON):
        fail(f"missing {META_JSON} (cohort, N, events, follow-up, models, sources).")
    try:
        with open(META_JSON, encoding="utf-8") as f:
            meta = json.load(f)
    except Exception as exc:  # noqa: BLE001 - fail closed on unreadable meta
        fail(f"could not read {META_JSON}: {exc}")
    missing = [k for k in META_REQUIRED if k not in meta or meta[k] in ("", None)]
    if missing:
        fail(f"{META_JSON} is missing required fields: {', '.join(missing)}")
    return meta


def fmt2(raw):
    """Format a CSV number string to 2 decimals, round-half-up on the
    decimal string (not on the binary float). Decimal rounding is kept
    so the printed digits match Table 2 exactly: binary-float
    formatting turned the pre-freeze double-hit CI 5.265-40.135 into
    5.26-40.13, while Table 2 printed 5.27-40.14."""
    return str(Decimal(raw).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def load_rows():
    """Return validated OS rows with section tags. No placeholder fallback."""
    if not os.path.exists(INPUT_CSV):
        fail(f"missing {INPUT_CSV} (real Cox HRs from Worker R1-2).")
    rows = []
    try:
        with open(INPUT_CSV, newline="", encoding="utf-8") as f:
            for rec in csv.DictReader(f):
                label = (rec.get("label") or "").strip()
                endpoint = (rec.get("endpoint") or "").strip().upper()
                section = (rec.get("section") or "").strip().lower()
                if not label and not endpoint:
                    continue
                if endpoint == "PFS":
                    fail("PFS rows are not accepted: no PFS output exists "
                         "(progression fields empty for all patients).")
                if endpoint != "OS":
                    fail(f"row {label!r} has endpoint {endpoint!r}; must be OS.")
                if section not in ("primary", "context"):
                    fail(f"row {label!r} has section {section!r}; must be "
                         "primary or context.")
                if label in FORBIDDEN_LABELS:
                    fail(f"forbidden covariate label {label!r}: "
                         f"{FORBIDDEN_LABELS[label]}.")
                if label not in ALL_COVARIATES:
                    fail(f"unknown covariate label {label!r}. Allowed labels: "
                         f"{'; '.join(ALL_COVARIATES)}")
                expected = ("primary" if label in PRIMARY_COVARIATES
                            else "context")
                if section != expected:
                    fail(f"row {label!r} is in section {section!r} but "
                         f"belongs in section {expected!r}.")
                try:
                    hr = float(rec["hr"])
                    lower = float(rec["lower"])
                    upper = float(rec["upper"])
                except (KeyError, TypeError, ValueError):
                    fail(f"row {label!r} (OS) has non-numeric hr/lower/upper.")
                if not (hr > 0 and 0 < lower <= hr <= upper):
                    fail(f"row {label!r} (OS) fails 0 < lower <= HR <= upper: "
                         f"HR {hr}, 95% CI {lower}-{upper}.")
                p = (rec.get("p") or "").strip()
                n = (rec.get("n") or "").strip()
                if not p or not n:
                    fail(f"row {label!r} (OS) is missing p-value or n.")
                rows.append({"label": label, "endpoint": endpoint,
                             "section": section,
                             "hr": hr, "lower": lower, "upper": upper,
                             "hr_raw": (rec["hr"] or "").strip(),
                             "lower_raw": (rec["lower"] or "").strip(),
                             "upper_raw": (rec["upper"] or "").strip(),
                             "p": p, "n": n})
    except SystemExit:
        raise
    except Exception as exc:  # noqa: BLE001 - fail closed on unreadable input
        fail(f"could not read {INPUT_CSV}: {exc}")
    if not rows:
        fail(f"{INPUT_CSV} contains no data rows.")
    have = {(r["label"], r["section"]) for r in rows}
    missing = [(lab, "primary" if lab in PRIMARY_COVARIATES else "context")
               for lab in ALL_COVARIATES
               if (lab, "primary" if lab in PRIMARY_COVARIATES else "context")
               not in have]
    if missing:
        fail("figure is missing rows: "
             + ", ".join(f"{lab} ({sec})" for lab, sec in missing) + ".")
    seen = set()
    for r in rows:
        key = (r["label"], r["endpoint"])
        if key in seen:
            fail(f"duplicate row for {r['label']!r} (OS).")
        seen.add(key)
    return rows


def x_limit(rows):
    """Smallest power-of-2 tick >= max upper CI, at least 8 (F3-01)."""
    max_upper = max(r["upper"] for r in rows)
    limit = 8.0
    while limit < max_upper:
        limit *= 2
    return limit


def main():
    meta = load_meta()
    rows = load_rows()
    xmax = x_limit(rows)

    # Display order: primary block on top, then a gap, then context block.
    order = {label: i for i, label in enumerate(ALL_COVARIATES)}
    rows.sort(key=lambda r: order.get(r["label"], 99))
    labels = [r["label"] for r in rows]
    # y positions: primary rows at 4, 3, 2; gap; context rows at 0.6, -0.4.
    ypos = [4.0, 3.0, 2.0, 0.6, -0.4]
    ymap = {label: y for label, y in zip(labels, ypos)}

    fig = plt.figure(figsize=(10.5, 5.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[3.0, 2.4],
                          wspace=0.04, left=0.30, right=0.99,
                          top=0.80, bottom=0.30)
    ax = fig.add_subplot(gs[0, 0])
    ax_txt = fig.add_subplot(gs[0, 1], sharey=ax)
    ax_txt.set_xlim(0, 1)
    ax_txt.axis("off")

    ax.set_xscale("log")
    ax.set_xlim(0.25, xmax)
    ticks = [0.25, 0.5, 1, 2, 4, 8]
    while ticks[-1] < xmax:
        ticks.append(ticks[-1] * 2)
    ax.set_xticks(ticks)
    ax.set_xticklabels([("0.25" if t == 0.25 else "0.5" if t == 0.5 else str(int(t)))
                        for t in ticks], fontsize=9)
    ax.axvline(1.0, color="#666666", linewidth=1.0, linestyle="-", zorder=1)
    # F3-02: label the reference line inside the plot.
    ax.text(1.0, 4.75, " no effect", va="bottom", ha="left",
            fontsize=8, color="#666666")
    ax.set_ylim(-1.3, 4.9)
    ax.set_yticks([ymap[lab] for lab in labels])
    ax.set_yticklabels(labels, fontsize=9)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=9)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color("#999999")
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)

    # Section headers and divider between the primary and context blocks.
    ax.text(0.25, 4.45, "Primary model: TP53 class (3 levels) + age",
            va="center", ha="left", fontsize=9, fontweight="bold",
            color="#1F4E79")
    ax.axhline(1.3, color="#CCCCCC", linewidth=0.8, zorder=1)
    ax.text(0.25, 1.05, "Secondary context: four-group model",
            va="center", ha="left", fontsize=9, fontweight="bold",
            color="#666666")

    color_primary = "#1F4E79"
    color_context = "#7A9BB8"
    for r in rows:
        yi = ymap[r["label"]]
        color = color_primary if r["section"] == "primary" else color_context
        ax.plot([r["lower"], r["upper"]], [yi, yi], color=color,
                linewidth=1.6, solid_capstyle="round", zorder=3)
        ax.plot([r["lower"], r["lower"]], [yi - 0.18, yi + 0.18],
                color=color, linewidth=1.2, zorder=3)
        ax.plot([r["upper"], r["upper"]], [yi - 0.18, yi + 0.18],
                color=color, linewidth=1.2, zorder=3)
        ax.scatter([r["hr"]], [yi], s=64, color=color,
                   edgecolor="white", linewidth=1.0, zorder=4)
        text = (f"HR {fmt2(r['hr_raw'])} ({fmt2(r['lower_raw'])}-{fmt2(r['upper_raw'])})  "
                f"p {r['p']}  (n={r['n']})")
        ax_txt.text(0.0, yi, text, va="center", ha="left",
                    fontsize=8.5, color="#333333")

    ax.set_title("Overall survival (primary endpoint)",
                 fontsize=11, fontweight="bold", loc="left", pad=10)
    ax.set_xlabel("Hazard ratio (log scale)", fontsize=10)
    ax.set_ylabel("")

    fig.suptitle("Figure 3. Multivariable Cox regression: TP53 class in myeloma",
                 fontsize=12, fontweight="bold", x=0.30, ha="left")
    fig.text(0.30, 0.92,
             "TP53 multi-hit vs single-hit vs wild-type  |  "
             f"{meta['cohort']}, analytic N={meta['analytic_n']}",
             fontsize=9.5, color="#555555", ha="left", va="top")
    # Footer text is manually line-broken (no wrap=True, no
    # bbox_inches="tight"): wrapped figure text reports its unwrapped
    # width to the tight bounding box and inflates the canvas with
    # empty space. Fixed figsize + fixed save keeps 3150x1740 px.
    footer_model = (
        f"Multivariable Cox models ({meta['model']}); OS events n={meta['os_events']}, "
        f"median follow-up {meta['median_followup_months']} months. "
        f"Source: {meta['source_file']} ({meta['software']}); "
        f"context rows: {meta['context_source_file']}.")
    footer_note = (
        "* Double-hit row is exploratory: n=5, 4 OS events (pre-specified rule: "
        "n<20 or <10 OS events). PFS not analyzable: no progression dates in the "
        "GDC release. R-ISS not in the fitted models: not available in the "
        "GDC release.")
    fig.text(0.30, 0.235, "\n".join(textwrap.wrap(footer_model, width=118)),
             fontsize=8, color="#555555", ha="left", va="top")
    fig.text(0.30, 0.105, "\n".join(textwrap.wrap(footer_note, width=118)),
             fontsize=8, color="#555555", ha="left", va="top")

    fig.savefig(OUTPUT_PNG, dpi=300)
    print(f"Wrote {OUTPUT_PNG} (real data, rows={len(rows)}, xmax={xmax:g})")


if __name__ == "__main__":
    main()
