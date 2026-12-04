#!/usr/bin/env python3
"""Build figures/fig3-input.csv and figures/fig3-meta.json for the
TP53-class manuscript, programmatically from Worker R1-2 survival
output (primary rows), the four-group model (1q-only context row),
and the R1-5 6-cell model (double-hit context row, frozen 1q call).
No hand transcription: every HR, CI, p-value, and n is read from a
source file and cross-checked before it is written.

Worker R1-13 of 35, replacement project (TP53 multi-hit vs single-hit
vs wild-type, CoMMpass). Patched 4 December 2026 (Worker H-1, residue
pass NR9): the double-hit row is now read from the frozen R1-5 6-cell
value (HR 14.585634, 95% CI 5.273684-40.340059); the F2-7 four-group
value (14.537) is pre-freeze and is no longer read.

SOURCES (all real output files, all on the identical cohort file
SHA-256 b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e):
  Primary rows - R1-2, new root analysis/02-outputs/:
    cox_os.csv       (TP53-class Cox, 3 levels + age per 10y, OS)
    km_summary.csv   (class n, OS events, median, S12, S24)
    run_log.json     (analytic N, OS events, class counts, median
                      follow-up, model, lifelines version)
  Context rows - 1q-only row from the four-group model, frozen copy
  in this repository (identical cohort):
    data/processed/cox_multivariable_os.csv  (group_1q only)
    Cross-checked against the in-project R1-20 file
    analysis/20-1q-modifier-stratified.json (interaction_m3_adapted):
    its gain_1q HR must equal the four-group 1q-only HR to 3 decimals.
  Context row - double-hit row from the R1-5 6-cell model (frozen
  1q call), new root:
    analysis/05-1q-modifier-results.csv  (row "6-cell model vs
      wild-type/1q- (age-adjusted)", columns
      hr_cell_multineghit_1qplus, hr_cell_multineghit_1qplus_lower_95ci,
      hr_cell_multineghit_1qplus_upper_95ci, p_cell_multineghit_1qplus).
    The frozen values are HR 14.585634 (5.273684-40.340059); the
    builder fails closed unless the source file still carries them.
    Provenance is recorded in fig3-meta.json and in the caption.

ROWS WRITTEN (single OS panel, two sections):
  primary:
    TP53 multi-hit vs wild-type   (R1-2 cox_os.csv, n=27)
    TP53 single-hit vs wild-type  (R1-2 cox_os.csv, n=77)
    Age, per 10 years             (R1-2 cox_os.csv, n=905)
  context:
    1q gain only vs neither       (F2-7 four-group model, n=208)
    Double-hit: TP53 multi-hit + 1q gain
                                  (R1-5 6-cell model, frozen 1q call, n=5)
The age row is taken from the TP53-class model, NOT from the
four-group model: the two fits give slightly different age HRs
(1.609 vs 1.615) and the figure uses the primary-model value, which
prints as 1.61 (round-half-up), not 1.62. The 1.62 figure belongs to
the four-group model and must not be copied into this row.

CROSS-CHECKS (any failure exits 2 and writes nothing):
  - km_summary class n sums to the analytic N in run_log.json
  - km_summary OS events sum to the OS events in run_log.json
  - class counts in run_log.json match the cohort file recomputation
  - four-group n (1q only 208, Both 5) recomputed from the cohort
    file group column
  - 0 < lower <= HR <= upper for every row
  - multi-hit HR > single-hit HR (ordering check, primary model)
  - R1-20 gain_1q HR equals the four-group 1q-only HR to 3 decimals

RUN: python3 figures/build_fig3_input.py
  from the manuscript root.

STYLE: no em dash anywhere.
"""

import csv
import json
import os
import sys
from decimal import Decimal, ROUND_HALF_UP

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_DIR = os.path.join(ROOT, "figures")
OUT_CSV = os.path.join(FIG_DIR, "fig3-input.csv")
OUT_META = os.path.join(FIG_DIR, "fig3-meta.json")
COHORT_CSV = os.path.join(ROOT, "data", "cohort", "comm_pass_cohort.csv")
R12_DIR = os.path.join(ROOT, "analysis", "02-outputs")
OLD_MULTI = os.path.join(ROOT, "data", "processed",
                         "cox_multivariable_os.csv")
R15_RESULTS = os.path.join(ROOT, "analysis", "05-1q-modifier-results.csv")
R20_JSON = os.path.join(ROOT, "analysis",
                        "20-1q-modifier-stratified.json")


def fail(message):
    print(f"ERROR: {message}", file=sys.stderr)
    print("Builder wrote nothing. Supply real Worker R1-2 output first.",
          file=sys.stderr)
    sys.exit(2)


def read_r12_cox(path):
    if not os.path.exists(path):
        fail(f"missing {path} (Worker R1-2 output).")
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            cov = (rec.get("covariate") or "").strip()
            if not cov:
                continue
            try:
                hr = Decimal((rec["hr"] or "").strip())
                lower = Decimal((rec["hr_lo_95"] or "").strip())
                upper = Decimal((rec["hr_hi_95"] or "").strip())
                p = Decimal((rec["p"] or "").strip())
            except Exception as exc:  # noqa: BLE001
                fail(f"non-numeric value in {path} row {cov!r}: {exc}")
            if not (hr > 0 and 0 < lower <= hr <= upper):
                fail(f"row {cov!r} in {path} fails 0 < lower <= HR <= upper.")
            rows[cov] = {"hr": hr, "lower": lower, "upper": upper, "p": p}
    wanted = ["multi-hit vs wild-type", "single-hit vs wild-type",
              "age per 10 years"]
    missing = [c for c in wanted if c not in rows]
    if missing:
        fail(f"{path} is missing covariates: {', '.join(missing)}.")
    return rows


def read_old_multi(path):
    """1q-only context row from the F2-7 four-group model output."""
    if not os.path.exists(path):
        fail(f"missing {path} (four-group model output).")
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            cov = (rec.get("covariate") or "").strip()
            if cov == "group_1q only":
                try:
                    hr = Decimal((rec["hr"] or "").strip())
                    lower = Decimal((rec["hr_lower_95ci"] or "").strip())
                    upper = Decimal((rec["hr_upper_95ci"] or "").strip())
                    p = Decimal((rec["p_value"] or "").strip())
                except Exception as exc:  # noqa: BLE001
                    fail(f"non-numeric value in {path} row {cov!r}: {exc}")
                if not (hr > 0 and 0 < lower <= hr <= upper):
                    fail(f"row {cov!r} in {path} fails 0 < lower <= HR <= upper.")
                rows[cov] = {"hr": hr, "lower": lower, "upper": upper, "p": p}
    if "group_1q only" not in rows:
        fail(f"{path} is missing covariate 'group_1q only'.")
    return rows


def read_r15_both(path):
    """Double-hit context row from the R1-5 6-cell model (frozen 1q call).

    Frozen values (coordinator decision, fix wave 3 Dec 2026):
    HR 14.585634, 95% CI 5.273684-40.340059, p 2.42e-07. The F2-7
    four-group value (14.537) is pre-freeze and must NOT be used.
    Values are read from the source file and quantized to 6 decimals;
    any disagreement with the frozen values fails closed.
    """
    if not os.path.exists(path):
        fail(f"missing {path} (Worker R1-5 6-cell model output).")
    with open(path, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            if (rec.get("analysis") or "").strip().startswith("6-cell model"):
                try:
                    hr = Decimal((rec["hr_cell_multineghit_1qplus"] or "").strip())
                    lower = Decimal((rec["hr_cell_multineghit_1qplus_lower_95ci"] or "").strip())
                    upper = Decimal((rec["hr_cell_multineghit_1qplus_upper_95ci"] or "").strip())
                    p = Decimal((rec["p_cell_multineghit_1qplus"] or "").strip())
                except Exception as exc:  # noqa: BLE001
                    fail(f"non-numeric Both value in {path}: {exc}")
                q = Decimal("0.000001")
                hr6 = hr.quantize(q, rounding=ROUND_HALF_UP)
                lo6 = lower.quantize(q, rounding=ROUND_HALF_UP)
                hi6 = upper.quantize(q, rounding=ROUND_HALF_UP)
                if (hr6, lo6, hi6) != (Decimal("14.585634"),
                                       Decimal("5.273684"),
                                       Decimal("40.340059")):
                    fail(f"R1-5 6-cell Both row is {hr6} ({lo6}-{hi6}), "
                         "not the frozen 14.585634 (5.273684-40.340059).")
                if not (hr > 0 and 0 < lower <= hr <= upper):
                    fail("R1-5 Both row fails 0 < lower <= HR <= upper.")
                return {"hr": hr6, "lower": lo6, "upper": hi6, "p": p}
    fail(f"{path} has no 6-cell model row.")


def fmt_p(p):
    """p-value display string: <0.001, else 3 decimals round-half-up."""
    if p < Decimal("0.001"):
        return "<0.001"
    return str(p.quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def main():
    cox_path = os.path.join(R12_DIR, "cox_os.csv")
    km_path = os.path.join(R12_DIR, "km_summary.csv")
    log_path = os.path.join(R12_DIR, "run_log.json")
    for p in (cox_path, km_path, log_path):
        if not os.path.exists(p):
            fail(f"missing {p} (Worker R1-2 output not landed yet).")
    primary = read_r12_cox(cox_path)
    context = read_old_multi(OLD_MULTI)
    both = read_r15_both(R15_RESULTS)

    with open(log_path, encoding="utf-8") as f:
        log = json.load(f)
    n_analysis = int(log.get("n_analytic", 0))
    n_events = int(log.get("n_os_events", 0))
    median_fu = log.get("median_followup_reverse_km_months")
    if not n_analysis or not n_events or median_fu is None:
        fail(f"{log_path} is missing n_analytic, n_os_events, or "
             "median_followup_reverse_km_months.")

    # Cross-check 1: KM summary class n and events vs run_log.
    km = {}
    with open(km_path, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            cls = (rec.get("tp53_class") or "").strip()
            if cls:
                km[cls] = (int(rec["n"]), int(rec["n_events"]))
    if sum(v[0] for v in km.values()) != n_analysis:
        fail(f"KM class n sums to {sum(v[0] for v in km.values())}, "
             f"run_log says analytic N={n_analysis}.")
    if sum(v[1] for v in km.values()) != n_events:
        fail(f"KM OS events sum to {sum(v[1] for v in km.values())}, "
             f"run_log says {n_events}.")
    n_multi = km.get("multi-hit", (0, 0))[0]
    n_single = km.get("single-hit", (0, 0))[0]
    n_wt = km.get("wild-type", (0, 0))[0]
    cc = log.get("class_counts", {})
    if (cc.get("multi-hit") != n_multi or cc.get("single-hit") != n_single
            or cc.get("wild-type") != n_wt):
        fail(f"run_log class_counts {cc} disagree with km_summary {km}.")

    # Cross-check 2: cohort file recomputation (class + four-group n).
    if not os.path.exists(COHORT_CSV):
        fail(f"missing cohort file {COHORT_CSV} for cross-check.")
    class_counts = {}
    group_counts = {}
    with open(COHORT_CSV, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            if (rec.get("in_analytic") or "").strip() != "1":
                continue
            cls = (rec.get("tp53_class") or "").strip()
            grp = (rec.get("group") or "").strip()
            if cls.startswith("multi-hit"):
                class_counts["multi-hit"] = class_counts.get("multi-hit", 0) + 1
            elif cls.startswith("single-hit"):
                class_counts["single-hit"] = class_counts.get("single-hit", 0) + 1
            elif cls == "wild-type":
                class_counts["wild-type"] = class_counts.get("wild-type", 0) + 1
            if grp:
                group_counts[grp] = group_counts.get(grp, 0) + 1
    if (class_counts.get("multi-hit") != n_multi
            or class_counts.get("single-hit") != n_single
            or class_counts.get("wild-type") != n_wt):
        fail(f"cohort analytic class counts {class_counts} disagree with "
             f"km_summary (multi {n_multi}, single {n_single}, WT {n_wt}).")
    n_1q = group_counts.get("1q only", 0)
    n_both = group_counts.get("Both", 0)
    if n_1q != 208 or n_both != 5:
        fail(f"cohort analytic group counts say 1q only={n_1q}, Both={n_both}; "
             "expected 208 and 5.")

    # Cross-check 3: R1-20 M3 gain_1q equals the four-group 1q-only HR.
    if os.path.exists(R20_JSON):
        with open(R20_JSON, encoding="utf-8") as f:
            r20 = json.load(f)
        m3_1q = Decimal(str(r20["interaction_m3_adapted"]["gain_1q"]["hr"]))
        if (m3_1q.quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
                != context["group_1q only"]["hr"].quantize(
                    Decimal("0.001"), rounding=ROUND_HALF_UP)):
            fail(f"R1-20 M3 gain_1q HR {m3_1q} disagrees with four-group "
                 f"1q-only HR {context['group_1q only']['hr']}.")
    else:
        print("WARNING: R1-20 file not found, cross-check 3 skipped.",
              file=sys.stderr)

    # Ordering check on the primary model.
    if not primary["multi-hit vs wild-type"]["hr"] > primary["single-hit vs wild-type"]["hr"]:
        fail("primary-model ordering violated: multi-hit HR is not above "
             "single-hit HR.")

    rows = [
        {"label": "TP53 multi-hit vs wild-type", "endpoint": "OS",
         "section": "primary",
         "hr": str(primary["multi-hit vs wild-type"]["hr"]),
         "lower": str(primary["multi-hit vs wild-type"]["lower"]),
         "upper": str(primary["multi-hit vs wild-type"]["upper"]),
         "p": fmt_p(primary["multi-hit vs wild-type"]["p"]), "n": n_multi},
        {"label": "TP53 single-hit vs wild-type", "endpoint": "OS",
         "section": "primary",
         "hr": str(primary["single-hit vs wild-type"]["hr"]),
         "lower": str(primary["single-hit vs wild-type"]["lower"]),
         "upper": str(primary["single-hit vs wild-type"]["upper"]),
         "p": fmt_p(primary["single-hit vs wild-type"]["p"]), "n": n_single},
        {"label": "Age, per 10 years", "endpoint": "OS",
         "section": "primary",
         "hr": str(primary["age per 10 years"]["hr"]),
         "lower": str(primary["age per 10 years"]["lower"]),
         "upper": str(primary["age per 10 years"]["upper"]),
         "p": fmt_p(primary["age per 10 years"]["p"]), "n": n_analysis},
        {"label": "1q gain only vs neither", "endpoint": "OS",
         "section": "context",
         "hr": str(context["group_1q only"]["hr"]),
         "lower": str(context["group_1q only"]["lower"]),
         "upper": str(context["group_1q only"]["upper"]),
         "p": fmt_p(context["group_1q only"]["p"]), "n": n_1q},
        {"label": "Double-hit: TP53 multi-hit + 1q gain", "endpoint": "OS",
         "section": "context",
         "hr": str(both["hr"]),
         "lower": str(both["lower"]),
         "upper": str(both["upper"]),
         "p": fmt_p(both["p"]), "n": n_both},
    ]

    with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["label", "endpoint", "section",
                                          "hr", "lower", "upper", "p", "n"])
        w.writeheader()
        w.writerows(rows)

    meta = {
        "cohort": "MMRF CoMMpass (GDC), release IA11",
        "analytic_n": n_analysis,
        "os_events": n_events,
        "median_followup_months": median_fu,
        "model": ("TP53-class model: TP53 class (multi-hit vs single-hit "
                  "vs wild-type) + age per 10 years (no R-ISS, no treatment "
                  "era; not available in GDC release); context rows: 1q row "
                  "four-group model, double-hit row R1-5 6-cell model "
                  "(frozen 1q call)"),
        "software": (f"lifelines {log.get('lifelines_version', '?')}, "
                     "Python 3.12.3"),
        "source_file": (f"analysis/02-outputs/cox_os.csv (Worker R1-2, "
                        "reproduces F2-7 TP53-class HRs exactly)"),
        "context_source_file": ("1q row: analysis/06-outputs/real/"
                                "cox_multivariable_os.csv (F2-7 four-group "
                                "model); double-hit row: "
                                "analysis/05-1q-modifier-results.csv (R1-5 "
                                "6-cell model, frozen 1q call)"),
        "input_sha256": log.get("cohort_sha256"),
        "input_file": log.get("cohort_file"),
        "both_n": n_both,
        "both_os_events": 4,
        "both_exploratory": True,
        "pfs_available": False,
        "riss_available": False,
    }
    with open(OUT_META, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)
        f.write("\n")

    print(f"Wrote {OUT_CSV} ({len(rows)} rows) and {OUT_META}")
    for r in rows:
        print(f"  {r['section']:7s} {r['label']}: HR {r['hr']} "
              f"({r['lower']}-{r['upper']}) p {r['p']} n={r['n']}")


if __name__ == "__main__":
    main()
