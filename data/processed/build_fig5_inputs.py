#!/usr/bin/env python3
"""Build Figure 5 input CSVs for the TP53-class manuscript (R1-15).

Reads only real frozen inputs in this repository (read-only source)
and writes the two input CSVs for figures/fig5.py.

Sources:
  data/processed/cox_tp53class_os.csv       (F2-7, lifelines)
  data/cohort/comm_pass_cohort.csv          (F2-4)
  data/processed/fig5_validation_f2-25.csv  (F2-25, Worker 8)
  data/processed/fig5_depmap_f2-25.csv      (F2-25, Worker 9)
Fails hard (exit 2) on any missing file or any failed assertion.
No value is hand-typed: every number comes from a source file.
"""

import csv
import os
import shutil
import sys

NEW = os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))))


def fail(msg):
    print("ERROR: %s" % msg, file=sys.stderr)
    sys.exit(2)


def read_csv(path):
    if not os.path.exists(path):
        fail("missing %s" % path)
    with open(path, newline="", encoding="utf-8") as fh:
        return [r for r in csv.DictReader(fh)
                if any((v or "").strip() for v in r.values())]


def main():
    # ---- Discovery: TP53-class Cox (F2-7), age-adjusted, OS, IA11 ----
    cox = read_csv(os.path.join(
        NEW, "data", "processed", "cox_tp53class_os.csv"))
    by_cov = {r["covariate"]: r for r in cox}
    for cov in ("tp53_multi_hit", "tp53_single_hit"):
        if cov not in by_cov:
            fail("covariate %s missing from cox_tp53class_os.csv" % cov)
    mh = by_cov["tp53_multi_hit"]
    sh = by_cov["tp53_single_hit"]
    # p-values are formatted from the source p_value, not hand-typed:
    # 4 decimals below 0.01, 3 decimals otherwise.
    def fmt_p(raw):
        p = float(raw)
        return "%.4f" % p if p < 0.01 else "%.3f" % p

    mh_p = fmt_p(mh["p_value"])
    sh_p = fmt_p(sh["p_value"])
    if mh_p != "0.0024" or sh_p != "0.244":
        fail("formatted p-values changed: %s / %s" % (mh_p, sh_p))
    # Cross-check HRs against the values reported by F2-7 / F2-13 / F2-17.
    if abs(float(mh["hr"]) - 2.589) > 0.001:
        fail("multi-hit HR changed: %s" % mh["hr"])
    if abs(float(sh["hr"]) - 1.308) > 0.001:
        fail("single-hit HR changed: %s" % sh["hr"])

    # ---- Class counts and OS events, counted from the cohort file ----
    cohort = read_csv(os.path.join(NEW, "data", "cohort",
                                   "comm_pass_cohort.csv"))
    analytic = [r for r in cohort
                if (r.get("in_analytic") or "").strip() == "1"]
    if not analytic:
        fail("no rows with in_analytic == 1 in cohort file")
    n_analytic = len(analytic)
    counts = {}
    events = 0
    for r in analytic:
        cls = (r.get("tp53_class") or "").strip()
        counts[cls] = counts.get(cls, 0) + 1
        if (r.get("os_event") or "").strip() == "1":
            events += 1
    if n_analytic != 905:
        fail("analytic N is %d, expected 905" % n_analytic)
    if events != 177:
        fail("OS events are %d, expected 177" % events)
    # Class labels in the cohort file: wild-type, single-hit,
    # multi-hit (M1), multi-hit (M2). Multi-hit total is M1 + M2.
    n_mh = sum(v for k, v in counts.items()
               if k.startswith("multi-hit"))
    n_sh = counts.get("single-hit", 0)
    n_wt = counts.get("wild-type", 0)
    if n_wt != 801:
        fail("wild-type n is %d, expected 801" % n_wt)
    if n_mh != 27:
        fail("multi-hit n is %d, expected 27" % n_mh)
    if n_sh != 77:
        fail("single-hit n is %d, expected 77" % n_sh)

    # ---- Validation + context rows: copied from the F2-25 CSV ----
    val_old = read_csv(os.path.join(NEW, "data", "processed",
                                    "fig5_validation_f2-25.csv"))
    if len(val_old) != 8:
        fail("fig5_validation.csv has %d rows, expected 8" % len(val_old))

    # ---- DepMap panel: copied verbatim, asserted ----
    dep_src = os.path.join(NEW, "data", "processed", "fig5_depmap_f2-25.csv")
    dep_rows = read_csv(dep_src)
    if len(dep_rows) != 11:
        fail("fig5_depmap.csv has %d rows, expected 11" % len(dep_rows))
    mdm2 = [r for r in dep_rows if r["gene"].strip() == "MDM2"]
    if len(mdm2) != 1 or abs(float(mdm2[0]["median_chronos"]) + 0.34) > 0.01:
        fail("MDM2 row in fig5_depmap.csv is not as expected")

    # ---- Write the new validation CSV (discovery block first) ----
    fields = ["block", "cohort", "endpoint", "exposure", "model",
              "n_cohort", "n_exposed", "events", "hr", "ci_lo", "ci_hi",
              "p", "kind", "note"]
    rows = [
        {"block": "discovery", "cohort": "CoMMpass IA11",
         "endpoint": "OS",
         "exposure": "TP53 multi-hit vs wild-type",
         "model": "multivariable (age)",
         "n_cohort": "905", "n_exposed": str(n_mh), "events": "177",
         "hr": mh["hr"], "ci_lo": mh["hr_lower_95ci"],
         "ci_hi": mh["hr_upper_95ci"], "p": mh_p,
         "kind": "cohort", "note": "primary TP53-class result"},
        {"block": "discovery", "cohort": "CoMMpass IA11",
         "endpoint": "OS",
         "exposure": "TP53 single-hit vs wild-type",
         "model": "multivariable (age)",
         "n_cohort": "905", "n_exposed": str(n_sh), "events": "177",
         "hr": sh["hr"], "ci_lo": sh["hr_lower_95ci"],
         "ci_hi": sh["hr_upper_95ci"], "p": sh_p,
         "kind": "cohort", "note": "primary TP53-class result"},
    ]
    for r in val_old:
        block = ("validation" if r["cohort"].strip() == "GSE136337"
                 else "context")
        rows.append({
            "block": block, "cohort": r["cohort"], "endpoint": r["endpoint"],
            "exposure": r["exposure"], "model": r["model"],
            "n_cohort": r["n_cohort"], "n_exposed": r["n_exposed"],
            "events": r["events"], "hr": r["hr"], "ci_lo": r["ci_lo"],
            "ci_hi": r["ci_hi"], "p": r["p"], "kind": r["kind"],
            "note": r["note"],
        })

    out_val = os.path.join(NEW, "data", "processed", "fig5_validation.csv")
    os.makedirs(os.path.dirname(out_val), exist_ok=True)
    with open(out_val, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    out_dep = os.path.join(NEW, "data", "processed", "fig5_depmap.csv")
    shutil.copyfile(dep_src, out_dep)

    print("Wrote %s (%d rows: 2 discovery, 7 validation, 1 context)"
          % (out_val, len(rows)))
    print("Wrote %s (%d rows, verbatim copy of F2-25 DepMap CSV)"
          % (out_dep, len(dep_rows)))
    print("Cross-checks passed: analytic N 905, OS events 177, "
          "multi-hit n 27, single-hit n 77, multi-hit HR %.3f, "
          "single-hit HR %.3f" % (float(mh["hr"]), float(sh["hr"])))


if __name__ == "__main__":
    main()
