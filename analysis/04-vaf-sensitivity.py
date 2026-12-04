#!/usr/bin/env python3
"""Sensitivitas ambang VAF untuk klasifikasi TP53 (proyek pengganti R1-4).

S1: klasifikasi ulang dengan ambang VAF 0,10 (primer 0,05), lalu Cox 3-level
(multi-hit vs single-hit vs wild-type, OS, adjust usia per 10 tahun) pada
kelas S1. S2: flag VAF kumulatif >= 0,50, hanya deskriptif, tidak mengubah kelas.

Logika klasifikasi dipakai ulang tanpa perubahan dari skrip beku Pekerja 4
(source: analysis/04-tp53-classify.py, definisi v1.0). Model Cox meniru
persis model 3-level Pekerja F2-7 (analysis/18-survival-real.py):
kovariat tp53_single_hit, tp53_multi_hit, age_per_10y; lifelines 0.30.0.

Sumber (baca saja, tidak ditulis; semua repo-lokal):
  data/processed/tp53_classify_input.csv
  data/processed/tp53_classification.csv
  data/cohort/comm_pass_cohort.csv

Keluaran (root repo ini):
  data/processed/s1_tp53_classification.csv
  data/processed/s1_cox_results.csv
  data/processed/s1_class_transition.csv

Stdlib + lifelines + pandas. Tanpa em dash di output.
"""

import csv
import importlib.util
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLASSIFY_PY = os.path.join(ROOT, "analysis", "tp53-classify-frozen.py")
INPUT_CSV = os.path.join(ROOT, "data", "processed", "tp53_classify_input.csv")
CLASS_CSV = os.path.join(ROOT, "data", "processed", "tp53_classification.csv")
COHORT_CSV = os.path.join(ROOT, "data", "cohort", "comm_pass_cohort.csv")
OUT_DIR = os.path.join(ROOT, "data", "processed")


def load_classifier():
    spec = importlib.util.spec_from_file_location("tp53_classify", CLASSIFY_PY)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def wilson_ci(k, n, z=1.96):
    if n == 0:
        return (None, None)
    p = k / n
    denom = 1 + z * z / n
    centre = p + z * z / (2 * n)
    margin = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((centre - margin) / denom, (centre + margin) / denom)


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def main():
    mod = load_classifier()
    rows = mod.read_input(INPUT_CSV)
    print("input: %d pasien" % len(rows))

    # Klasifikasi primer (0,05) dan S1 (0,10) dengan fungsi beku yang sama.
    res_primary, _ = mod.classify_rows(rows, 0.05)
    res_s1, _ = mod.classify_rows(rows, 0.10)

    # Verifikasi primer cocok dengan berkas F2-5 (tp53_classification.csv).
    saved = {r["patient_id"]: r for r in read_csv(CLASS_CSV)}
    mismatch = sum(
        1 for r in res_primary
        if saved.get(r["patient_id"], {}).get("tp53_class") != r["tp53_class"])
    print("ketidakcocokan primer vs berkas F2-5: %d" % mismatch)
    assert mismatch == 0, "klasifikasi primer tidak cocok dengan berkas F2-5"

    # Gabung primer + S1 per pasien.
    s1_by_id = {r["patient_id"]: r for r in res_s1}
    cohort = {r["patient_id"]: r for r in read_csv(COHORT_CSV)}

    s1_rows = []
    transitions = []
    for r in res_primary:
        pid = r["patient_id"]
        s1 = s1_by_id[pid]
        c = cohort.get(pid, {})
        changed = r["tp53_class"] != s1["tp53_class"]
        s1_rows.append({
            "patient_id": pid,
            "tp53_class_primary_vaf0.05": r["tp53_class"],
            "tp53_route_primary": r["tp53_route"],
            "tp53_class_s1_vaf0.10": s1["tp53_class"],
            "tp53_route_s1": s1["tp53_route"],
            "changed_class": 1 if changed else 0,
            "del17p": r["del17p"],
            "tp53_cn": r["tp53_cn"],
            "tp53_vaf_sum": r["tp53_vaf_sum"],
            "s2_flag_cumvaf_ge_0.50": 1 if (
                r["tp53_vaf_sum"] not in ("", None)
                and float(r["tp53_vaf_sum"]) >= 0.50) else 0,
            "in_analytic": c.get("in_analytic", ""),
            "os_months": c.get("os_months", ""),
            "os_event": c.get("os_event", ""),
            "age_years": c.get("age_years", ""),
        })
        if changed:
            transitions.append({
                "patient_id": pid,
                "primary_class": r["tp53_class"],
                "s1_class": s1["tp53_class"],
                "primary_route": r["tp53_route"],
                "s1_route": s1["tp53_route"],
                "in_analytic": c.get("in_analytic", ""),
            })

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, "s1_tp53_classification.csv"),
              "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(s1_rows[0].keys()))
        writer.writeheader()
        writer.writerows(s1_rows)
    with open(os.path.join(OUT_DIR, "s1_class_transition.csv"),
              "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["patient_id", "primary_class", "s1_class",
                                "primary_route", "s1_route", "in_analytic"])
        writer.writeheader()
        writer.writerows(transitions)
    print("pasien pindah kelas S1: %d" % len(transitions))
    for t in transitions:
        print("  %s: %s -> %s (analitik=%s)" % (
            t["patient_id"], t["primary_class"], t["s1_class"],
            t["in_analytic"]))

    # Hitungan kelas S1 (total dan analitik).
    for label, subset in (("total n=995", s1_rows),
                          ("analitik", [r for r in s1_rows
                                        if r["in_analytic"] == "1"])):
        counts = {}
        for r in subset:
            counts[r["tp53_class_s1_vaf0.10"]] = counts.get(
                r["tp53_class_s1_vaf0.10"], 0) + 1
        print("%s S1: %s" % (label, counts))

    # S2 flag: verifikasi terhadap laporan F2-5 (27 pasien).
    s2 = [r for r in s1_rows if r["s2_flag_cumvaf_ge_0.50"] == 1]
    s2_by_class = {}
    for r in s2:
        s2_by_class[r["tp53_class_primary_vaf0.05"]] = s2_by_class.get(
            r["tp53_class_primary_vaf0.05"], 0) + 1
    print("S2 flag VAF kumulatif >= 0,50: %d pasien, per kelas primer %s"
          % (len(s2), s2_by_class))

    # Cox 3-level pada kelas S1, N analitik (in_analytic == 1).
    import pandas as pd
    from lifelines import CoxPHFitter, KaplanMeierFitter
    from lifelines.statistics import multivariate_logrank_test, logrank_test
    from lifelines.statistics import proportional_hazard_test

    df = pd.DataFrame(s1_rows)
    df = df[df["in_analytic"] == "1"].copy()
    df["os_months"] = pd.to_numeric(df["os_months"])
    df["os_event"] = pd.to_numeric(df["os_event"])
    df["age_years"] = pd.to_numeric(df["age_years"])
    df["age_per_10y"] = df["age_years"] / 10.0
    df["tp53_single_hit"] = (
        df["tp53_class_s1_vaf0.10"] == "single-hit").astype(int)
    df["tp53_multi_hit"] = (
        df["tp53_class_s1_vaf0.10"] == "multi-hit").astype(int)
    print("N analitik Cox S1: %d, event OS: %d"
          % (len(df), int(df["os_event"].sum())))

    # KM per kelas S1 + median OS.
    km_rows = []
    for cls in ("wild-type", "single-hit", "multi-hit"):
        sub = df[df["tp53_class_s1_vaf0.10"] == cls]
        kmf = KaplanMeierFitter()
        kmf.fit(sub["os_months"], sub["os_event"], label=cls)
        med = kmf.median_survival_time_
        try:
            ci = kmf.confidence_interval_
            lo = float(ci.iloc[:, 0].min())
            hi = float(ci.iloc[:, 1].max())
        except Exception:
            lo, hi = None, None
        km_rows.append({
            "class_s1": cls, "n": len(sub),
            "events": int(sub["os_event"].sum()),
            "median_os_months": med,
        })
        print("KM S1 %s: n=%d event=%d median=%s"
              % (cls, len(sub), int(sub["os_event"].sum()), med))

    lr = multivariate_logrank_test(
        df["os_months"], df["tp53_class_s1_vaf0.10"], df["os_event"])
    print("log-rank global S1: chi2=%.2f p=%.3g"
          % (lr.test_statistic, lr.p_value))

    cox_rows = []
    for label, cols in (("multivariable", ["tp53_single_hit",
                                           "tp53_multi_hit", "age_per_10y"]),
                        ("univariable", ["tp53_single_hit",
                                         "tp53_multi_hit"])):
        cph = CoxPHFitter()
        cph.fit(df[["os_months", "os_event"] + cols],
                duration_col="os_months", event_col="os_event")
        summ = cph.summary
        for cov in cols:
            row = summ.loc[cov]
            cox_rows.append({
                "model": label,
                "covariate": cov,
                "coef_log_hr": round(float(row["coef"]), 4),
                "hr": round(float(row["exp(coef)"]), 3),
                "hr_lower_95ci": round(float(row["exp(coef) lower 95%"]), 3),
                "hr_upper_95ci": round(float(row["exp(coef) upper 95%"]), 3),
                "se_coef": round(float(row["se(coef)"]), 4),
                "z": round(float(row["z"]), 3),
                "p_value": float(row["p"]),
            })
            print("%s %s: HR %.3f (%.3f-%.3f) p=%.3g" % (
                label, cov, float(row["exp(coef)"]),
                float(row["exp(coef) lower 95%"]),
                float(row["exp(coef) upper 95%"]), float(row["p"])))
        if label == "multivariable":
            ph = proportional_hazard_test(
                cph, df[["os_months", "os_event"] + cols], time_transform="rank")
            for cov in cols:
                print("PH %s: p=%.3f" % (cov, float(ph.summary.loc[cov, "p"])))
            with open(os.path.join(OUT_DIR, "s1_ph_test.csv"),
                      "w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=["covariate", "test_statistic", "p_value"])
                writer.writeheader()
                for cov in cols:
                    writer.writerow({
                        "covariate": cov,
                        "test_statistic": round(
                            float(ph.summary.loc[cov, "test_statistic"]), 4),
                        "p_value": float(ph.summary.loc[cov, "p"]),
                    })

    with open(os.path.join(OUT_DIR, "s1_cox_results.csv"),
              "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(cox_rows[0].keys()))
        writer.writeheader()
        writer.writerows(cox_rows)
    with open(os.path.join(OUT_DIR, "s1_km_summary.csv"),
              "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(km_rows[0].keys()))
        writer.writeheader()
        writer.writerows(km_rows)

    # Ringkasan JSON untuk laporan.
    summary = {
        "cohort": "GDC MMRF-COMMPASS IA11",
        "n_total": len(s1_rows),
        "n_analytic": len(df),
        "os_events_analytic": int(df["os_event"].sum()),
        "logrank_global_chi2": round(float(lr.test_statistic), 2),
        "logrank_global_p": float(lr.p_value),
        "n_changed_class_s1": len(transitions),
        "n_s2_flag": len(s2),
        "s2_by_primary_class": s2_by_class,
        "cox": cox_rows,
        "km": km_rows,
    }
    with open(os.path.join(OUT_DIR, "s1_summary.json"),
              "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
