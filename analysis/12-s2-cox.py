#!/usr/bin/env python3
"""Cox OS dengan flag S2 (proyek pengganti, residu pasca-gelombang).

S2: flag VAF kumulatif >= 0,50 (tp53_vaf_sum >= 0,50), hanya deskriptif
di definisi beku v1.0 (11-definitions-freeze.md): TIDAK PERNAH mengubah
kelas primer. Selama ini hanya hitungan flag-nya yang ada (laporan
R1-4, analysis/04-vaf-sensitivity.md seksi 5); Cox pada flag S2 belum
pernah jalan. Skrip ini menjalankan Cox itu.

Definisi S2 dan pipeline VAF dipakai dari berkas beku:
  analysis/04-vaf-sensitivity.py (kolom s2_flag_cumvaf_ge_0.50 di
  data/processed/s1_tp53_classification.csv, output R1-4).

Model: sama bentuknya dengan primer (F2-7 / R1-2): Cox OS = paparan
+ usia per 10 tahun. Paparan di sini adalah flag S2 biner (S2-positif
vs S2-negatif), BUKAN kelas 3 level; flag S2 bukan definisi kelas baru
dan tidak menggantikan kelas primer multi-hit / single-hit /
wild-type. Univariabel juga dilaporkan, meniru struktur laporan S1.

Sumber (baca saja, tidak ditulis):
  data/processed/s1_tp53_classification.csv (output beku R1-4)

Keluaran BARU (tidak menimpa apa pun):
  data/processed/s2_cox_results.csv
  data/processed/s2_km_summary.csv
  data/processed/s2_ph_test.csv
  data/processed/s2_summary.json
  analysis/08-outputs/s2-cox.md (ditulis terpisah dari angka JSON ini)

Stdlib + lifelines + pandas. Tanpa em dash di output.
"""

import csv
import json
import os
import sys

NEW = os.path.expanduser("~/workspace/myeloma-tp53-class-manuscript")
INPUT_CSV = os.path.join(NEW, "data", "processed",
                         "s1_tp53_classification.csv")
OUT_DIR = os.path.join(NEW, "data", "processed")


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def main():
    rows = read_csv(INPUT_CSV)
    print("input: %d pasien" % len(rows))

    # Verifikasi flag S2 terhadap laporan R1-4 seksi 5: total 27
    # (multi-hit 24, single-hit 2, unknown 1). Fail-closed bila beda.
    s2 = [r for r in rows if r["s2_flag_cumvaf_ge_0.50"] == "1"]
    by_class = {}
    for r in s2:
        by_class[r["tp53_class_primary_vaf0.05"]] = by_class.get(
            r["tp53_class_primary_vaf0.05"], 0) + 1
    print("S2 flag total: %d, per kelas primer %s" % (len(s2), by_class))
    assert len(s2) == 27, "S2 flag total bukan 27"
    assert by_class.get("multi-hit", 0) == 24, "S2 multi-hit bukan 24"
    assert by_class.get("single-hit", 0) == 2, "S2 single-hit bukan 2"
    assert by_class.get("unknown", 0) == 1, "S2 unknown bukan 1"

    # Verifikasi ulang flag dari tp53_vaf_sum (flag = 1 bila vaf_sum
    # tidak kosong dan >= 0,50, persis rumus 04-vaf-sensitivity.py).
    recomputed = 0
    mismatch = 0
    for r in rows:
        v = r["tp53_vaf_sum"]
        flag = 1 if (v not in ("", None) and float(v) >= 0.50) else 0
        if flag == 1:
            recomputed += 1
        if flag != int(r["s2_flag_cumvaf_ge_0.50"]):
            mismatch += 1
    print("S2 flag hitung ulang dari tp53_vaf_sum: %d, ketidakcocokan: %d"
          % (recomputed, mismatch))
    assert recomputed == 27 and mismatch == 0, "flag S2 tidak cocok"

    # Set analitik (in_analytic == 1): N 905, event OS 177 (beku).
    an = [r for r in rows if r["in_analytic"] == "1"]
    events = sum(int(r["os_event"]) for r in an)
    print("N analitik: %d, event OS: %d" % (len(an), events))
    assert len(an) == 905, "N analitik bukan 905"
    assert events == 177, "event OS analitik bukan 177"
    s2_an = [r for r in an if r["s2_flag_cumvaf_ge_0.50"] == "1"]
    print("S2 flag analitik: %d (multi-hit %d, single-hit %d)"
          % (len(s2_an),
             sum(1 for r in s2_an
                 if r["tp53_class_primary_vaf0.05"] == "multi-hit"),
             sum(1 for r in s2_an
                 if r["tp53_class_primary_vaf0.05"] == "single-hit")))
    assert len(s2_an) == 26, "S2 flag analitik bukan 26"

    import pandas as pd
    from lifelines import CoxPHFitter, KaplanMeierFitter
    from lifelines.statistics import logrank_test
    from lifelines.statistics import proportional_hazard_test

    df = pd.DataFrame(an)
    df["os_months"] = pd.to_numeric(df["os_months"])
    df["os_event"] = pd.to_numeric(df["os_event"])
    df["age_years"] = pd.to_numeric(df["age_years"])
    df["age_per_10y"] = df["age_years"] / 10.0
    df["s2_flag"] = pd.to_numeric(df["s2_flag_cumvaf_ge_0.50"])
    assert df["age_years"].notna().all(), "usia tidak lengkap"
    assert df["os_months"].notna().all(), "os_months tidak lengkap"

    # KM per grup S2 + median OS + log-rank.
    km_rows = []
    for flag, label in ((1, "S2-positif"), (0, "S2-negatif")):
        sub = df[df["s2_flag"] == flag]
        kmf = KaplanMeierFitter()
        kmf.fit(sub["os_months"], sub["os_event"], label=label)
        med = kmf.median_survival_time_
        km_rows.append({
            "group_s2": label,
            "n": len(sub),
            "events": int(sub["os_event"].sum()),
            "median_os_months": (None if med == float("inf") else med),
        })
        print("KM %s: n=%d event=%d median=%s"
              % (label, len(sub), int(sub["os_event"].sum()), med))
    lr = logrank_test(df[df["s2_flag"] == 1]["os_months"],
                      df[df["s2_flag"] == 0]["os_months"],
                      df[df["s2_flag"] == 1]["os_event"],
                      df[df["s2_flag"] == 0]["os_event"])
    print("log-rank S2+ vs S2-: chi2=%.2f p=%.3g"
          % (lr.test_statistic, lr.p_value))

    # Cox: multivariabel (flag S2 + usia/10 th) dan univariabel.
    cox_rows = []
    for label, cols in (("multivariable", ["s2_flag", "age_per_10y"]),
                        ("univariable", ["s2_flag"])):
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
                cph, df[["os_months", "os_event"] + cols],
                time_transform="rank")
            for cov in cols:
                print("PH %s: p=%.3f" % (cov, float(ph.summary.loc[cov, "p"])))
            with open(os.path.join(OUT_DIR, "s2_ph_test.csv"),
                      "w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=["covariate", "test_statistic",
                                        "p_value"])
                writer.writeheader()
                for cov in cols:
                    writer.writerow({
                        "covariate": cov,
                        "test_statistic": round(
                            float(ph.summary.loc[cov, "test_statistic"]), 4),
                        "p_value": float(ph.summary.loc[cov, "p"]),
                    })

    with open(os.path.join(OUT_DIR, "s2_cox_results.csv"),
              "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(cox_rows[0].keys()))
        writer.writeheader()
        writer.writerows(cox_rows)
    with open(os.path.join(OUT_DIR, "s2_km_summary.csv"),
              "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(km_rows[0].keys()))
        writer.writeheader()
        writer.writerows(km_rows)

    summary = {
        "cohort": "GDC MMRF-COMMPASS IA11",
        "definition": "S2 = flag VAF kumulatif (tp53_vaf_sum) >= 0.50; "
                      "deskriptif, tidak mengubah kelas primer",
        "n_total": len(rows),
        "n_analytic": len(an),
        "os_events_analytic": events,
        "n_s2_flag_total": len(s2),
        "s2_by_primary_class_total": by_class,
        "n_s2_flag_analytic": len(s2_an),
        "n_s2_negative_analytic": len(an) - len(s2_an),
        "os_events_s2_positive_analytic": int(
            sum(int(r["os_event"]) for r in s2_an)),
        "os_events_s2_negative_analytic": int(
            sum(int(r["os_event"]) for r in an
                if r["s2_flag_cumvaf_ge_0.50"] == "0")),
        "logrank_chi2": round(float(lr.test_statistic), 2),
        "logrank_p": float(lr.p_value),
        "cox": cox_rows,
        "km": km_rows,
    }
    with open(os.path.join(OUT_DIR, "s2_summary.json"),
              "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
