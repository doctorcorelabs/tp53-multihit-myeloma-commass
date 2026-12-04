#!/usr/bin/env python3
"""R1-2: Survival primer 3-level kelas TP53, proyek pengganti.

Kohort: GDC MMRF-COMMPASS (rilis IA11, BUKAN IA22), N analitik 905.
Paparan: kelas TP53 3 level (multi-hit, single-hit, wild-type).
Outcome: OS saja. PFS TIDAK ADA (pfs_months/pfs_event kosong 0/995),
jadi PFS tidak dihitung di skrip ini.

Model primer (AMENDED): Cox OS = kelas TP53 3 level + usia per 10 tahun
saja, TANPA R-ISS. Alasan amandemen: R-ISS, ISS, dan era terapi kosong
0/995 di ekstrak klinis GDC, sehingga model beku (R-ISS-adjusted) tidak
dapat dijalankan. Amandemen ini dicatat di sini dan di laporan, bukan
disamarkan sebagai model beku.

Fail-closed: exit 2 bila berkas kohort hilang, N analitik bukan 905,
atau hitungan kelas bukan 27/77/801.

Jalankan dengan venv lifelines 0.30.0:
  .venv/bin/python analysis/02-survival-primary.py
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test, proportional_hazard_test

ROOT = Path(__file__).resolve().parents[1]
LOCAL_COHORT = ROOT / "data" / "cohort" / "comm_pass_cohort.csv"
OUT_DIR = ROOT / "analysis" / "02-outputs"

EXPECTED_N = 905
EXPECTED_EVENTS = 177
EXPECTED_CLASSES = {"multi-hit": 27, "single-hit": 77, "wild-type": 801}

# Nilai acuan dari F2-7 (model yang sama, lifelines 0.30.0). Skrip gagal
# bila reproduksi menyimpang lebih dari toleransi ini.
REF = {
    "multi-hit": {"hr": 2.589, "lo": 1.400, "hi": 4.786, "p": 0.0024},
    "single-hit": {"hr": 1.308, "p": 0.244},
}
TOL_HR = 0.01
TOL_P_REL = 0.05


def fail(msg):
    print(f"FAIL-CLOSED: {msg}", file=sys.stderr)
    sys.exit(2)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def median_ci(kmf):
    """Interval Brookmeyer-Crowley untuk median dari pita CI kurva KM."""
    ci = kmf.confidence_interval_
    surv = kmf.survival_function_.iloc[:, 0]
    lo_col = ci.columns[0]
    hi_col = ci.columns[1]
    med = kmf.median_survival_time_
    if not np.isfinite(med):
        return float("nan"), float("nan"), float("nan")
    below_hi = ci[hi_col] <= 0.5
    below_lo = ci[lo_col] <= 0.5
    lo = float(ci.index[below_hi][0]) if below_hi.any() else float("nan")
    hi = float(ci.index[below_lo][0]) if below_lo.any() else float("nan")
    return float(med), lo, hi


def surv_at(kmf, t):
    """S(t) beserta CI pada waktu t (langkah terakhir sebelum/sama dengan t)."""
    sf = kmf.survival_function_.iloc[:, 0]
    ci = kmf.confidence_interval_
    idx = sf.index[sf.index <= t]
    if len(idx) == 0:
        return float("nan"), float("nan"), float("nan")
    i = idx[-1]
    return float(sf.loc[i]), float(ci.iloc[:, 0].loc[i]), float(ci.iloc[:, 1].loc[i])


def main():
    cohort_path = LOCAL_COHORT
    if not cohort_path.exists():
        fail(f"berkas kohort tidak ditemukan: {LOCAL_COHORT}")

    cohort_sha = sha256(cohort_path)
    df = pd.read_csv(cohort_path)

    # PFS tidak ada: verifikasi eksplisit, jangan hitung PFS.
    n_pfs = int(df["pfs_months"].notna().sum())
    n_riss = int(df["riss"].notna().sum())
    n_iss = int(df["iss"].notna().sum())
    if n_pfs != 0:
        fail(f"asumsi PFS kosong dilanggar: {n_pfs} baris punya pfs_months")
    if n_riss != 0 or n_iss != 0:
        fail(f"asumsi R-ISS/ISS kosong dilanggar: riss={n_riss}, iss={n_iss}")

    a = df[df["in_analytic"] == 1].copy()
    if len(a) != EXPECTED_N:
        fail(f"N analitik {len(a)}, diharapkan {EXPECTED_N}")
    n_events = int(a["os_event"].sum())
    if n_events != EXPECTED_EVENTS:
        fail(f"event OS {n_events}, diharapkan {EXPECTED_EVENTS}")
    if a["os_months"].isna().any() or a["age_years"].isna().any():
        fail("os_months atau age_years hilang pada kohort analitik")

    # Pemetaan kelas TP53 3 level.
    mapping = {
        "multi-hit (M1)": "multi-hit",
        "multi-hit (M2)": "multi-hit",
        "multi-hit (M3)": "multi-hit",
        "single-hit": "single-hit",
        "wild-type": "wild-type",
    }
    a["tp53_3level"] = a["tp53_class"].map(mapping)
    if a["tp53_3level"].isna().any():
        fail("tp53_class tak terpetakan pada kohort analitik")
    counts = a["tp53_3level"].value_counts().to_dict()
    for k, v in EXPECTED_CLASSES.items():
        if counts.get(k, 0) != v:
            fail(f"kelas {k}: {counts.get(k, 0)}, diharapkan {v}")

    classes = ["multi-hit", "single-hit", "wild-type"]
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # --- Kaplan-Meier per kelas ---
    km_rows = []
    km_curves = {}
    for cls in classes:
        sub = a[a["tp53_3level"] == cls]
        kmf = KaplanMeierFitter()
        kmf.fit(sub["os_months"], sub["os_event"], label=cls)
        km_curves[cls] = kmf
        med, med_lo, med_hi = median_ci(kmf)
        s12, s12_lo, s12_hi = surv_at(kmf, 12)
        s24, s24_lo, s24_hi = surv_at(kmf, 24)
        km_rows.append({
            "tp53_class": cls,
            "n": len(sub),
            "n_events": int(sub["os_event"].sum()),
            "median_os_months": med,
            "median_os_lo": med_lo,
            "median_os_hi": med_hi,
            "s12": s12, "s12_lo": s12_lo, "s12_hi": s12_hi,
            "s24": s24, "s24_lo": s24_lo, "s24_hi": s24_hi,
        })
    km_summary = pd.DataFrame(km_rows)
    km_summary.to_csv(OUT_DIR / "km_summary.csv", index=False)

    # Kurva KM pada grid waktu gabungan.
    grid = np.unique(np.concatenate([k.event_table.index.values for k in km_curves.values()]))
    grid = np.sort(grid)
    curve_df = pd.DataFrame({"time_months": grid})
    for cls in classes:
        curve_df[f"s_{cls}"] = km_curves[cls].survival_function_.reindex(grid, method="ffill").iloc[:, 0].values
        curve_df[f"s_{cls}_lo"] = km_curves[cls].confidence_interval_.reindex(grid, method="ffill").iloc[:, 0].values
        curve_df[f"s_{cls}_hi"] = km_curves[cls].confidence_interval_.reindex(grid, method="ffill").iloc[:, 1].values
    curve_df.to_csv(OUT_DIR / "km_os.csv", index=False)

    # --- Log-rank global dan pairwise (Bonferroni, 3 bandingan) ---
    lr_global = multivariate_logrank_test(
        a["os_months"], a["tp53_3level"], a["os_event"])
    lr_rows = [{
        "comparison": "global (multi-hit vs single-hit vs wild-type)",
        "test_statistic": float(lr_global.test_statistic),
        "df": int(lr_global._df) if hasattr(lr_global, "_df") else 2,
        "p_raw": float(lr_global.p_value),
        "p_bonferroni": float(lr_global.p_value),
    }]
    pairs = [("multi-hit", "wild-type"), ("single-hit", "wild-type"),
             ("multi-hit", "single-hit")]
    for g1, g2 in pairs:
        s1 = a[a["tp53_3level"] == g1]
        s2 = a[a["tp53_3level"] == g2]
        r = logrank_test(s1["os_months"], s2["os_months"],
                         s1["os_event"], s2["os_event"])
        p_raw = float(r.p_value)
        lr_rows.append({
            "comparison": f"{g1} vs {g2}",
            "test_statistic": float(r.test_statistic),
            "df": 1,
            "p_raw": p_raw,
            "p_bonferroni": min(p_raw * 3, 1.0),
        })
    lr_df = pd.DataFrame(lr_rows)
    lr_df.to_csv(OUT_DIR / "logrank.csv", index=False)

    # --- Cox primer AMENDED: kelas 3 level + usia per 10 tahun saja ---
    cox_df = pd.DataFrame({
        "os_months": a["os_months"].values,
        "os_event": a["os_event"].values,
        "multi_hit": (a["tp53_3level"] == "multi-hit").astype(int).values,
        "single_hit": (a["tp53_3level"] == "single-hit").astype(int).values,
        "age_10y": (a["age_years"] / 10.0).values,
    })
    cph = CoxPHFitter()
    cph.fit(cox_df, duration_col="os_months", event_col="os_event")
    summ = cph.summary
    cox_rows = []
    for var, label in [("multi_hit", "multi-hit vs wild-type"),
                       ("single_hit", "single-hit vs wild-type"),
                       ("age_10y", "age per 10 years")]:
        row = summ.loc[var]
        cox_rows.append({
            "covariate": label,
            "coef": float(row["coef"]),
            "hr": float(row["exp(coef)"]),
            "hr_lo_95": float(row["exp(coef) lower 95%"]),
            "hr_hi_95": float(row["exp(coef) upper 95%"]),
            "se": float(row["se(coef)"]),
            "z": float(row["z"]),
            "p": float(row["p"]),
        })
    cox_out = pd.DataFrame(cox_rows)
    cox_out.to_csv(OUT_DIR / "cox_os.csv", index=False)

    # --- Uji PH Schoenfeld (rank time transform) ---
    ph = proportional_hazard_test(cph, cox_df, time_transform="rank")
    ph_sum = ph.summary  # DataFrame, indeks = kovariat, kolom test_statistic, p
    ph_rows = []
    for var in ["multi_hit", "single_hit", "age_10y"]:
        ph_rows.append({
            "covariate": var,
            "test_statistic": float(ph_sum.loc[var, "test_statistic"]),
            "p": float(ph_sum.loc[var, "p"]),
        })
    ph_df = pd.DataFrame(ph_rows)
    ph_df.to_csv(OUT_DIR / "ph_test.csv", index=False)

    # --- Reproduksi nilai acuan F2-7 ---
    repro = {}
    for var, ref in [("multi_hit", REF["multi-hit"]), ("single_hit", REF["single-hit"])]:
        got = cox_out[cox_out["covariate"].str.startswith(var.split("_")[0])].iloc[0]
        hr_ok = abs(float(got["hr"]) - ref["hr"]) <= TOL_HR
        p_ok = abs(float(got["p"]) - ref["p"]) <= max(TOL_P_REL * ref["p"], 0.002)
        repro[var] = {"hr_got": float(got["hr"]), "hr_ref": ref["hr"],
                      "p_got": float(got["p"]), "p_ref": ref["p"],
                      "hr_ok": bool(hr_ok), "p_ok": bool(p_ok)}
        if not (hr_ok and p_ok):
            fail(f"reproduksi gagal untuk {var}: {repro[var]}")

    # Median follow-up reverse KM (seluruh kohort analitik).
    kmf_fu = KaplanMeierFitter()
    kmf_fu.fit(a["os_months"], 1 - a["os_event"], label="reverse KM")
    med_fu = float(kmf_fu.median_survival_time_)

    run_log = {
        "cohort_file": str(cohort_path),
        "cohort_sha256": cohort_sha,
        "cohort_release": "GDC MMRF-COMMPASS IA11 (BUKAN IA22)",
        "n_analytic": int(len(a)),
        "n_os_events": n_events,
        "class_counts": {k: int(counts[k]) for k in classes},
        "pfs_available": 0,
        "riss_available": 0,
        "iss_available": 0,
        "model": "Cox OS AMENDED: tp53_3level + age per 10 years (TANPA R-ISS)",
        "model_amendment_reason": "R-ISS, ISS, era terapi kosong 0/995 di GDC",
        "median_followup_reverse_km_months": med_fu,
        "logrank_global_p": float(lr_global.p_value),
        "events_per_parameter": n_events / 3,
        "reproduction_vs_f2_7": repro,
        "lifelines_version": "0.30.0",
    }
    (OUT_DIR / "run_log.json").write_text(json.dumps(run_log, indent=2) + "\n")

    print(f"OK: N={len(a)}, events={n_events}, classes={counts}")
    print(cox_out.to_string(index=False))
    print(f"Log-rank global p={float(lr_global.p_value):.3e}")
    print(f"Median follow-up (reverse KM): {med_fu:.1f} bulan")


if __name__ == "__main__":
    main()
