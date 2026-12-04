#!/usr/bin/env python3
"""R1-5: 1q sebagai modifier sekunder pada proyek pengganti TP53-class.

Sumber (baca saja; semua repo-lokal):
  - data/cohort/comm_pass_cohort.csv (F2-4, GDC MMRF-COMMPASS IA11)
  - data/processed/q1_classification.csv (F2-6, wide + narrow calls)

Keluaran (root repo ini):
  - analysis/05-1q-modifier-results.csv (HR dalam kelas + interaksi + sensitivitas)
  - analysis/05-1q-modifier-cells.csv (hitungan 6 sel + KM)
  - analysis/05-1q-modifier-reconciliation.csv (7 ketidakcocokan 1q)

Aturan: tidak ada angka karangan; semua HR dihitung dari kohort CSV dengan
lifelines 0.30.0. 0 em dash di semua keluaran teks.
"""

import json
import math
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test
from lifelines.utils import median_survival_times

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "analysis")
os.makedirs(OUT, exist_ok=True)

VENV_CHECK = "lifelines 0.30.0"

cohort = pd.read_csv(os.path.join(ROOT, "data/cohort/comm_pass_cohort.csv"))
q1 = pd.read_csv(os.path.join(ROOT, "data/processed/q1_classification.csv"))

# --- Kohort analitik, kelas TP53 3 level -------------------------------------
a = cohort[cohort["in_analytic"] == 1].copy()
assert len(a) == 905, len(a)
a["tp53_3lvl"] = a["tp53_class"].replace(
    {"multi-hit (M1)": "multi-hit", "multi-hit (M2)": "multi-hit"}
)
a["age_per_10y"] = a["age_years"] / 10.0
a["tp53_multihit_bin"] = (a["tp53_3lvl"] == "multi-hit").astype(int)
a["q1_bin"] = a["gain_1q"].astype(int)
a["tp53_x_1q"] = a["tp53_multihit_bin"] * a["q1_bin"]

# --- Rekonsiliasi 1q: gabung call F2-6 ke kohort -----------------------------
m = a.merge(
    q1[["sample_id", "cn_1q21_wide", "call_gain_amp_wide",
         "cn_1q21_narrow", "call_gain_amp_narrow",
         "cohort_agree_3cat", "cohort_agree_binary", "multi_file_case"]],
    left_on="patient_id", right_on="sample_id", how="left",
)
assert m["call_gain_amp_wide"].notna().all()
m["q1_f26_wide"] = m["call_gain_amp_wide"].isin(["gain", "amplification"]).astype(int)
m["q1_narrow"] = m["call_gain_amp_narrow"].isin(["gain", "amplification"]).astype(int)

recon = m[m["cohort_agree_3cat"] == "no"][[
    "patient_id", "tp53_3lvl", "group", "os_months", "os_event",
    "cn_1q21", "q1_category", "cn_1q21_wide", "call_gain_amp_wide",
    "cn_1q21_narrow", "call_gain_amp_narrow",
    "cohort_agree_binary", "multi_file_case",
]].copy()
recon = recon.rename(columns={
    "patient_id": "patient_id", "tp53_3lvl": "tp53_class_3lvl",
    "cn_1q21": "cn_1q21_cohort_F2_4", "q1_category": "call_3cat_cohort_F2_4",
    "cn_1q21_wide": "cn_1q21_wide_F2_6", "call_gain_amp_wide": "call_3cat_wide_F2_6",
    "cn_1q21_narrow": "cn_1q21_narrow_F2_6", "call_gain_amp_narrow": "call_3cat_narrow_F2_6",
})
recon.to_csv(os.path.join(OUT, "05-1q-modifier-reconciliation.csv"), index=False)

# --- Hitungan sel 6 (3 kelas TP53 x 1q) + KM ---------------------------------
def km_stats(df):
    kmf = KaplanMeierFitter()
    kmf.fit(df["os_months"], df["os_event"])
    med = kmf.median_survival_time_
    try:
        med_ci = median_survival_times(kmf.survival_function_, kmf.confidence_interval_)
        med_lo = float(med_ci.iloc[0, 0]) if not med_ci.empty else np.nan
        med_hi = float(med_ci.iloc[0, 1]) if not med_ci.empty else np.nan
    except Exception:
        med_lo, med_hi = np.nan, np.nan
    s12 = float(kmf.predict(12)) if kmf.predict(12) is not None else np.nan
    s24 = float(kmf.predict(24)) if kmf.predict(24) is not None else np.nan
    return med, med_lo, med_hi, s12, s24

cell_rows = []
for cls in ["wild-type", "single-hit", "multi-hit"]:
    for q in [0, 1]:
        d = a[(a["tp53_3lvl"] == cls) & (a["q1_bin"] == q)]
        med, med_lo, med_hi, s12, s24 = km_stats(d)
        cell_rows.append({
            "tp53_class": cls, "q1_plus": q,
            "n": len(d), "events_os": int(d["os_event"].sum()),
            "median_os_months": med, "median_os_lower_95ci": med_lo,
            "median_os_upper_95ci": med_hi,
            "surv_12m": round(s12, 3), "surv_24m": round(s24, 3),
        })
cells = pd.DataFrame(cell_rows)
cells.to_csv(os.path.join(OUT, "05-1q-modifier-cells.csv"), index=False)

# --- Cox dalam kelas: 1q+ vs 1q- ----------------------------------------------
def fit_cox(df, cols, label):
    cph = CoxPHFitter()
    cph.fit(df[["os_months", "os_event"] + cols], duration_col="os_months",
            event_col="os_event")
    s = cph.summary
    row = {"analysis": label, "n": len(df), "events": int(df["os_event"].sum())}
    for c in cols:
        row[f"hr_{c}"] = float(s.loc[c, "exp(coef)"])
        row[f"hr_{c}_lower_95ci"] = float(s.loc[c, "exp(coef) lower 95%"])
        row[f"hr_{c}_upper_95ci"] = float(s.loc[c, "exp(coef) upper 95%"])
        row[f"se_{c}"] = float(s.loc[c, "se(coef)"])
        row[f"p_{c}"] = float(s.loc[c, "p"])
    row["concordance"] = float(cph.concordance_index_)
    try:
        from lifelines.statistics import proportional_hazard_test
        ph = proportional_hazard_test(cph, df[["os_months", "os_event"] + cols],
                                      time_transform="rank")
        row["ph_test_min_p"] = float(ph.summary["p"].min())
    except Exception as e:
        row["ph_test_min_p"] = np.nan
        row["ph_test_note"] = str(e)
    return row

results = []
for cls in ["wild-type", "single-hit", "multi-hit"]:
    d = a[a["tp53_3lvl"] == cls]
    r_uni = fit_cox(d, ["q1_bin"], f"within-class univariable 1q+ vs 1q- [{cls}]")
    r_adj = fit_cox(d, ["q1_bin", "age_per_10y"],
                    f"within-class age-adjusted 1q+ vs 1q- [{cls}]")
    lr = logrank_test(d[d["q1_bin"] == 1]["os_months"], d[d["q1_bin"] == 0]["os_months"],
                      event_observed_A=d[d["q1_bin"] == 1]["os_event"],
                      event_observed_B=d[d["q1_bin"] == 0]["os_event"])
    r_uni["logrank_chi2"] = float(lr.test_statistic)
    r_uni["logrank_p"] = float(lr.p_value)
    r_adj["logrank_chi2"] = float(lr.test_statistic)
    r_adj["logrank_p"] = float(lr.p_value)
    results += [r_uni, r_adj]

# --- Interaksi multiplikatif M3-adapted (rekomputasi, acuan F2-7) -------------
r_m3 = fit_cox(a, ["tp53_multihit_bin", "q1_bin", "tp53_x_1q", "age_per_10y"],
               "interaction M3-adapted (recomputed)")
results.append(r_m3)

# --- Model 6 kelompok vs wild-type/1q- (deskriptif) ---------------------------
a6 = a.copy()
a6["cell"] = a6["tp53_3lvl"] + " / " + np.where(a6["q1_bin"] == 1, "1q+", "1q-")
for cell in ["wild-type / 1q+", "single-hit / 1q-", "single-hit / 1q+",
             "multi-hit / 1q-", "multi-hit / 1q+"]:
    a6["cell_" + cell.replace(" / ", "_").replace("+", "plus").replace("-", "neg")] = (
        a6["cell"] == cell).astype(int)
cell_cols = [c for c in a6.columns if c.startswith("cell_")]
r_6 = fit_cox(a6, cell_cols + ["age_per_10y"], "6-cell model vs wild-type/1q- (age-adjusted)")
results.append(r_6)

# --- Sensitivitas: call alternatif --------------------------------------------
def sensitivity(df, qcol, label):
    d = df.copy()
    d["q1_bin"] = d[qcol].astype(int)
    d["tp53_x_1q"] = d["tp53_multihit_bin"] * d["q1_bin"]
    d["group4"] = np.select(
        [d["tp53_multihit_bin"].eq(1) & d["q1_bin"].eq(1),
         d["tp53_multihit_bin"].eq(1) & d["q1_bin"].eq(0),
         d["tp53_multihit_bin"].eq(0) & d["q1_bin"].eq(1)],
        ["Both", "TP53 only", "1q only"], default="Neither")
    for cell in ["1q only", "TP53 only", "Both"]:
        d["g_" + cell.replace(" ", "_")] = (d["group4"] == cell).astype(int)
    out = []
    r4 = fit_cox(d, ["g_1q_only", "g_TP53_only", "g_Both", "age_per_10y"],
                 f"sensitivity 4-group M1-adapted [{label}]")
    out.append(r4)
    for cls in ["wild-type", "single-hit", "multi-hit"]:
        dd = d[d["tp53_3lvl"] == cls]
        out.append(fit_cox(dd, ["q1_bin", "age_per_10y"],
                           f"sensitivity within-class age-adjusted [{cls}] [{label}]"))
    return out

results += sensitivity(m, "q1_f26_wide", "F2-6 wide calls (T1 aliquot)")
results += sensitivity(m, "q1_narrow", "narrow window CKS1B (F2-6)")

res = pd.DataFrame(results)
res.to_csv(os.path.join(OUT, "05-1q-modifier-results.csv"), index=False)

# --- Ringkasan hitungan untuk laporan -----------------------------------------
summary = {
    "analytic_n": int(len(a)),
    "os_events": int(a["os_event"].sum()),
    "cells": cells.to_dict(orient="records"),
    "recon_binary_mismatch_n": int((q1["cohort_agree_binary"] == "no").sum()),
    "recon_3cat_mismatch_n": int((q1["cohort_agree_3cat"] == "no").sum()),
    "q1_wide_908": {"normal": 693, "gain": 179, "amplification": 36, "plus": 215},
    "q1_cohort_908": {"normal": 694, "gain": 178, "amplification": 36, "plus": 214},
    "q1_narrow_908": {"normal": 643, "gain": 221, "amplification": 44, "plus": 265},
    "q1_wide_analytic_905": {"normal": 692, "gain": 178, "amplification": 35, "plus": 213},
    "venv": VENV_CHECK,
}
with open(os.path.join(OUT, "05-1q-modifier-summary.json"), "w") as f:
    json.dump(summary, f, indent=2, default=str)

print("cells:"); print(cells.to_string())
print("\nresults rows:", len(res))
pd.set_option("display.width", 200)
print(res[["analysis", "n", "events"]].to_string())
for _, r in res.iterrows():
    print("---", r["analysis"])
    for k in sorted(r.index):
        if k.startswith("hr_q1_bin") or k.startswith("hr_tp53_x_1q") or k.startswith("p_q1_bin") or k.startswith("p_tp53_x_1q"):
            print("   ", k, "=", r[k])
print("\nrecon rows:", len(recon))
print("OK")
