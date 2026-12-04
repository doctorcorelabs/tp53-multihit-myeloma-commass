#!/usr/bin/env python3
"""R1-3: Bedah single-hit TP53 (n=77): del-only 65 vs mut-only 12 vs wild-type 801.
OS dengan Cox age-adjusted. Sumber: berkas repo-lokal di data/cohort/ dan data/processed/.
Rilis: GDC MMRF-COMMPASS IA11, BUKAN IA22.
Keluar: analysis/03-singlehit-subtypes.md + CSV pendukung di data/processed/ dan analysis/03-outputs/.
"""
import json
import math
import os
import sys

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test
from lifelines.utils import median_survival_times

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "analysis", "03-outputs")
os.makedirs(OUT, exist_ok=True)
os.makedirs(os.path.join(ROOT, "data", "processed"), exist_ok=True)

cohort = pd.read_csv(os.path.join(ROOT, "data/cohort/comm_pass_cohort.csv"))
cls = pd.read_csv(os.path.join(ROOT, "data/processed/tp53_classification.csv"))
mut = pd.read_csv(os.path.join(ROOT, "data/processed/tp53_mutations_per_patient.csv"))

# Gabung rute klasifikasi (S-del / S-mut) ke kohort analitik
df = cohort[cohort["in_analytic"] == 1].copy()
df = df.merge(cls[["patient_id", "tp53_route", "tp53_vaf_max", "tp53_vaf_sum"]],
              on="patient_id", how="left", validate="one_to_one")
assert len(df) == 905, len(df)
assert df["tp53_route"].notna().all()

# Subtipe: WT, S-del, S-mut, multi-hit (konteks)
def subtype(r):
    if r["tp53_class"] == "wild-type":
        return "wild-type"
    if r["tp53_route"] == "S-del":
        return "del-only"
    if r["tp53_route"] == "S-mut":
        return "mut-only"
    return "multi-hit"

df["subtype"] = df.apply(subtype, axis=1)
df["age10"] = df["age_years"] / 10.0
print(df["subtype"].value_counts().to_dict())
print("events:", df.groupby("subtype")["os_event"].agg(["sum", "count"]).to_dict())

# --- Tabel per pasien (untuk CSV pendukung) ---
pt = df[["patient_id", "subtype", "tp53_class", "tp53_route", "tp53_cn",
         "tp53_n_mutations", "tp53_vaf_max", "tp53_vaf_sum", "age_years",
         "os_months", "os_event", "gain_1q", "q1_category"]].copy()
pt = pt.sort_values(["subtype", "patient_id"])
pt.to_csv(os.path.join(ROOT, "data/processed/singlehit_subtypes_per_patient.csv"),
          index=False)

# --- KM per subtipe ---
km_rows = []
for name, g in df.groupby("subtype"):
    kmf = KaplanMeierFitter()
    kmf.fit(g["os_months"], g["os_event"], label=name)
    med = kmf.median_survival_time_
    ci = kmf.confidence_interval_
    surv = kmf.survival_function_
    def s_at(t):
        s = surv[surv.index <= t]
        return float(s.iloc[-1]) if len(s) else float("nan")
    km_rows.append({
        "subtype": name, "n": len(g), "events": int(g["os_event"].sum()),
        "median_os_months": med,
        "median_os_ci_lower": float(kmf.confidence_interval_.iloc[:, 0].loc[
            kmf.confidence_interval_.index[
                np.searchsorted(kmf.survival_function_.values.flatten(), 0.5, side="right") - 1]]
            ) if False else np.nan,
        "s12": s_at(12), "s24": s_at(24), "s36": s_at(36),
        "median_age_years": float(g["age_years"].median()),
        "age_min": float(g["age_years"].min()), "age_max": float(g["age_years"].max()),
    })
km_df = pd.DataFrame(km_rows)
# Median CI dari lifelines: pakai median_survival_times (CI)
for i, name in enumerate(km_df["subtype"]):
    g = df[df["subtype"] == name]
    kmf = KaplanMeierFitter()
    kmf.fit(g["os_months"], g["os_event"], label=name)
    mci = median_survival_times(kmf.confidence_interval_)
    km_df.loc[i, "median_os_ci_lower"] = float(mci.iloc[0, 0])
    km_df.loc[i, "median_os_ci_upper"] = float(mci.iloc[0, 1])
km_df.to_csv(os.path.join(OUT, "km_by_subtype.csv"), index=False)

# --- Log-rank pairwise ---
pairs = [("wild-type", "del-only"), ("wild-type", "mut-only"),
         ("del-only", "mut-only"), ("wild-type", "single-hit"),
         ("wild-type", "multi-hit"), ("single-hit", "multi-hit")]
df["single_hit"] = df["subtype"].isin(["del-only", "mut-only"])
lr_rows = []
for a, b in pairs:
    if b == "single-hit":
        ga, gb = df[df["subtype"] == a], df[df["single_hit"]]
    else:
        ga, gb = df[df["subtype"] == a], df[df["subtype"] == b]
    r = logrank_test(ga["os_months"], gb["os_months"],
                     ga["os_event"], gb["os_event"])
    lr_rows.append({"group_a": a, "group_b": b,
                    "n_a": len(ga), "n_b": len(gb),
                    "events_a": int(ga["os_event"].sum()),
                    "events_b": int(gb["os_event"].sum()),
                    "test_statistic": float(r.test_statistic),
                    "p_value": float(r.p_value)})
lr_df = pd.DataFrame(lr_rows)
# Bonferroni untuk 3 perbandingan primer WT vs tiap subtipe
lr_df["p_bonferroni_3"] = np.minimum(lr_df["p_value"] * 3, 1.0)
lr_df.to_csv(os.path.join(OUT, "logrank_pairwise.csv"), index=False)

# --- Cox: univariabel dan age-adjusted ---
def cox_run(data, ref, label):
    d = data.copy()
    d["age10"] = d["age_years"] / 10.0
    out = []
    for covs, tag in [(["subtype"], "univariable"), (["subtype", "age10"], "age-adjusted")]:
        dd = pd.get_dummies(d[["os_months", "os_event"] + covs],
                            columns=["subtype"], drop_first=False, dtype=float)
        # drop kolom referensi
        ref_col = "subtype_" + ref
        dd = dd.drop(columns=[ref_col])
        cph = CoxPHFitter()
        cph.fit(dd, duration_col="os_months", event_col="os_event")
        s = cph.summary
        for col in [c for c in dd.columns if c.startswith("subtype_")]:
            grp = col.replace("subtype_", "")
            out.append({
                "model": label, "adjustment": tag, "group": grp,
                "reference": ref,
                "n_group": int((d["subtype"] == grp).sum()),
                "events_group": int(d.loc[d["subtype"] == grp, "os_event"].sum()),
                "hr": float(np.exp(s.loc[col, "coef"])),
                "ci_lower": float(np.exp(s.loc[col, "coef lower 95%"])),
                "ci_upper": float(np.exp(s.loc[col, "coef upper 95%"])),
                "p_value": float(s.loc[col, "p"]),
                "coef": float(s.loc[col, "coef"]),
                "se": float(s.loc[col, "se(coef)"]),
            })
        if tag == "age-adjusted":
            out.append({
                "model": label, "adjustment": tag, "group": "age_per_10y",
                "reference": ref,
                "n_group": len(d), "events_group": int(d["os_event"].sum()),
                "hr": float(np.exp(s.loc["age10", "coef"])),
                "ci_lower": float(np.exp(s.loc["age10", "coef lower 95%"])),
                "ci_upper": float(np.exp(s.loc["age10", "coef upper 95%"])),
                "p_value": float(s.loc["age10", "p"]),
                "coef": float(s.loc["age10", "coef"]),
                "se": float(s.loc["age10", "se(coef)"]),
            })
        # PH test (Schoenfeld) hanya untuk model age-adjusted
        if tag == "age-adjusted":
            ph = cph.check_assumptions(dd, show_plots=False, p_value_threshold=0.05)
            out_ph = []
            for col in [c for c in dd.columns if c.startswith("subtype_") or c == "age10"]:
                out_ph.append({"model": label, "covariate": col})
    return out

rows = []
# Model A: semua 4 subtipe, referensi wild-type
rows += cox_run(df, "wild-type", "A_4groups_vs_WT")
# Model B: del-only vs mut-only langsung (subset single-hit saja, referensi del-only)
sh = df[df["subtype"].isin(["del-only", "mut-only"])].copy()
rows += cox_run(sh, "del-only", "B_mutonly_vs_delonly")
cox_df = pd.DataFrame(rows)
cox_df.to_csv(os.path.join(OUT, "cox_singlehit_subtypes.csv"), index=False)

# PH test terpisah (check_assumptions mencetak; tangkap via proportional_hazard_test)
from lifelines.statistics import proportional_hazard_test
ph_rows = []
for label, data, ref in [("A_4groups_vs_WT", df, "wild-type"),
                         ("B_mutonly_vs_delonly", sh, "del-only")]:
    d = data.copy()
    d["age10"] = d["age_years"] / 10.0
    dd = pd.get_dummies(d[["os_months", "os_event", "subtype", "age10"]],
                        columns=["subtype"], drop_first=False, dtype=float)
    dd = dd.drop(columns=["subtype_" + ref])
    cph = CoxPHFitter()
    cph.fit(dd, duration_col="os_months", event_col="os_event")
    res = proportional_hazard_test(cph, dd, time_transform="rank")
    for cov in res.summary.index:
        ph_rows.append({"model": label, "covariate": cov,
                        "test_statistic": float(res.summary.loc[cov, "test_statistic"]),
                        "p_value": float(res.summary.loc[cov, "p"])})
ph_df = pd.DataFrame(ph_rows)
ph_df.to_csv(os.path.join(OUT, "cox_ph_test.csv"), index=False)

# --- Detail mutasi 12 pasien mut-only ---
mut12 = mut[mut["submitter_id"].isin(
    df.loc[df["subtype"] == "mut-only", "patient_id"])].copy()
mut12.to_csv(os.path.join(OUT, "mutonly_patients_mutations.csv"), index=False)

# --- Detail del-only: CN dan usia ---
delonly = df[df["subtype"] == "del-only"][["patient_id", "tp53_cn", "cn_1q21",
                                           "q1_category", "age_years",
                                           "os_months", "os_event"]]
delonly.to_csv(os.path.join(OUT, "delonly_patients.csv"), index=False)

summary = {
    "release": "GDC MMRF-COMMPASS IA11",
    "n_analytic": int(len(df)),
    "n_events": int(df["os_event"].sum()),
    "subtype_counts": {k: int(v) for k, v in df["subtype"].value_counts().items()},
    "subtype_events": {k: int(v) for k, v in
                       df.groupby("subtype")["os_event"].sum().items()},
    "km": km_df.to_dict("records"),
    "logrank": lr_df.to_dict("records"),
    "cox": cox_df.to_dict("records"),
    "ph": ph_df.to_dict("records"),
}
with open(os.path.join(OUT, "singlehit_summary.json"), "w") as f:
    json.dump(summary, f, indent=2, default=float)
print(json.dumps(summary, indent=2, default=float))
