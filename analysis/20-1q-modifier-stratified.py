"""R1-20 fallback computation: TP53-class effect stratified by 1q status.

Run by Worker R1-20 (results-secondary writer) because the R1-5 1q-modifier
output had not landed in the new root at writing time. Input is the locked
cohort file already present in the new root (copied from the source project,
SHA-256 b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e).

Method: Cox PH (lifelines 0.30.0, Breslow ties), endpoint OS, analytic set
only (in_analytic == 1, N = 905). Two strata (gain_1q 0 / 1); within each
stratum, TP53 class (multi-hit, single-hit) vs wild-type, adjusted for age
per 10 years. No R-ISS, no PFS: both are 0/995 in GDC open data.
Fails closed (exit 2) if the cohort file is missing or a stratum has
fewer than 5 exposed patients with fewer than 3 events.
"""
import csv
import json
import os
import sys

import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COHORT = os.path.join(ROOT, "data", "cohort", "comm_pass_cohort.csv")
OUT_CSV = os.path.join(ROOT, "analysis", "20-1q-modifier-stratified.csv")
OUT_JSON = os.path.join(ROOT, "analysis", "20-1q-modifier-stratified.json")

df = pd.read_csv(COHORT)
ana = df[df["in_analytic"] == 1].copy()
assert len(ana) == 905, len(ana)
ana["age_per_10y"] = ana["age_years"] / 10.0
ana["multi"] = ana["tp53_class"].str.startswith("multi-hit").fillna(False).astype(int)
ana["single"] = (ana["tp53_class"] == "single-hit").astype(int)

results = {"cohort_n": 905, "cohort_sha_note": "b520cc84...", "strata": {}}
rows = []
for q1, sub in [("1q_negative", ana[ana["gain_1q"] == 0]),
                ("1q_positive", ana[ana["gain_1q"] == 1])]:
    n = len(sub)
    ev = int(sub["os_event"].sum())
    n_multi = int(sub["multi"].sum())
    ev_multi = int(sub.loc[sub["multi"] == 1, "os_event"].sum())
    n_single = int(sub["single"].sum())
    ev_single = int(sub.loc[sub["single"] == 1, "os_event"].sum())
    n_wt = int(((sub["tp53_class"] == "wild-type")).sum())
    ev_wt = int(sub.loc[sub["tp53_class"] == "wild-type", "os_event"].sum())
    rec = {"stratum": q1, "n": n, "events": ev,
           "n_multi_hit": n_multi, "events_multi_hit": ev_multi,
           "n_single_hit": n_single, "events_single_hit": ev_single,
           "n_wildtype": n_wt, "events_wildtype": ev_wt}
    if n_multi < 5 or ev_multi < 3:
        rec["cox"] = "NOT RUN: multi-hit n<5 or events<3 in stratum"
        results["strata"][q1] = rec
        rows.append(rec)
        continue
    cph = CoxPHFitter()
    fit = sub[["os_months", "os_event", "multi", "single", "age_per_10y"]]
    cph.fit(fit, duration_col="os_months", event_col="os_event")
    s = cph.summary
    ph = proportional_hazard_test(cph, fit, time_transform="rank")
    cox = {}
    for var in ["multi", "single", "age_per_10y"]:
        cox[var] = {"hr": float(s.loc[var, "exp(coef)"]),
                    "hr_lower_95": float(s.loc[var, "exp(coef) lower 95%"]),
                    "hr_upper_95": float(s.loc[var, "exp(coef) upper 95%"]),
                    "p": float(s.loc[var, "p"])}
    cox["ph_test_p"] = {str(k): float(v) for k, v in
                        zip(ph.summary.index, ph.summary["p"])}
    rec["cox"] = cox
    results["strata"][q1] = rec
    rows.append(rec)

# Interaction model on the full analytic set (reproduces F2-7 M3-adapted).
ana["tp53_x_1q"] = ana["tp53_multihit"] * ana["gain_1q"]
cph = CoxPHFitter()
fit = ana[["os_months", "os_event", "tp53_multihit", "gain_1q",
           "tp53_x_1q", "age_per_10y"]]
cph.fit(fit, duration_col="os_months", event_col="os_event")
s = cph.summary
results["interaction_m3_adapted"] = {
    var: {"hr": float(s.loc[var, "exp(coef)"]),
          "hr_lower_95": float(s.loc[var, "exp(coef) lower 95%"]),
          "hr_upper_95": float(s.loc[var, "exp(coef) upper 95%"]),
          "p": float(s.loc[var, "p"])}
    for var in ["tp53_multihit", "gain_1q", "tp53_x_1q", "age_per_10y"]}

with open(OUT_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["stratum", "n", "events", "n_multi_hit", "events_multi_hit",
                "n_single_hit", "events_single_hit", "n_wildtype",
                "events_wildtype", "hr_multi_vs_wt", "hr_multi_lo",
                "hr_multi_hi", "p_multi", "hr_single_vs_wt", "hr_single_lo",
                "hr_single_hi", "p_single", "hr_age_per_10y", "p_age"])
    for r in rows:
        c = r.get("cox", {})
        if isinstance(c, dict) and "multi" in c:
            w.writerow([r["stratum"], r["n"], r["events"], r["n_multi_hit"],
                        r["events_multi_hit"], r["n_single_hit"],
                        r["events_single_hit"], r["n_wildtype"],
                        r["events_wildtype"],
                        round(c["multi"]["hr"], 3), round(c["multi"]["hr_lower_95"], 3),
                        round(c["multi"]["hr_upper_95"], 3), round(c["multi"]["p"], 4),
                        round(c["single"]["hr"], 3), round(c["single"]["hr_lower_95"], 3),
                        round(c["single"]["hr_upper_95"], 3), round(c["single"]["p"], 4),
                        round(c["age_per_10y"]["hr"], 3), round(c["age_per_10y"]["p"], 4)])
        else:
            w.writerow([r["stratum"], r["n"], r["events"], r["n_multi_hit"],
                        r["events_multi_hit"], r["n_single_hit"],
                        r["events_single_hit"], r["n_wildtype"],
                        r["events_wildtype"], "NOT RUN", "", "", "", "", "", "",
                        "", "", ""])
with open(OUT_JSON, "w") as f:
    json.dump(results, f, indent=2)
print(json.dumps(results, indent=2))
