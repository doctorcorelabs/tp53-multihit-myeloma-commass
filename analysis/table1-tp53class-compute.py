#!/usr/bin/env python3
"""Table 1 for replacement project: TP53 multi-hit vs single-hit vs wild-type.

Source (read-only; all repo-local):
  - data/cohort/comm_pass_cohort.csv (GDC MMRF-COMMPASS IA11, analytic N=905)
  - data/processed/gdc_cases_clinical.json (race/ethnicity/age_at_index)
Output (repo root): tables/
  - table1-tp53class.md, table1-tp53class.csv
Rules: real numbers only, no fabrication. Variables absent from GDC open data
are written "not available in GDC open data", never imputed, never [TBD].
Stdlib + numpy + scipy. Deterministic (permutation seed 20261203).
"""
import csv
import json
import random
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import kruskal

ROOT = Path(__file__).resolve().parents[1]
NEW = ROOT / "tables"
NEW.mkdir(parents=True, exist_ok=True)

cohort = [r for r in csv.DictReader(open(ROOT / "data/cohort/comm_pass_cohort.csv"))
          if r["in_analytic"] == "1"]
assert len(cohort) == 905, len(cohort)
clin = {c["submitter_id"]: (c.get("demographic") or {})
        for c in json.load(open(ROOT / "data/processed/gdc_cases_clinical.json"))}

CLASSES = ["multi-hit", "single-hit", "wild-type"]
CLS_LABEL = {"multi-hit": "TP53 multi-hit (n=27)",
             "single-hit": "TP53 single-hit (n=77)",
             "wild-type": "TP53 wild-type (n=801)"}


def cls_of(r):
    c = r["tp53_class"]
    if c.startswith("multi-hit"):
        return "multi-hit"
    return c


for r in cohort:
    r["_class"] = cls_of(r)
    r["_race"] = (clin[r["patient_id"]].get("race") or "not reported").lower()
    r["_eth"] = (clin[r["patient_id"]].get("ethnicity") or "not reported").lower()
    r["_age"] = float(r["age_years"])
    r["_os"] = float(r["os_months"])
    r["_death"] = int(r["os_event"])
    r["_nmut"] = int(r["tp53_n_mutations"])
    r["_cn"] = int(r["tp53_cn"])

groups = {c: [r for r in cohort if r["_class"] == c] for c in CLASSES}
assert {c: len(g) for c, g in groups.items()} == {
    "multi-hit": 27, "single-hit": 77, "wild-type": 801}

# --- cross-checks ---
age_mm = sum(1 for r in cohort
             if clin[r["patient_id"]].get("age_at_index") != int(r["_age"]))
assert age_mm == 0, age_mm
assert sum(r["_death"] for r in cohort) == 177
assert sum(1 for r in cohort if r["_cn"] == 1) == 90
assert sum(1 for r in cohort if r["_nmut"] >= 1) == 39
assert sum(1 for r in cohort if r["q1_category"] in ("gain", "amplification")) == 213


def med_iqr(vals):
    q = np.percentile(vals, [25, 50, 75])
    return f"{q[1]:.1f} ({q[0]:.1f}-{q[2]:.1f})"


def cnt_pct(sub, pred):
    n = sum(1 for r in sub if pred(r))
    return f"{n} ({100.0 * n / len(sub):.1f})"


def kw_p(get):
    return kruskal(*[[get(r) for r in groups[c]] for c in CLASSES]).pvalue


def perm_chisq_p(table, n_perm=10000, seed=20261203):
    """Permutation chi-square p-value for an r x c count table (rows=categories)."""
    tab = np.array(table, dtype=float)
    row_tot = tab.sum(axis=1, keepdims=True)
    col_tot = tab.sum(axis=0, keepdims=True)
    exp = row_tot @ col_tot / tab.sum()
    obs = float(((tab - exp) ** 2 / exp).sum())
    flat = []
    for i, row in enumerate(tab):
        flat += [i] * int(row.sum())
    col_assign = []
    for j, col in enumerate(tab.T):
        col_assign += [j] * int(col.sum())
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(col_assign)
        t = np.zeros_like(tab)
        for ri, cj in zip(flat, col_assign):
            t[ri, cj] += 1
        e = row_tot @ col_tot / tab.sum()
        s = float(((t - e) ** 2 / e).sum())
        if s >= obs - 1e-12:
            ge += 1
    return ge / n_perm


def fmt_p(p):
    if p < 0.0001:
        return "<0.0001"
    return f"{p:.4f}".rstrip("0").rstrip(".")


NA = "not available in GDC open data"
RACES = [("white", "Race: White"),
         ("black or african american", "Race: Black or African American"),
         ("asian", "Race: Asian"),
         ("other", "Race: Other"),
         ("not reported", "Race: Race not reported"),
         ("not allowed to collect", "Race: Not allowed to collect")]

race_table = [[sum(1 for r in groups[c] if r["_race"] == key)
               for c in CLASSES] for key, _ in RACES]
death_table = [[sum(1 for r in groups[c] if r["_death"] == d)
                for c in CLASSES] for d in (1, 0)]
p_age = kw_p(lambda r: r["_age"])
p_os = kw_p(lambda r: r["_os"])
p_race = perm_chisq_p(race_table)
p_death = perm_chisq_p(death_table)

rows = []  # (characteristic, overall, multi, single, wt, p, source)


def add(char, overall, multi, single, wt, p, src):
    rows.append((char, overall, multi, single, wt, p, src))


COH = "data/cohort/comm_pass_cohort.csv (in_analytic=1)"
CLIN = "data/raw/gdc_cases_clinical.json demographic.race/ethnicity, joined on submitter_id"

add("N", "905", "27", "77", "801", "n/a", COH)
add("Age, years, median (IQR)",
    med_iqr([r["_age"] for r in cohort]),
    *[med_iqr([r["_age"] for r in groups[c]]) for c in CLASSES],
    fmt_p(p_age), COH + " age_years; cross-checked vs age_at_index (0 mismatches)")
add("Female sex, n (%)", NA, NA, NA, NA, "n/a",
    "No sex/gender field in data/raw/gdc_cases_clinical.json (0/995 cases)")
add("Male sex, n (%)", NA, NA, NA, NA, "n/a",
    "No sex/gender field in data/raw/gdc_cases_clinical.json (0/995 cases)")
for (key, label), tab_row in zip(RACES, race_table):
    add(f"{label}, n (%)",
        cnt_pct(cohort, lambda r, k=key: r["_race"] == k),
        *[cnt_pct(groups[c], lambda r, k=key: r["_race"] == k) for c in CLASSES],
        fmt_p(p_race) if key == "white" else "see above", CLIN)
add("Hispanic or Latino ethnicity, n (%)",
    cnt_pct(cohort, lambda r: r["_eth"] == "hispanic or latino"),
    *[cnt_pct(groups[c], lambda r: r["_eth"] == "hispanic or latino")
      for c in CLASSES],
    "n/a", CLIN)
for st in ("I", "II", "III"):
    add(f"ISS stage {st}, n (%)", NA, NA, NA, NA, "n/a",
        "ISS absent from GDC open clinical data (0/995 cases)")
    add(f"R-ISS stage {st}, n (%)", NA, NA, NA, NA, "n/a",
        "R-ISS absent from GDC open clinical data (0/995 cases)")
add("Albumin, g/dL, median (IQR)", NA, NA, NA, NA, "n/a",
    "Albumin absent from GDC open clinical data")
add("Beta-2 microglobulin, mg/L, median (IQR)", NA, NA, NA, NA, "n/a",
    "Beta-2 microglobulin absent from GDC open clinical data")
add("LDH, U/L, median (IQR)", NA, NA, NA, NA, "n/a",
    "LDH absent from GDC open clinical data")
add("del(17p) present (TP53 copy number 1), n (%)",
    cnt_pct(cohort, lambda r: r["_cn"] == 1),
    *[cnt_pct(groups[c], lambda r: r["_cn"] == 1) for c in CLASSES],
    "n/a (defining variable)", COH + " tp53_cn")
add("TP53 mutation present (pathogenic/likely pathogenic, VAF >=0.05), n (%)",
    cnt_pct(cohort, lambda r: r["_nmut"] >= 1),
    *[cnt_pct(groups[c], lambda r: r["_nmut"] >= 1) for c in CLASSES],
    "n/a (defining variable)",
    "data/processed/tp53_mutations_per_patient.csv via cohort tp53_n_mutations")
add("TP53 multi-hit route M1 (del17p + mutation), n (%)",
    cnt_pct(cohort, lambda r: r["_cn"] == 1 and r["_nmut"] >= 1),
    *[cnt_pct(groups[c], lambda r: r["_cn"] == 1 and r["_nmut"] >= 1)
      for c in CLASSES],
    "n/a (defining variable)", COH)
add("TP53 multi-hit route M2 (>=2 mutations), n (%)",
    cnt_pct(cohort, lambda r: r["_nmut"] >= 2 and r["_cn"] != 1),
    *[cnt_pct(groups[c], lambda r: r["_nmut"] >= 2 and r["_cn"] != 1)
      for c in CLASSES],
    "n/a (defining variable)", COH)
add("TP53 multi-hit route M3 (homozygous deletion, CN=0), n (%)",
    cnt_pct(cohort, lambda r: r["_cn"] == 0),
    *[cnt_pct(groups[c], lambda r: r["_cn"] == 0) for c in CLASSES],
    "n/a (defining variable)", COH)
add("TP53 single-hit, del(17p) only, n (%)",
    cnt_pct(cohort, lambda r: r["_class"] == "single-hit" and r["_cn"] == 1),
    *[cnt_pct(groups[c], lambda r: r["_class"] == "single-hit" and r["_cn"] == 1)
      for c in CLASSES],
    "n/a (defining variable)", COH)
add("TP53 single-hit, mutation only, n (%)",
    cnt_pct(cohort, lambda r: r["_class"] == "single-hit" and r["_nmut"] >= 1),
    *[cnt_pct(groups[c], lambda r: r["_class"] == "single-hit" and r["_nmut"] >= 1)
      for c in CLASSES],
    "n/a (defining variable)", COH)
add("TP53 copy number 3 (gain, not deletion), n (%)",
    cnt_pct(cohort, lambda r: r["_cn"] == 3),
    *[cnt_pct(groups[c], lambda r: r["_cn"] == 3) for c in CLASSES],
    "n/a", COH + " tp53_cn")
add("1q gain or amplification (1q+), n (%)",
    cnt_pct(cohort, lambda r: r["q1_category"] in ("gain", "amplification")),
    *[cnt_pct(groups[c], lambda r: r["q1_category"] in ("gain", "amplification"))
      for c in CLASSES],
    "n/a", COH + " q1_category")
add("1q gain only (3 copies, CN 2.5-3.5), n (%)",
    cnt_pct(cohort, lambda r: r["q1_category"] == "gain"),
    *[cnt_pct(groups[c], lambda r: r["q1_category"] == "gain") for c in CLASSES],
    "n/a", COH + " q1_category")
add("1q amplification (4+ copies, CN >=3.5), n (%)",
    cnt_pct(cohort, lambda r: r["q1_category"] == "amplification"),
    *[cnt_pct(groups[c], lambda r: r["q1_category"] == "amplification")
      for c in CLASSES],
    "n/a", COH + " q1_category")
add("TP53 multi-hit plus 1q gain (double-hit), n (%)",
    cnt_pct(cohort, lambda r: r["group"] == "Both"),
    *[cnt_pct(groups[c], lambda r: r["group"] == "Both") for c in CLASSES],
    "n/a", COH + " group")
add("t(4;14) present, n (%)", NA, NA, NA, NA, "n/a",
    "No structured translocation data in GDC open clinical data")
add("t(14;16) present, n (%)", NA, NA, NA, NA, "n/a",
    "No structured translocation data in GDC open clinical data")
add("GEP high-risk, n (%)", NA, NA, NA, NA, "n/a",
    "No GEP risk score in GDC open data")
add("Deaths (OS events), n (%)",
    cnt_pct(cohort, lambda r: r["_death"] == 1),
    *[cnt_pct(groups[c], lambda r: r["_death"] == 1) for c in CLASSES],
    fmt_p(p_death), COH + " os_event")
add("Observed OS time, months, median (IQR)",
    med_iqr([r["_os"] for r in cohort]),
    *[med_iqr([r["_os"] for r in groups[c]]) for c in CLASSES],
    fmt_p(p_os), COH + " os_months")
add("Median follow-up, months", NA + " (see note)", NA + " (see note)",
    NA + " (see note)", NA + " (see note)", "n/a",
    "Reverse Kaplan-Meier median follow-up not computed for Table 1")
add("Median PFS, months", NA, NA, NA, NA, "n/a",
    "PFS absent: 0/9,049 follow-up records with days_to_progression")
add("Median OS (Kaplan-Meier), months", "see Results", "see Results",
    "see Results", "see Results", "n/a",
    "Kaplan-Meier medians are in Results (survival analysis), not Table 1")

# --- sanity: overall column must reproduce old Table 1 exactly ---
old = {
    "Age, years, median (IQR)": "63.0 (56.0-69.0)",
    "Race: White, n (%)": "572 (63.2)",
    "Race: Black or African American, n (%)": "125 (13.8)",
    "Race: Asian, n (%)": "14 (1.5)",
    "Race: Other, n (%)": "4 (0.4)",
    "Race: Race not reported, n (%)": "173 (19.1)",
    "Race: Not allowed to collect, n (%)": "17 (1.9)",
    "Hispanic or Latino ethnicity, n (%)": "60 (6.6)",
    "Deaths (OS events), n (%)": "177 (19.6)",
    "Observed OS time, months, median (IQR)": "25.2 (13.1-35.5)",
}
for char, expect in old.items():
    got = next(r[1] for r in rows if r[0] == char)
    assert got == expect, (char, got, expect)

hdr = ["Characteristic", "Overall (N=905)", "TP53 multi-hit (n=27)",
       "TP53 single-hit (n=77)", "TP53 wild-type (n=801)", "p-value", "source"]
with open(NEW / "table1-tp53class.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(hdr)
    w.writerows(rows)

lines = ["# Table 1 - TP53 class cohort (CoMMpass, GDC MMRF-COMMPASS IA11) - REAL NUMBERS",
         "",
         "Replacement project: TP53 multi-hit vs single-hit vs wild-type in multiple "
         "myeloma. Analytic N = 905. Release is GDC MMRF-COMMPASS IA11, NOT IA22. "
         "Do not cite IA22 for this cohort.",
         "",
         "| Characteristic | Overall (N=905) | TP53 multi-hit (n=27) | "
         "TP53 single-hit (n=77) | TP53 wild-type (n=801) | p-value |",
         "| --- | --- | --- | --- | --- | --- |"]
for r in rows:
    lines.append("| " + " | ".join(r[:6]) + " |")
lines += [
    "",
    "Notes:",
    "- Denominator is the analytic N (905 patients with TP53 class, 1q status, valid "
    "OS time, and age). 90 of 995 GDC cases are excluded: 89 with unknown TP53 class "
    "and/or 1q status (no MAF and/or no CNV data) and 1 patient (MMRF_1994) with "
    "invalid OS time (days_to_last_follow_up -3 days). Percentages use the column n "
    "as denominator.",
    "- TP53 multi-hit definition v1.0 (Nesnadna 2025): del(17p) heterozygous (CN=1) "
    "plus >=1 pathogenic/likely pathogenic TP53 mutation (M1), or >=2 such mutations "
    "(M2), or homozygous TP53 deletion (CN=0) alone (M3). Primary VAF threshold 0.05. "
    "In analytic N: M1 25, M2 2, M3 0; single-hit 77 (del-only 65, mutation-only 12); "
    "wild-type 801. CN TP53=0: 0 patients. CN TP53=3 (gain, not deletion): 21 patients, "
    "classified wild-type when mutation-negative.",
    "- 1q+ definition: copy number 1q21 >=2.5 from segment means "
    "(CN = 2 * 2**segment_mean); gain CN 2.5-3.5, amplification CN >=3.5. In analytic N: "
    "gain 178, amplification 35, normal 692. Double-hit (TP53 multi-hit plus 1q+) is "
    "5 patients, all in the multi-hit column, all 1q gain (3 copies), 0 amplification.",
    "- p-values: Kruskal-Wallis test across the 3 TP53 classes for continuous variables "
    "(age, observed OS time). Permutation chi-square test (10,000 permutations, seed "
    "20261203) across the 3 classes for race and OS events. \"n/a (defining variable)\" "
    "means the row defines the TP53 classes, so a group comparison is not meaningful. "
    "\"n/a\" alone means the test was not performed. p-values are descriptive; the "
    "multi-hit class has n=27.",
    "- Observed OS time is the median of recorded os_months (time to death or last "
    "follow-up), NOT median follow-up and NOT a Kaplan-Meier median OS. Median follow-up "
    "by reverse Kaplan-Meier was not computed for Table 1.",
    "- Race and ethnicity are from GDC clinical data (demographic.race, "
    "demographic.ethnicity), joined on submitter_id (MMRF_xxxx). Age in the cohort file "
    "was cross-checked against demographic.age_at_index (0 mismatches in analytic N).",
    "- Variables marked \"not available in GDC open data\" were verified absent: sex/gender "
    "in 0/995 clinical records; ISS/R-ISS, albumin, beta-2 microglobulin, LDH, and "
    "structured cytogenetics absent from GDC open clinical data; PFS absent (0/9,049 "
    "follow-up records with days_to_progression). These cells are not missing data to be "
    "imputed; the data do not exist in this open-access source.",
    "- One data-quality note: days_to_last_follow_up is -3 days for MMRF_1994 (excluded "
    "from analytic N). All other analytic patients have OS time >0 days.",
    "- 1q cross-check caveat (carried from the double-hit project): cohort q1_category vs "
    "data/processed/q1_primary_calls.tsv and data/processed/q1_classification.csv disagree "
    "on 5 binary 1q+/1q- calls and 7 three-category calls among the 908 with CNV "
    "(MMRF_1079, MMRF_1202, MMRF_1433, MMRF_1639, MMRF_1656, MMRF_1912, MMRF_2126); all 7 "
    "are multi-file cases where the two derivations used different segment files; none is "
    "a multi-hit patient, so TP53 class counts are unaffected; the 1q calls were reconciled "
    "before freezing (Worker R1-5 froze the call on the wide window, cohort derivation).",
    "- Sources per row are listed in the CSV file (source column).",
    "",
    "Verification (3 Dec 2026, this script): overall column reproduces the double-hit "
    "project Table 1 exactly (age, race, ethnicity, deaths, observed OS time); cohort "
    "age vs GDC age_at_index 0 mismatches; deaths 177; del(17p) 90; TP53 mutation "
    "carriers 39; 1q+ 213.",
]
(NEW / "table1-tp53class.md").write_text("\n".join(lines) + "\n")
print("WROTE", NEW / "table1-tp53class.md", NEW / "table1-tp53class.csv")
print("p_age", p_age, "p_os", p_os, "p_race", p_race, "p_death", p_death)
for r in rows:
    print(r[0], "|", r[1], "|", r[2], "|", r[3], "|", r[4], "|", r[5])
