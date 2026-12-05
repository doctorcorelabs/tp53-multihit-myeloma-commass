#!/usr/bin/env python3
"""NR8-PLACE: uji global Schoenfeld untuk model Cox primer 3 level.

Tujuan: putuskan cek redaksi di supplementary/supp-methods.md S6.3 yang
menulis uji PH "per covariate and globally", padahal output beku
(analysis/02-outputs/ph_test.csv) hanya memuat tiga uji per kovariat.
Skrip ini menghitung uji global dari data beku yang sama, dengan model
yang sama (Cox OS = kelas TP53 3 level + usia per 10 tahun, lifelines
0.30.0, rank time transform), sebagai perluasan multivariat dari uji
per kovariat lifelines yang sama.

Metode (perluasan multivariat dari rumus lifelines 0.30.0
`proportional_hazard_test`, lihat lifelines/statistics.py
`compute_statistic`):
  - r*_i = scaled Schoenfeld residuals (lifelines
    `compute_residuals(kind="scaled_schoenfeld")`), i = 1..177 event.
  - g_i = rank time transform pada waktu event, dideankan
    (g_i - mean(g)), memakai TimeTransformers lifelines yang sama.
  - U = jumlah_i (g_i - mean(g)) * r*_i  (vektor 3 elemen).
  - Per kovariat, lifelines memakai
    T_k = U_k^2 / (n_deaths * SE_k^2 * jumlah(g - mean(g))^2),
    yang sama dengan memakai Var(U_k) = n_deaths * SE_k^2 *
    jumlah(g-mean(g))^2, dengan SE_k^2 = variance_matrix_[k, k].
  - Uji global memakai matriks yang sama:
    V = n_deaths * jumlah(g-mean(g))^2 * variance_matrix_,
    T_global = U' V^{-1} U, chi-square dengan 3 derajat kebebasan.
    Faktor n_deaths berasal dari definisi scaled residual lifelines
    (lihat _compute_scaled_schoenfeld: r* = n_deaths * r_raw
    dot variance_matrix_); varians rata-rata r* per event adalah
    n_deaths * variance_matrix_, sehingga Var(U) = jumlah(g-mean(g))^2
    * n_deaths * variance_matrix_. Diagonal V sama dengan penyebut
    rumus per kovariat lifelines, jadi perluasan ini konsisten
    dengan uji per kovariat yang sama.
  Validasi metode: statistik per kovariat dari konstruksi ini HARUS
  cocok persis dengan lifelines `proportional_hazard_test` dan dengan
  ph_test.csv beku; bila tidak cocok, skrip gagal (fail-closed) dan
  uji global TIDAK dilaporkan.

Fail-closed: exit 2 bila SHA kohort, N analitik, hitungan kelas, jumlah
event, HR model, atau statistik PH per kovariat tidak cocok dengan
output beku. Skrip ini TIDAK menulis output beku apa pun; hasilnya
ditulis ke analysis/global-ph-test-results.json (baru).

Jalankan dengan venv proyek (lifelines 0.30.0):
  ~/workspace/myeloma-tp53-class-manuscript/.venv/bin/python analysis/global-ph-test.py
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
COHORT = ROOT / "data" / "cohort" / "comm_pass_cohort.csv"
OUT = ROOT / "analysis" / "global-ph-test-results.json"

EXPECTED_SHA = "b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e"
EXPECTED_N = 905
EXPECTED_EVENTS = 177
EXPECTED_CLASSES = {"multi-hit": 27, "single-hit": 77, "wild-type": 801}
REF_HR = {"multi_hit": 2.5888328032869756, "single_hit": 1.307843663583176}
REF_PH = {
    "multi_hit": (0.16071967077981772, 0.6884947960438583),
    "single_hit": (0.014811310596701842, 0.9031352446715154),
    "age_10y": (0.361663034033406, 0.5475840765780817),
}
TOL_HR = 0.01
TOL_PH = 1e-9


def fail(msg):
    print(f"FAIL-CLOSED: {msg}", file=sys.stderr)
    sys.exit(2)


def main():
    if not COHORT.exists():
        fail(f"berkas kohort tidak ditemukan: {COHORT}")
    cohort_sha = hashlib.sha256(COHORT.read_bytes()).hexdigest()
    if cohort_sha != EXPECTED_SHA:
        fail(f"SHA kohort {cohort_sha}, diharapkan {EXPECTED_SHA}")

    df = pd.read_csv(COHORT)
    a = df[df["in_analytic"] == 1].copy()
    if len(a) != EXPECTED_N:
        fail(f"N analitik {len(a)}, diharapkan {EXPECTED_N}")
    if int(a["os_event"].sum()) != EXPECTED_EVENTS:
        fail(f"event OS {int(a['os_event'].sum())}, diharapkan {EXPECTED_EVENTS}")

    mapping = {
        "multi-hit (M1)": "multi-hit",
        "multi-hit (M2)": "multi-hit",
        "multi-hit (M3)": "multi-hit",
        "single-hit": "single-hit",
        "wild-type": "wild-type",
    }
    a["tp53_3level"] = a["tp53_class"].map(mapping)
    counts = a["tp53_3level"].value_counts().to_dict()
    for k, v in EXPECTED_CLASSES.items():
        if counts.get(k, 0) != v:
            fail(f"kelas {k}: {counts.get(k, 0)}, diharapkan {v}")

    # Rekonstruksi cox_df persis seperti analysis/02-survival-primary.py.
    cox_df = pd.DataFrame({
        "os_months": a["os_months"].values,
        "os_event": a["os_event"].values,
        "multi_hit": (a["tp53_3level"] == "multi-hit").astype(int).values,
        "single_hit": (a["tp53_3level"] == "single-hit").astype(int).values,
        "age_10y": (a["age_years"] / 10.0).values,
    })
    cph = CoxPHFitter()
    cph.fit(cox_df, duration_col="os_months", event_col="os_event")

    # Verifikasi reproduksi model terhadap output beku.
    summ = cph.summary
    for var, ref_hr in REF_HR.items():
        got_hr = float(summ.loc[var, "exp(coef)"])
        if abs(got_hr - ref_hr) > TOL_HR:
            fail(f"HR {var} {got_hr}, diharapkan {ref_hr}")

    # Uji PH per kovariat lifelines, verifikasi terhadap ph_test.csv beku.
    ph = proportional_hazard_test(cph, cox_df, time_transform="rank")
    ph_sum = ph.summary
    per_covariate = {}
    for var, (ref_t, ref_p) in REF_PH.items():
        t = float(ph_sum.loc[var, "test_statistic"])
        p = float(ph_sum.loc[var, "p"])
        if abs(t - ref_t) > TOL_PH or abs(p - ref_p) > 1e-9:
            fail(f"uji PH {var}: T={t} p={p}, diharapkan T={ref_t} p={ref_p}")
        per_covariate[var] = {"test_statistic": t, "p": p}

    # Uji global: perluasan multivariat dari rumus lifelines yang sama.
    try:
        from lifelines.statistics import TimeTransformers
    except ImportError:
        from lifelines.utils import TimeTransformers
    events = cph.event_observed
    durations = cph.durations
    weights = cph.weights
    n_deaths = int(events.sum())
    transformer = TimeTransformers().get("rank")
    times = transformer(durations, events, weights)[events.values]
    demeaned = times - times.mean()
    scaled_resids = cph.compute_residuals(cox_df, kind="scaled_schoenfeld")
    r = scaled_resids.values
    g = demeaned.values
    u = (g[:, None] * r).sum(0)
    s2 = float((g ** 2).sum())
    var_matrix = cph.variance_matrix_.values
    v = n_deaths * s2 * var_matrix
    t_global = float(u @ np.linalg.inv(v) @ u)
    p_global = float(chi2.sf(t_global, df=3))

    # Validasi silang: statistik per kovariat dari konstruksi U/V yang
    # sama harus cocok dengan lifelines (toleransi ketat).
    se2 = np.diag(var_matrix)
    for j, var in enumerate(["multi_hit", "single_hit", "age_10y"]):
        t_check = float(u[j] ** 2 / (n_deaths * se2[j] * s2))
        t_ref = per_covariate[var]["test_statistic"]
        if abs(t_check - t_ref) > 1e-9:
            fail(f"validasi silang per kovariat {var}: {t_check} vs {t_ref}")

    result = {
        "method": (
            "Global Schoenfeld test, multivariate extension of lifelines 0.30.0 "
            "proportional_hazard_test (rank time transform): U = sum of demeaned "
            "rank-time weighted scaled Schoenfeld residuals; "
            "V = n_deaths * sum((g-mean(g))^2) * variance_matrix_; "
            "T = U' V^-1 U, chi-square df 3. The n_deaths factor follows "
            "lifelines _compute_scaled_schoenfeld (r* = n_deaths * raw "
            "residuals dot variance_matrix_); the diagonal of V equals the "
            "denominator of lifelines per-covariate formula. Per-covariate "
            "statistics from the same construction reproduce lifelines "
            "exactly (see cross-check)."
        ),
        "cohort_sha256": cohort_sha,
        "n_analytic": EXPECTED_N,
        "n_os_events": n_deaths,
        "lifelines_version": "0.30.0",
        "per_covariate": per_covariate,
        "global": {
            "test_statistic": t_global,
            "df": 3,
            "p": p_global,
            "critical_value_alpha_0.05": float(chi2.ppf(0.95, df=3)),
        },
        "cross_check_max_abs_diff": max(
            abs(float(u[j] ** 2 / (n_deaths * se2[j] * s2))
                - per_covariate[var]["test_statistic"])
            for j, var in enumerate(["multi_hit", "single_hit", "age_10y"])
        ),
        "u_vector": [float(x) for x in u],
        "sum_demeaned_time_sq": s2,
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
