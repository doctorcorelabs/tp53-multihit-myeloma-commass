#!/usr/bin/env python3
"""
07-interaction.py - Pekerja 7 dari 35, proyek manuskrip double-hit myeloma.

INTERAKSI + R-ISS: uji interaksi TP53 multi-hit x 1q gain
(multiplicative dan additive, RERI), perbandingan C-index model
R-ISS saja vs R-ISS + double-hit, dan NRI.

Status data: DATA PASIEN CoMMpass BELUM TERSEDIA di repo saat skrip ini
ditulis (3 Desember 2026). Karena itu skrip ini bekerja dalam tiga mode:

  1. Mode template (tanpa --input): menulis template CSV input
     analysis/07-input-template.csv beserta kamus data, lalu keluar
     dengan kode 2. Tidak ada angka hasil yang dihasilkan.
  2. Mode analisis (dengan --input): membaca CSV analysis-ready dan
     menulis semua tabel, figur, dan ringkasan JSON ke --output-dir.
  3. Mode self-test (--self-test): menjalankan seluruh pipeline pada
     dataset SINTETIS berlabel jelas (seed tetap), HANYA untuk
     verifikasi kode. Angka dari mode ini BUKAN hasil penelitian dan
     TIDAK BOLEH dikutip di manuskrip.

Dependensi: hanya numpy, pandas, scipy, matplotlib (yang tersedia di
sandbox). Model Cox diimplementasikan sendiri (partial likelihood
Breslow, optimasi BFGS dengan gradien analitik) karena lifelines,
scikit-survival, dan statsmodels TIDAK tersedia di environment ini.
Standard error berasal dari invers Hessian BFGS; interval untuk RERI,
delta C-index, dan NRI memakai bootstrap percentile.

Definisi (sesuai manuscript/00-abstract.md):
  - TP53 multi-hit: mutasi TP53 + del(17p), ATAU dua mutasi TP53,
    ATAU mutasi TP53 + TP53 loss.
  - 1q gain: gain atau amplifikasi 1q21.
  - Kelompok: neither (00), TP53 only (10), 1q only (01), both (11).
  - R-ISS: I, II, III (variabel riss = 1, 2, atau 3).
  - Endpoint: PFS (pfs_time bulan, pfs_event 0/1) dan OS
    (os_time bulan, os_event 0/1).
  - Adjuster: R-ISS, usia (tahun), era terapi.

Penggunaan:
  python3 analysis/07-interaction.py
  python3 analysis/07-interaction.py --input data/cohort.csv --output-dir analysis/07-outputs
  python3 analysis/07-interaction.py --self-test --bootstrap 200 --output-dir analysis/07-outputs-selftest
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = ROOT / "analysis"
TEMPLATE_PATH = ANALYSIS_DIR / "07-input-template.csv"

# ---------------------------------------------------------------------------
# Skema input
# ---------------------------------------------------------------------------

REQUIRED_COLUMNS = [
    "patient_id",
    "tp53_multihit",
    "gain_1q",
    "riss",
    "age",
    "treatment_era",
    "pfs_time",
    "pfs_event",
    "os_time",
    "os_event",
]

TEMPLATE_COLUMNS = REQUIRED_COLUMNS + ["sex", "iss_stage", "ldh_high", "del17p", "tp53_mutation"]

SCHEMA = {
    "patient_id": "ID pasien unik (string).",
    "tp53_multihit": "0/1. 1 = mutasi TP53 + del(17p), atau dua mutasi TP53, atau mutasi TP53 + TP53 loss.",
    "gain_1q": "0/1. 1 = gain atau amplifikasi 1q21.",
    "riss": "1, 2, atau 3 (R-ISS I, II, III).",
    "age": "Usia saat diagnosis, tahun (numerik).",
    "treatment_era": "0/1. 1 = era terapi baru (definisi era ditulis di laporan; bila tidak ada, isi 0 untuk semua dan model tanpa adjuster era).",
    "pfs_time": "Waktu ke progresi atau kematian, bulan (numerik, > 0).",
    "pfs_event": "0/1. 1 = progresi atau kematian terjadi.",
    "os_time": "Waktu ke kematian, bulan (numerik, > 0).",
    "os_event": "0/1. 1 = kematian terjadi.",
    "sex": "Opsional. F/M.",
    "iss_stage": "Opsional. 1, 2, atau 3.",
    "ldh_high": "Opsional. 0/1, LDH di atas batas normal.",
    "del17p": "Opsional. 0/1, untuk audit definisi TP53 multi-hit.",
    "tp53_mutation": "Opsional. 0/1, untuk audit definisi TP53 multi-hit.",
}


def write_template(path=TEMPLATE_PATH):
    """Tulis template CSV kosong (header + 3 baris contoh PLACEHOLDER)."""
    rows = [
        {c: "" for c in TEMPLATE_COLUMNS},
        {c: "" for c in TEMPLATE_COLUMNS},
        {c: "" for c in TEMPLATE_COLUMNS},
    ]
    # Baris contoh diberi nilai PLACEHOLDER yang jelas, bukan data pasien.
    for r in rows:
        r["patient_id"] = "PLACEHOLDER"
        r["tp53_multihit"] = "PLACEHOLDER"
        r["gain_1q"] = "PLACEHOLDER"
        r["riss"] = "PLACEHOLDER"
        r["age"] = "PLACEHOLDER"
        r["treatment_era"] = "PLACEHOLDER"
        r["pfs_time"] = "PLACEHOLDER"
        r["pfs_event"] = "PLACEHOLDER"
        r["os_time"] = "PLACEHOLDER"
        r["os_event"] = "PLACEHOLDER"
    df = pd.DataFrame(rows, columns=TEMPLATE_COLUMNS)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    with open(path.with_suffix(".schema.json"), "w") as f:
        json.dump(SCHEMA, f, indent=2, ensure_ascii=False)
    return path


# ---------------------------------------------------------------------------
# Model Cox (Breslow, tanpa pustaka survival)
# ---------------------------------------------------------------------------

def _risk_sums(times, events, x, eta):
    """Suffix sums atas data yang diurutkan menaik menurut waktu.

    Mengembalikan, untuk tiap waktu unik yang memiliki event, jumlah
    risiko S0 dan jumlah tertimbang S1 pada risk set waktu itu.
    """
    order = np.argsort(times, kind="stable")
    ts = times[order]
    es = events[order]
    xs = x[order]
    ee = np.exp(eta[order])
    # suffix cumsum: posisi i memuat jumlah atas semua j dengan time >= ts[i]
    s0_suf = np.cumsum(ee[::-1])[::-1]
    s1_suf = np.cumsum((xs * ee[:, None])[::-1], axis=0)[::-1]
    ut, first = np.unique(ts, return_index=True)
    # jumlah event per waktu unik (reduceat atas data terurut waktu: O(n))
    d = np.add.reduceat(es, first).astype(float)
    return ut, first, d, s0_suf, s1_suf, order, ts, es, xs, ee


def cox_neg_loglik(beta, times, events, x):
    eta = x @ beta
    ut, first, d, s0_suf, s1_suf, order, ts, es_sorted, xs, ee = _risk_sums(times, events, x, eta)
    ev = d > 0
    # loglik = sum_event [eta_i - log S0(t_i)] ; untuk event yang tie, S0 sama
    s0_ev = s0_suf[first[ev]]
    eta_sorted = eta[order]
    ll = float(np.sum(eta_sorted[es_sorted == 1]) - np.sum(d[ev] * np.log(s0_ev)))
    return -ll


def cox_neg_grad(beta, times, events, x):
    eta = x @ beta
    ut, first, d, s0_suf, s1_suf, order, ts, es, xs, ee = _risk_sums(times, events, x, eta)
    ev = d > 0
    # grad loglik = sum_event [x_i - S1(t_i)/S0(t_i)]
    mean_risk = s1_suf[first[ev]] / s0_suf[first[ev]][:, None]
    grad_ll = np.sum(xs[es == 1], axis=0) - np.sum(d[ev][:, None] * mean_risk, axis=0)
    return -grad_ll


def fit_cox(times, events, x, names):
    """Fit Cox PH. Mengembalikan dict beta, se, hr, ci, loglik, konvergensi."""
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=int)
    x = np.asarray(x, dtype=float)
    p = x.shape[1]
    if events.sum() < 10:
        raise ValueError("Jumlah event < 10, model Cox tidak dapat di-fit.")
    res = minimize(
        cox_neg_loglik, np.zeros(p), args=(times, events, x),
        jac=cox_neg_grad, method="BFGS",
        options={"maxiter": 500, "gtol": 1e-6},
    )
    beta = res.x
    try:
        cov = res.hess_inv
        se = np.sqrt(np.maximum(np.diag(cov), 0))
    except Exception:
        se = np.full(p, np.nan)
    ll = -float(res.fun)
    out = {
        "names": list(names),
        "beta": beta,
        "se": se,
        "hr": np.exp(beta),
        "hr_lo": np.exp(beta - 1.96 * se),
        "hr_hi": np.exp(beta + 1.96 * se),
        "z": beta / np.where(se > 0, se, np.nan),
        "loglik": ll,
        "converged": bool(res.success),
        "n": int(len(times)),
        "n_events": int(events.sum()),
        "message": str(res.message),
    }
    out["p_wald"] = 2 * stats.norm.sf(np.abs(out["z"]))
    return out


def breslow_baseline(times, events, x, beta):
    """Baseline cumulative hazard H0(t) (Breslow) dan waktu event unik."""
    eta = x @ beta
    ut, first, d, s0_suf, s1_suf, *_ = _risk_sums(times, events, x, eta)
    ev = d > 0
    h0 = np.where(ev, d / np.maximum(s0_suf[first], 1e-300), 0.0)
    h0_cum = np.cumsum(h0)
    return ut, h0_cum


def predict_survival(times, events, x, beta, horizon):
    """S(horizon | x) dari model Cox yang sudah di-fit."""
    ut, h0_cum = breslow_baseline(times, events, x, beta)
    idx = np.searchsorted(ut, horizon, side="right") - 1
    h0 = h0_cum[idx] if idx >= 0 else 0.0
    return np.exp(-h0 * np.exp(x @ beta))


def harrell_c(times, events, eta):
    """Harrell C-index. eta = linear predictor (risiko lebih tinggi = waktu lebih pendek)."""
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=int)
    eta = np.asarray(eta, dtype=float)
    n = len(times)
    conc = 0.0
    comp = 0
    chunk = 500
    for i in range(0, n, chunk):
        ti = times[i:i + chunk, None]
        ei = events[i:i + chunk, None]
        tj = times[None, :]
        ej = events[None, :]
        etai = eta[i:i + chunk, None]
        etaj = eta[None, :]
        # pasangan (i event, j) dapat dibandingkan bila tj > ti
        mask = (ei == 1) & (tj > ti)
        comp += int(mask.sum())
        conc += float(np.sum(mask & (etaj < etai)))
        conc += 0.5 * float(np.sum(mask & (etaj == etai)))
    if comp == 0:
        return np.nan, 0
    return conc / comp, comp


def schoenfeld_check(times, events, x, beta, names):
    """Korelasi residual Schoenfeld dengan log waktu (uji PH, per kovariat)."""
    eta = x @ beta
    ut, first, d, s0_suf, s1_suf, order, ts, es, xs, ee = _risk_sums(times, events, x, eta)
    ev_times = ut[d > 0]
    mean_risk = s1_suf[first[d > 0]] / s0_suf[first[d > 0]][:, None]
    resid = xs[es == 1] - np.repeat(mean_risk, d[d > 0].astype(int), axis=0)
    ev_t = np.repeat(ev_times, d[d > 0].astype(int))
    rows = []
    lt = np.log(np.maximum(ev_t, 1e-9))
    for j, nm in enumerate(names):
        if resid.shape[0] < 5 or np.std(resid[:, j]) == 0:
            rows.append({"variable": nm, "rho": np.nan, "p": np.nan})
            continue
        r, p = stats.pearsonr(resid[:, j], lt)
        rows.append({"variable": nm, "rho": float(r), "p": float(p)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Desain model
# ---------------------------------------------------------------------------

def design_matrices(df):
    """Bangun matriks desain. Mengembalikan dict nama -> (X, names)."""
    riss2 = (df["riss"].values == 2).astype(float)
    riss3 = (df["riss"].values == 3).astype(float)
    age10 = df["age"].values.astype(float) / 10.0
    era = df["treatment_era"].values.astype(float)
    tp = df["tp53_multihit"].values.astype(float)
    gq = df["gain_1q"].values.astype(float)
    prod = tp * gq
    base = np.column_stack([riss2, riss3, age10, era])
    base_names = ["riss_ii", "riss_iii", "age_10y", "treatment_era"]
    main = np.column_stack([base, tp, gq])
    main_names = base_names + ["tp53_multihit", "gain_1q"]
    inter = np.column_stack([main, prod])
    inter_names = main_names + ["tp53_x_1q"]
    # model empat kelompok: referensi neither
    g10 = ((tp == 1) & (gq == 0)).astype(float)
    g01 = ((tp == 0) & (gq == 1)).astype(float)
    g11 = ((tp == 1) & (gq == 1)).astype(float)
    four = np.column_stack([base, g10, g01, g11])
    four_names = base_names + ["tp53_only", "gain1q_only", "both"]
    return {
        "base_riss": (base, base_names),
        "main": (main, main_names),
        "interaction": (inter, inter_names),
        "four_group": (four, four_names),
    }


def coef_table(fit, model, endpoint):
    df = pd.DataFrame({
        "endpoint": endpoint,
        "model": model,
        "variable": fit["names"],
        "beta": fit["beta"],
        "se": fit["se"],
        "hr": fit["hr"],
        "hr_lo95": fit["hr_lo"],
        "hr_hi95": fit["hr_hi"],
        "z": fit["z"],
        "p_wald": fit["p_wald"],
        "loglik": fit["loglik"],
        "n": fit["n"],
        "n_events": fit["n_events"],
        "converged": fit["converged"],
    })
    return df


def additive_from_four(fit_four):
    """RERI, AP, S dari HR empat kelompok (referensi: neither)."""
    idx = {nm: i for i, nm in enumerate(fit_four["names"])}
    hr10 = fit_four["hr"][idx["tp53_only"]]
    hr01 = fit_four["hr"][idx["gain1q_only"]]
    hr11 = fit_four["hr"][idx["both"]]
    reri = hr11 - hr10 - hr01 + 1.0
    ap = reri / hr11 if hr11 != 0 else np.nan
    denom = (hr10 - 1) + (hr01 - 1)
    s = (hr11 - 1) / denom if denom > 0 else np.nan
    return {"hr10": hr10, "hr01": hr01, "hr11": hr11,
            "reri": reri, "ap": ap, "s": s}


# ---------------------------------------------------------------------------
# NRI dan IDI pada horizon tetap
# ---------------------------------------------------------------------------

def nri_at_horizon(times, events, x_old, beta_old, x_new, beta_new, horizon, cuts):
    """NRI berbasis kategori dan category-free, plus IDI.

    Status di horizon: event bila event terjadi pada/ sebelum horizon;
    non-event bila waktu observasi > horizon; tersensor sebelum horizon
    dikeluarkan dan dihitung.
    """
    risk_old = 1.0 - predict_survival(times, events, x_old, beta_old, horizon)
    risk_new = 1.0 - predict_survival(times, events, x_new, beta_new, horizon)
    is_event = (events == 1) & (times <= horizon)
    is_nonevent = times > horizon
    excluded = (~is_event) & (~is_nonevent)
    cat_old = np.digitize(risk_old, cuts)
    cat_new = np.digitize(risk_new, cuts)
    up = cat_new > cat_old
    down = cat_new < cat_old
    out = {"horizon_months": horizon, "n_event": int(is_event.sum()),
           "n_nonevent": int(is_nonevent.sum()), "n_excluded_censored": int(excluded.sum())}
    # category-based
    if is_event.sum() > 0:
        out["nri_event_cat"] = float(np.mean(up[is_event]) - np.mean(down[is_event]))
    else:
        out["nri_event_cat"] = np.nan
    if is_nonevent.sum() > 0:
        out["nri_nonevent_cat"] = float(np.mean(down[is_nonevent]) - np.mean(up[is_nonevent]))
    else:
        out["nri_nonevent_cat"] = np.nan
    out["nri_cat"] = out["nri_event_cat"] + out["nri_nonevent_cat"]
    # category-free
    up_cf = risk_new > risk_old
    down_cf = risk_new < risk_old
    out["nri_event_cf"] = float(np.mean(up_cf[is_event]) - np.mean(down_cf[is_event])) if is_event.sum() > 0 else np.nan
    out["nri_nonevent_cf"] = float(np.mean(down_cf[is_nonevent]) - np.mean(up_cf[is_nonevent])) if is_nonevent.sum() > 0 else np.nan
    out["nri_cf"] = out["nri_event_cf"] + out["nri_nonevent_cf"]
    # IDI
    if is_event.sum() > 0 and is_nonevent.sum() > 0:
        out["idi"] = float((np.mean(risk_new[is_event]) - np.mean(risk_old[is_event]))
                           - (np.mean(risk_new[is_nonevent]) - np.mean(risk_old[is_nonevent])))
    else:
        out["idi"] = np.nan
    return out


# ---------------------------------------------------------------------------
# Analisis utama per endpoint
# ---------------------------------------------------------------------------

def analyse_endpoint(df, time_col, event_col, endpoint, horizon, cuts, n_boot, rng):
    times = df[time_col].values.astype(float)
    events = df[event_col].values.astype(int)
    mats = design_matrices(df)
    results = {}
    coefs = []
    fits = {}
    for key in ["base_riss", "main", "interaction", "four_group"]:
        x, names = mats[key]
        fit = fit_cox(times, events, x, names)
        fits[key] = fit
        coefs.append(coef_table(fit, key, endpoint))
    # uji multiplicative: produk pada model interaction + LRT vs main
    inter = fits["interaction"]
    i_prod = inter["names"].index("tp53_x_1q")
    lrt_stat = 2 * (inter["loglik"] - fits["main"]["loglik"])
    lrt_p = float(stats.chi2.sf(lrt_stat, 1)) if lrt_stat >= 0 else np.nan
    mult = {
        "endpoint": endpoint,
        "hr_interaction": float(inter["hr"][i_prod]),
        "hr_lo95": float(inter["hr_lo"][i_prod]),
        "hr_hi95": float(inter["hr_hi"][i_prod]),
        "beta": float(inter["beta"][i_prod]),
        "se": float(inter["se"][i_prod]),
        "p_wald": float(inter["p_wald"][i_prod]),
        "lrt_stat": float(lrt_stat),
        "lrt_p": lrt_p,
        "loglik_main": fits["main"]["loglik"],
        "loglik_interaction": inter["loglik"],
    }
    # additive dari four-group
    add = additive_from_four(fits["four_group"])
    add_row = {"endpoint": endpoint, **add,
               "reri_lo95": np.nan, "reri_hi95": np.nan,
               "ap_lo95": np.nan, "ap_hi95": np.nan,
               "s_lo95": np.nan, "s_hi95": np.nan}
    # C-index: base R-ISS vs base + double-hit (main) vs + interaksi
    c_rows = []
    for key, label in [("base_riss", "R-ISS only"),
                       ("main", "R-ISS + TP53 multi-hit + 1q gain"),
                       ("interaction", "R-ISS + TP53 multi-hit + 1q gain + interaction")]:
        x, names = mats[key]
        c, comp = harrell_c(times, events, x @ fits[key]["beta"])
        c_rows.append({"endpoint": endpoint, "model": label, "c_index": float(c),
                       "n_comparable_pairs": int(comp)})
    c_df = pd.DataFrame(c_rows)
    delta_c = float(c_df.loc[1, "c_index"] - c_df.loc[0, "c_index"])
    delta_c_int = float(c_df.loc[2, "c_index"] - c_df.loc[0, "c_index"])
    # NRI: base vs augmented (main)
    nri = nri_at_horizon(times, events, mats["base_riss"][0], fits["base_riss"]["beta"],
                         mats["main"][0], fits["main"]["beta"], horizon, cuts)
    nri["endpoint"] = endpoint
    nri["comparison"] = "R-ISS only vs R-ISS + TP53 multi-hit + 1q gain"
    nri["nri_cat_lo95"] = np.nan
    nri["nri_cat_hi95"] = np.nan
    nri["nri_cf_lo95"] = np.nan
    nri["nri_cf_hi95"] = np.nan
    nri["idi_lo95"] = np.nan
    nri["idi_hi95"] = np.nan
    # PH check pada model interaction
    ph = schoenfeld_check(times, events, mats["interaction"][0],
                          fits["interaction"]["beta"], mats["interaction"][1])
    ph["endpoint"] = endpoint
    ph["model"] = "interaction"
    # Bootstrap (paired resampling): RERI, delta C, NRI
    boot_rows = []
    n_fail = 0
    if n_boot and n_boot > 0:
        n = len(df)
        for b in range(n_boot):
            idx = rng.integers(0, n, size=n)
            dbs = df.iloc[idx].reset_index(drop=True)
            try:
                mats_b = design_matrices(dbs)
                tb = dbs[time_col].values.astype(float)
                eb = dbs[event_col].values.astype(int)
                fit4_b = fit_cox(tb, eb, mats_b["four_group"][0], mats_b["four_group"][1])
                add_b = additive_from_four(fit4_b)
                fit0_b = fit_cox(tb, eb, mats_b["base_riss"][0], mats_b["base_riss"][1])
                fit1_b = fit_cox(tb, eb, mats_b["main"][0], mats_b["main"][1])
                c0_b, _ = harrell_c(tb, eb, mats_b["base_riss"][0] @ fit0_b["beta"])
                c1_b, _ = harrell_c(tb, eb, mats_b["main"][0] @ fit1_b["beta"])
                nri_b = nri_at_horizon(tb, eb, mats_b["base_riss"][0], fit0_b["beta"],
                                       mats_b["main"][0], fit1_b["beta"], horizon, cuts)
                boot_rows.append({"reri": add_b["reri"], "ap": add_b["ap"], "s": add_b["s"],
                                  "delta_c": c1_b - c0_b,
                                  "nri_cat": nri_b["nri_cat"], "nri_cf": nri_b["nri_cf"],
                                  "idi": nri_b["idi"]})
            except Exception:
                n_fail += 1
                continue
    if boot_rows:
        bdf = pd.DataFrame(boot_rows)
        for col, lo, hi in [("reri", "reri_lo95", "reri_hi95"),
                            ("ap", "ap_lo95", "ap_hi95"),
                            ("s", "s_lo95", "s_hi95")]:
            add_row[lo] = float(bdf[col].quantile(0.025))
            add_row[hi] = float(bdf[col].quantile(0.975))
        # delta C: CI bootstrap hanya untuk selisih C-index (paired),
        # bukan untuk C-index absolut.
        c_df["delta_c_vs_riss_only"] = [0.0, delta_c, delta_c_int]
        c_df["delta_c_lo95"] = [np.nan, float(bdf["delta_c"].quantile(0.025)), np.nan]
        c_df["delta_c_hi95"] = [np.nan, float(bdf["delta_c"].quantile(0.975)), np.nan]
        nri["nri_cat_lo95"] = float(bdf["nri_cat"].quantile(0.025))
        nri["nri_cat_hi95"] = float(bdf["nri_cat"].quantile(0.975))
        nri["nri_cf_lo95"] = float(bdf["nri_cf"].quantile(0.025))
        nri["nri_cf_hi95"] = float(bdf["nri_cf"].quantile(0.975))
        nri["idi_lo95"] = float(bdf["idi"].quantile(0.025))
        nri["idi_hi95"] = float(bdf["idi"].quantile(0.975))
    else:
        c_df["delta_c_vs_riss_only"] = [0.0, delta_c, delta_c_int]
        c_df["delta_c_lo95"] = np.nan
        c_df["delta_c_hi95"] = np.nan
    results = {
        "coefs": pd.concat(coefs, ignore_index=True),
        "multiplicative": pd.DataFrame([mult]),
        "additive": pd.DataFrame([add_row]),
        "cindex": c_df,
        "nri": pd.DataFrame([nri]),
        "ph": ph,
        "n_bootstrap_ok": len(boot_rows),
        "n_bootstrap_fail": n_fail,
    }
    return results


# ---------------------------------------------------------------------------
# Ringkasan kohort
# ---------------------------------------------------------------------------

def cohort_summary(df):
    tp = df["tp53_multihit"].values.astype(int)
    gq = df["gain_1q"].values.astype(int)
    groups = {
        "neither (TP53 0, 1q 0)": int(((tp == 0) & (gq == 0)).sum()),
        "TP53 multi-hit only": int(((tp == 1) & (gq == 0)).sum()),
        "1q gain only": int(((tp == 0) & (gq == 1)).sum()),
        "both (double-hit)": int(((tp == 1) & (gq == 1)).sum()),
    }
    rows = [{"group": k, "n": v, "pct": 100.0 * v / max(len(df), 1)} for k, v in groups.items()]
    s = pd.DataFrame(rows)
    s.loc[len(s)] = {"group": "TOTAL", "n": int(len(df)), "pct": 100.0}
    for ep, tc, ec in [("PFS", "pfs_time", "pfs_event"), ("OS", "os_time", "os_event")]:
        s.loc[len(s)] = {"group": f"events {ep}", "n": int(df[ec].sum()),
                         "pct": 100.0 * float(df[ec].mean())}
        # Bukan median follow-up (yang benar memakai reverse Kaplan-Meier).
        # Ini median waktu observasi mentah, hanya untuk cek kewarasan.
        s.loc[len(s)] = {"group": f"median observed time {ep} (months, raw, not follow-up)",
                         "n": int(np.nanmedian(df[tc].values)), "pct": np.nan}
    return s


def validate(df):
    errors = []
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        errors.append(f"Kolom wajib hilang: {missing}")
        return errors
    if not df["tp53_multihit"].dropna().isin([0, 1]).all():
        errors.append("tp53_multihit harus 0/1.")
    if not df["gain_1q"].dropna().isin([0, 1]).all():
        errors.append("gain_1q harus 0/1.")
    if not df["riss"].dropna().isin([1, 2, 3]).all():
        errors.append("riss harus 1, 2, atau 3.")
    for c in ["pfs_time", "os_time"]:
        if (df[c].dropna() <= 0).any():
            errors.append(f"{c} harus > 0.")
    for c in ["pfs_event", "os_event"]:
        if not df[c].dropna().isin([0, 1]).all():
            errors.append(f"{c} harus 0/1.")
    n_both = int(((df["tp53_multihit"] == 1) & (df["gain_1q"] == 1)).sum())
    n_both_ev = int(df.loc[(df["tp53_multihit"] == 1) & (df["gain_1q"] == 1), "os_event"].sum())
    if n_both < 20:
        errors.append(f"PERINGATAN: kelompok both hanya n={n_both} (< 20). "
                      "Estimasi interaksi akan tidak stabil; laporkan sebagai eksploratori.")
    if n_both_ev < 10:
        errors.append(f"PERINGATAN: event OS pada kelompok both hanya {n_both_ev} (< 10). "
                      "HR both dan RERI tidak dapat diinterpretasi tegas.")
    return errors


# ---------------------------------------------------------------------------
# Self-test sintetis (verifikasi kode saja, BUKAN hasil)
# ---------------------------------------------------------------------------

def make_synthetic(n=800, seed=20261203):
    rng = np.random.default_rng(seed)
    age = np.clip(rng.normal(65, 10, n), 35, 90)
    riss = rng.choice([1, 2, 3], size=n, p=[0.25, 0.50, 0.25])
    era = rng.integers(0, 2, size=n)
    tp = (rng.random(n) < 0.08).astype(int)
    gq_prob = np.where(tp == 1, 0.50, 0.37)
    gq = (rng.random(n) < gq_prob).astype(int)
    # hazard sintetis (nilai ini HANYA untuk uji kode, bukan estimasi nyata)
    lp_pfs = (0.59 * tp + 0.34 * gq + 0.47 * tp * gq
              + 0.41 * (riss == 2) + 0.79 * (riss == 3)
              + 0.14 * (age - 65) / 10 - 0.10 * era)
    lp_os = (0.69 * tp + 0.41 * gq + 0.55 * tp * gq
             + 0.47 * (riss == 2) + 0.92 * (riss == 3)
             + 0.18 * (age - 65) / 10 - 0.10 * era)
    u = rng.random(n)
    pfs_time = (-np.log(u) / (np.exp(lp_pfs) * 0.022))
    u2 = rng.random(n)
    os_time = (-np.log(u2) / (np.exp(lp_os) * 0.011))
    os_time = np.maximum(os_time, pfs_time * 0.5)
    cens_pfs = rng.uniform(12, 72, n)
    cens_os = rng.uniform(12, 84, n)
    pfs_event = (pfs_time <= cens_pfs).astype(int)
    os_event = (os_time <= cens_os).astype(int)
    pfs_time = np.maximum(np.minimum(pfs_time, cens_pfs), 0.1)
    os_time = np.maximum(np.minimum(os_time, cens_os), 0.1)
    return pd.DataFrame({
        "patient_id": [f"SYN-{i:04d}" for i in range(n)],
        "tp53_multihit": tp, "gain_1q": gq, "riss": riss,
        "age": np.round(age, 1), "treatment_era": era,
        "pfs_time": np.round(pfs_time, 1), "pfs_event": pfs_event,
        "os_time": np.round(os_time, 1), "os_event": os_event,
    })


# ---------------------------------------------------------------------------
# Figur
# ---------------------------------------------------------------------------

def fig_forest(four_pfs, four_os, additive, path, synthetic=False):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    for ax, row, title in [
        (axes[0], four_pfs, "PFS: HR vs neither"),
        (axes[1], four_os, "OS: HR vs neither"),
    ]:
        labels = ["TP53 only", "1q only", "Both"]
        hrs = [row["hr10"], row["hr01"], row["hr11"]]
        # CI empat kelompok tidak disimpan di tabel additive; pakai HR saja
        # dengan garis referensi. CI lengkap ada di tabel koefisien.
        y = np.arange(len(labels))
        ax.scatter(hrs, y, s=70, color="#1f4e79", zorder=3)
        ax.axvline(1.0, color="grey", linestyle="--", linewidth=1)
        ax.set_yticks(y)
        ax.set_yticklabels(labels)
        ax.set_xlabel("Adjusted HR (log scale)")
        ax.set_xscale("log")
        ax.set_title(title)
        ax.invert_yaxis()
        for yi, h in zip(y, hrs):
            ax.text(h * 1.08, yi, f"HR {h:.2f}", va="center", fontsize=9)
    if synthetic:
        fig.suptitle("SYNTHETIC DATA - CODE VERIFICATION ONLY, NOT RESULTS", fontsize=10, color="red")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_cindex(cindex_df, path, synthetic=False):
    fig, ax = plt.subplots(figsize=(7, 4.2))
    sub = cindex_df.copy()
    labels = ["R-ISS only", "R-ISS + TP53\n+ 1q", "R-ISS + TP53\n+ 1q + interaction"]
    for ep, marker in [("PFS", "o"), ("OS", "s")]:
        d = sub[sub["endpoint"] == ep]
        ax.plot(labels, d["c_index"].values, marker=marker, label=ep)
    ax.set_ylim(0.5, 1.0)
    ax.set_ylabel("Harrell C-index")
    ax.set_title("C-index: R-ISS only vs R-ISS + double-hit")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    if synthetic:
        fig.suptitle("SYNTHETIC DATA - CODE VERIFICATION ONLY, NOT RESULTS", fontsize=10, color="red")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description="Interaksi TP53 multi-hit x 1q gain + R-ISS (double-hit myeloma).")
    ap.add_argument("--input", default=None, help="CSV analysis-ready (lihat 07-input-template.csv).")
    ap.add_argument("--output-dir", default=None, help="Folder output. Default: analysis/07-outputs.")
    ap.add_argument("--bootstrap", type=int, default=500, help="Jumlah resampel bootstrap (0 = tanpa bootstrap).")
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--self-test", action="store_true", help="Jalankan pada data SINTETIS (verifikasi kode saja).")
    ap.add_argument("--nri-horizon-pfs", type=float, default=24.0)
    ap.add_argument("--nri-horizon-os", type=float, default=36.0)
    args = ap.parse_args(argv)
    rng = np.random.default_rng(args.seed)
    out_dir = Path(args.output_dir) if args.output_dir else ANALYSIS_DIR / "07-outputs"
    out_dir.mkdir(parents=True, exist_ok=True)

    synthetic = False
    if args.self_test:
        synthetic = True
        df = make_synthetic(seed=args.seed)
        print("SELF-TEST: data SINTETIS (n=%d, seed %d). Angka BUKAN hasil penelitian." % (len(df), args.seed))
    elif args.input is None:
        tpl = write_template()
        print("DATA BELUM TERSEDIA: tidak ada --input dan tidak ada --self-test.")
        print(f"Template input ditulis ke: {tpl}")
        print("Kamus data: 07-input-template.schema.json")
        print("Isi template dengan data CoMMpass analysis-ready, lalu jalankan lagi dengan --input.")
        return 2
    else:
        df = pd.read_csv(args.input)
        for c in REQUIRED_COLUMNS:
            if c in df.columns and df[c].astype(str).str.strip().eq("PLACEHOLDER").any():
                print(f"ERROR: kolom {c} masih berisi PLACEHOLDER. Isi dengan data nyata.")
                return 2
    df = df.dropna(subset=REQUIRED_COLUMNS)
    problems = validate(df)
    for p in problems:
        print(p if p.startswith("PERINGATAN") else "ERROR: " + p)
    if any(not p.startswith("PERINGATAN") for p in problems):
        return 2

    summary = cohort_summary(df)
    summary.to_csv(out_dir / "07_cohort_summary.csv", index=False)
    all_coefs, mults, adds, cidx, nris, phs = [], [], [], [], [], []
    for endpoint, tc, ec, horizon, cuts in [
        ("PFS", "pfs_time", "pfs_event", args.nri_horizon_pfs, [0.30, 0.60]),
        ("OS", "os_time", "os_event", args.nri_horizon_os, [0.20, 0.40]),
    ]:
        print(f"Analisis {endpoint} ...")
        res = analyse_endpoint(df, tc, ec, endpoint, horizon, cuts, args.bootstrap, rng)
        all_coefs.append(res["coefs"])
        mults.append(res["multiplicative"])
        adds.append(res["additive"])
        cidx.append(res["cindex"])
        nris.append(res["nri"])
        phs.append(res["ph"])
        print(f"  bootstrap OK {res['n_bootstrap_ok']}, gagal {res['n_bootstrap_fail']}")
    pd.concat(all_coefs).to_csv(out_dir / "07_coefficients.csv", index=False)
    pd.concat(mults).to_csv(out_dir / "07_interaction_multiplicative.csv", index=False)
    pd.concat(adds).to_csv(out_dir / "07_additive_interaction.csv", index=False)
    pd.concat(cidx).to_csv(out_dir / "07_cindex.csv", index=False)
    pd.concat(nris).to_csv(out_dir / "07_nri.csv", index=False)
    pd.concat(phs).to_csv(out_dir / "07_ph_check.csv", index=False)
    add_df = pd.concat(adds)
    fig_forest(add_df[add_df["endpoint"] == "PFS"].iloc[0],
               add_df[add_df["endpoint"] == "OS"].iloc[0],
               add_df, out_dir / "07_fig_forest.png", synthetic=synthetic)
    fig_cindex(pd.concat(cidx), out_dir / "07_fig_cindex.png", synthetic=synthetic)
    run = {
        "synthetic": synthetic,
        "n": int(len(df)),
        "n_tp53_multihit": int(df["tp53_multihit"].sum()),
        "n_gain_1q": int(df["gain_1q"].sum()),
        "n_both": int(((df["tp53_multihit"] == 1) & (df["gain_1q"] == 1)).sum()),
        "bootstrap": int(args.bootstrap),
        "seed": int(args.seed),
        "nri_horizon_pfs_months": args.nri_horizon_pfs,
        "nri_horizon_os_months": args.nri_horizon_os,
        "problems": problems,
        "outputs": sorted(p.name for p in out_dir.iterdir()),
    }
    with open(out_dir / "07_run_summary.json", "w") as f:
        json.dump(run, f, indent=2)
    if synthetic:
        with open(out_dir / "SYNTHETIC_WARNING.txt", "w") as f:
            f.write("PERINGATAN: semua angka di folder ini berasal dari data SINTETIS\n"
                    "untuk verifikasi kode saja. JANGAN dikutip di manuskrip.\n")
    print(f"Selesai. Output di: {out_dir}")
    if synthetic:
        print("INGAT: output ini SINTETIS, bukan hasil penelitian.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
