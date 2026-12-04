#!/usr/bin/env python3
"""
09-de-tp53class.py - Differential expression per TP53 class, replacement project.

Pekerja R1-9 dari 35, tier super kompleks. Proyek pengganti: TP53 multi-hit
vs single-hit vs wild-type di myeloma CoMMpass (judul kerja: TP53 Multi-Hit
Versus Single-Hit and Wild-Type in Multiple Myeloma: A CoMMpass Prognostic
Analysis).

WHAT THIS SCRIPT DOES (GSE136337 arm, runs now, no download):
  GSE136337 has NO TP53 mutation data, so the 3-level TP53 class
  (multi-hit / single-hit / wild-type) CANNOT be built there. The only
  TP53-related grouping available is del(17p) by FISH/cytogenetics, a
  proxy for TP53 loss, not for multi-hit. This script therefore:
  1. Re-runs Worker 11 contrast C5 (del17p_only vs neither) as a CONTROL
     and checks it reproduces Worker 11's published table exactly.
  2. Computes the NEW contrast T1: del17p_any (n=18) vs neither (n=309),
     the cleanest TP53-loss proxy contrast in GSE136337. Worker 11
     computed C3 (del17p vs rest, rest includes amp1q_only) but never
     del17p_any vs neither.
  3. Computes a TP53 pathway score (mean log2 of TP53, CDKN1A, MDM2, BAX;
     BBC3 is absent from GPL27143) per sample and tests del17p_any vs
     neither with Mann-Whitney U, plus group medians and Kruskal-Wallis.
  4. Builds data/processed/09-de-tp53class-input.csv, the manuscript DE
     input: T1 validated genes, TP53 pathway hypothesis genes, 1q21
     dose-control genes and the 62 validated x1qplus-associated genes
     (both copied programmatically from the source de_input_real.csv),
     plus explicit NOT TESTABLE rows for the 3-level contrasts.
  5. Computes the PLANNED CoMMpass DE sample size from the on-disk GEQ
     manifest (859 files, 787 cases) intersected with the analytic
     cohort file. No GEQ file is downloaded here.

METHOD: identical code path to Worker 11 (analysis/11-de-analysis.py in
this repository, imported read-only): limma-style eBayes moderated t +
BH FDR, Welch t + BH FDR as validation. A gene is called validated only
if FDR < 0.05 under BOTH tests and |log2FC| >= 0.5.

CoMMpass RNA-seq arm (GATED, does not run): gene-level counts are OPEN
in GDC (859 GEQ files, 787 cases, F2-10), but 0 files are on disk and
the 3.6 GB bulk download needs user approval. See the plan in
analysis/09-de-tp53class.md section 6.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed"

MATRIX = ROOT / "data" / "validation" / "GSE136337_series_matrix.txt.gz"
W11 = ROOT / "analysis" / "11-de-output"
DE_INPUT_REAL = ROOT / "data" / "processed" / "de_input_real.csv"
GEQ_MANIFEST = ROOT / "data" / "raw" / "gdc_rna_geq_manifest.json"
COHORT = ROOT / "data" / "cohort" / "comm_pass_cohort.csv"

PATHWAY_GENES = ["TP53", "CDKN1A", "MDM2", "BAX"]
PATHWAY_ABSENT_EXPECTED = ["BBC3"]
HYPOTHESIS_GENES = ["TP53", "CDKN1A", "MDM2", "BAX", "FXR2", "HPGD"]
DOSE_GENES = ["CKS1B", "ANP32E", "MCL1", "PYGO2"]


def load_w11():
    spec = importlib.util.spec_from_file_location(
        "w11_de", ROOT / "analysis" / "11-de-analysis.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def both_validated(limma: pd.DataFrame, welch: pd.DataFrame) -> pd.DataFrame:
    m = limma.merge(
        welch[["gene", "log2FC", "P.Value_welch", "adj.P.Val_welch"]],
        on="gene", suffixes=("", "_w"))
    ok = (
        (m["adj.P.Val"] < 0.05)
        & (m["adj.P.Val_welch"] < 0.05)
        & (m["log2FC"].abs() >= 0.5)
    )
    return m[ok].sort_values("P.Value").reset_index(drop=True)


def main() -> int:
    missing = []
    if not MATRIX.exists():
        missing.append(str(MATRIX) + " (unduh seri GSE136337 dari GEO, letakkan di data/validation/)")
    for name in ("11-de-C5_del17p_only_vs_neither.csv", "11-de-welch-C5_del17p_only_vs_neither.csv"):
        if not (W11 / name).exists():
            missing.append(str(W11 / name) + " (tabel Worker 11, letakkan di analysis/11-de-output/)")
    if not GEQ_MANIFEST.exists():
        missing.append(str(GEQ_MANIFEST) + " (manifest GEQ GDC, letakkan di data/raw/)")
    if missing:
        print("FAIL-CLOSED: skrip DE butuh berkas eksternal yang belum ada di repo ini:", file=sys.stderr)
        for m in missing:
            print("  - " + m, file=sys.stderr)
        return 2
    w11 = load_w11()
    expr, pheno = w11.parse_series_matrix(str(MATRIX))
    groups = w11.build_groups(pheno)
    assert len(expr.columns) == 426, len(expr.columns)
    assert groups["group"].value_counts().to_dict() == {
        "neither": 309, "amp1q_only": 99, "del17p_only": 14, "DH": 4,
    }, groups["group"].value_counts().to_dict()

    grp = groups["group"].to_numpy()
    del17p_any = groups["del17p"].to_numpy()
    neither = grp == "neither"
    del17p_only = grp == "del17p_only"

    # --- Control: re-run Worker 11 C5 and compare with published table ---
    c5_limma, d0, s02, dft = w11.ebayes_de_two_level(
        expr, del17p_only, include=del17p_only | neither)
    c5_welch = w11.welch_de(expr, del17p_only, include=del17p_only | neither)
    c5_pub = pd.read_csv(W11 / "11-de-C5_del17p_only_vs_neither.csv")
    c5_pub_w = pd.read_csv(W11 / "11-de-welch-C5_del17p_only_vs_neither.csv")
    merged = c5_limma.merge(
        c5_pub[["gene", "log2FC", "P.Value", "adj.P.Val"]],
        on="gene", suffixes=("_run", "_pub"))
    max_dlogfc = float((merged["log2FC_run"] - merged["log2FC_pub"]).abs().max())
    max_dp = float((merged["P.Value_run"] - merged["P.Value_pub"]).abs().max())
    c5_check = {
        "n_limma_FDR_lt_0.05_run": int((c5_limma["adj.P.Val"] < 0.05).sum()),
        "n_limma_FDR_lt_0.05_pub": int((c5_pub["adj.P.Val"] < 0.05).sum()),
        "n_welch_FDR_lt_0.05_run": int((c5_welch["adj.P.Val_welch"] < 0.05).sum()),
        "n_welch_FDR_lt_0.05_pub": int((c5_pub_w["adj.P.Val_welch"] < 0.05).sum()),
        "n_both_validated_run": int(len(both_validated(c5_limma, c5_welch))),
        "max_abs_diff_log2FC_vs_pub": max_dlogfc,
        "max_abs_diff_p_vs_pub": max_dp,
        "top_up_run": str(c5_limma.sort_values("log2FC", ascending=False).iloc[0]["gene"]),
        "top_down_run": str(c5_limma.sort_values("log2FC").iloc[0]["gene"]),
    }
    assert c5_check["n_limma_FDR_lt_0.05_run"] == 27
    assert c5_check["n_welch_FDR_lt_0.05_run"] == 4
    assert c5_check["n_both_validated_run"] == 0
    assert max_dlogfc < 1e-9, max_dlogfc

    # --- NEW contrast T1: del17p_any (18) vs neither (309) ---
    inc = del17p_any | neither
    t1_limma, t1_d0, t1_s02, t1_dft = w11.ebayes_de_two_level(
        expr, del17p_any, include=inc)
    t1_welch = w11.welch_de(expr, del17p_any, include=inc)
    t1_valid = both_validated(t1_limma, t1_welch)
    t1_limma.to_csv(OUT / "09-de-T1-del17p_vs_neither-limma.csv", index=False)
    t1_welch.to_csv(OUT / "09-de-T1-del17p_vs_neither-welch.csv", index=False)
    t1 = {
        "contrast": "T1_del17p_any_vs_neither",
        "n_case": 18, "n_rest": 309, "n_genes": int(len(t1_limma)),
        "ebayes_d0": t1_d0, "ebayes_s02": t1_s02, "df_total": t1_dft,
        "n_limma_FDR_lt_0.05": int((t1_limma["adj.P.Val"] < 0.05).sum()),
        "n_limma_FDR_lt_0.05_and_abslog2FC_ge_0.5": int(
            ((t1_limma["adj.P.Val"] < 0.05)
             & (t1_limma["log2FC"].abs() >= 0.5)).sum()),
        "n_welch_FDR_lt_0.05": int((t1_welch["adj.P.Val_welch"] < 0.05).sum()),
        "n_both_FDR_lt_0.05": int(len(t1_valid)),
        "n_both_FDR_lt_0.05_and_abslog2FC_ge_0.5": int(len(t1_valid)),
        "top_up_gene": str(t1_limma.sort_values("log2FC", ascending=False).iloc[0]["gene"]),
        "top_down_gene": str(t1_limma.sort_values("log2FC").iloc[0]["gene"]),
        "top_up_log2FC": float(t1_limma.sort_values("log2FC", ascending=False).iloc[0]["log2FC"]),
        "top_down_log2FC": float(t1_limma.sort_values("log2FC").iloc[0]["log2FC"]),
    }

    # --- TP53 pathway score ---
    present = [g for g in PATHWAY_GENES if g in expr.index]
    absent = [g for g in PATHWAY_GENES + PATHWAY_ABSENT_EXPECTED
              if g not in expr.index]
    assert present == PATHWAY_GENES, present
    assert absent == PATHWAY_ABSENT_EXPECTED, absent
    score = expr.loc[present].mean(axis=0)
    score.index = expr.columns
    grp_s = pd.Series(grp, index=expr.columns)
    medians = {g: float(score[grp_s == g].median())
               for g in ["neither", "amp1q_only", "del17p_only", "DH"]}
    u, p_mw = st.mannwhitneyu(score[del17p_any], score[neither],
                              alternative="two-sided")
    kw = st.kruskal(*[score[grp_s == g] for g in
                      ["neither", "amp1q_only", "del17p_only", "DH"]])
    pathway = {
        "genes_used": present,
        "genes_absent_from_GPL27143": absent,
        "median_neither": medians["neither"],
        "median_amp1q_only": medians["amp1q_only"],
        "median_del17p_only": medians["del17p_only"],
        "median_DH": medians["DH"],
        "mannwhitney_del17p_any_vs_neither_U": float(u),
        "mannwhitney_del17p_any_vs_neither_p": float(p_mw),
        "kruskal_wallis_4groups_H": float(kw.statistic),
        "kruskal_wallis_4groups_p": float(kw.pvalue),
        "n_del17p_any": 18, "n_neither": 309,
    }

    # --- Hypothesis genes in T1 ---
    t1_merged = t1_limma.merge(
        t1_welch[["gene", "P.Value_welch", "adj.P.Val_welch"]], on="gene")
    hyp = {}
    for g in HYPOTHESIS_GENES:
        row = t1_merged[t1_merged["gene"] == g].iloc[0]
        hyp[g] = {
            "log2FC": float(row["log2FC"]),
            "p_limma": float(row["P.Value"]),
            "FDR_limma": float(row["adj.P.Val"]),
            "p_welch": float(row["P.Value_welch"]),
            "FDR_welch": float(row["adj.P.Val_welch"]),
            "validated_both": bool(
                row["adj.P.Val"] < 0.05 and row["adj.P.Val_welch"] < 0.05),
        }

    # --- Planned CoMMpass DE N: GEQ manifest x analytic cohort ---
    man = json.loads(GEQ_MANIFEST.read_text())
    hits = man["data"]["hits"]
    geq_cases = {}
    sample_types = Counter()
    for h in hits:
        for c in h.get("cases", []):
            sid = c.get("submitter_id")
            if sid:
                geq_cases.setdefault(sid, 0)
                geq_cases[sid] += 1
            for s in c.get("samples", []):
                sample_types[s.get("sample_type", "?")] += 1
    cohort = pd.read_csv(COHORT, dtype=str).fillna("")
    cohort["analytic"] = cohort["in_analytic"].astype(str).str.strip().str.lower().isin(
        ["true", "1", "yes", "t"])
    analytic = cohort[cohort["analytic"]]
    amap = dict(zip(analytic["patient_id"], analytic["tp53_class"]))
    overlap = {pid: cls for pid, cls in amap.items() if pid in geq_cases}
    by_class = Counter(overlap.values())
    multi = by_class.get("multi-hit (M1)", 0) + by_class.get("multi-hit (M2)", 0)
    plan = {
        "geq_files": len(hits),
        "geq_cases_distinct": len(geq_cases),
        "geq_cases_with_extra_aliquot": int(sum(1 for v in geq_cases.values() if v > 1)),
        "geq_total_bytes": int(sum(h.get("file_size", 0) for h in hits)),
        "sample_types_in_manifest": dict(sample_types),
        "analytic_cohort_n": int(len(analytic)),
        "analytic_with_GEQ": int(len(overlap)),
        "analytic_with_GEQ_multi_hit": int(multi),
        "analytic_with_GEQ_single_hit": int(by_class.get("single-hit", 0)),
        "analytic_with_GEQ_wild_type": int(by_class.get("wild-type", 0)),
        "analytic_with_GEQ_unknown": int(by_class.get("unknown", 0) + by_class.get("", 0)),
        "analytic_without_GEQ": int(len(analytic) - len(overlap)),
        "analytic_multi_hit_total": int((analytic["tp53_class"].str.startswith("multi-hit")).sum()),
        "analytic_single_hit_total": int((analytic["tp53_class"] == "single-hit").sum()),
        "analytic_wild_type_total": int((analytic["tp53_class"] == "wild-type").sum()),
    }

    summary = {
        "dataset": "GSE136337 (GPL27143, Affymetrix U133 Plus 2.0, CD138+-selected, log2 RMA)",
        "source_paper_pmid": 33147277,
        "n_samples_matrix": 426,
        "n_genes_tested": 17479,
        "groups": {"neither": 309, "amp1q_only": 99, "del17p_only": 14, "DH": 4,
                   "del17p_any": 18},
        "control_C5_replication": c5_check,
        "T1": t1,
        "pathway_score": pathway,
        "hypothesis_genes_T1": hyp,
        "commpass_DE_plan": plan,
    }
    (OUT / "09-de-tp53class-summary.json").write_text(
        json.dumps(summary, indent=2))

    # --- Build the manuscript DE input CSV ---
    real = pd.read_csv(DE_INPUT_REAL)
    rows = []
    for _, r in t1_valid.iterrows():
        rows.append({
            "section": "A_validated_TP53loss_T1",
            "contrast": "T1_del17p_any_vs_neither_18_vs_309",
            "gene": r["gene"],
            "log2FC_limma": r["log2FC"], "p_limma": r["P.Value"],
            "FDR_limma": r["adj.P.Val"],
            "log2FC_welch": r["log2FC_welch"], "p_welch": r["P.Value_welch"],
            "FDR_welch": r["adj.P.Val_welch"],
            "validated_both": True,
            "note": "Validated by both tests (limma FDR<0.05 and Welch "
                    "FDR<0.05) and |log2FC|>=0.5. TP53-loss proxy "
                    "(del17p by FISH/cytogenetics), NOT TP53 multi-hit.",
        })
    for g in HYPOTHESIS_GENES:
        h = hyp[g]
        rows.append({
            "section": "B_TP53_pathway_hypothesis_T1",
            "contrast": "T1_del17p_any_vs_neither_18_vs_309",
            "gene": g,
            "log2FC_limma": h["log2FC"], "p_limma": h["p_limma"],
            "FDR_limma": h["FDR_limma"],
            "log2FC_welch": h["log2FC"], "p_welch": h["p_welch"],
            "FDR_welch": h["FDR_welch"],
            "validated_both": h["validated_both"],
            "note": "TP53 pathway hypothesis gene in T1. Only FXR2 is "
                    "validated on the C3 contrast; see report section 4.",
        })
    sec_b = real[real["section"] == "B_dose_control_1q21_C4"]
    for _, r in sec_b.iterrows():
        rows.append({
            "section": "C_dose_control_1q21_C4",
            "contrast": r["contrast"], "gene": r["gene"],
            "log2FC_limma": r["log2FC_limma"], "p_limma": r["p_limma"],
            "FDR_limma": r["FDR_limma"],
            "log2FC_welch": r["log2FC_welch"], "p_welch": r["p_welch"],
            "FDR_welch": r["FDR_welch"],
            "validated_both": False,
            "note": "1q21 dose-control gene (copied from source "
                    "de_input_real.csv section B). No dose effect on "
                    "amp1q group. Do NOT cite as driver of the "
                    "62-gene signature.",
        })
    sec_a = real[real["section"] == "A_validated_x1qplus_C4"]
    for _, r in sec_a.iterrows():
        rows.append({
            "section": "D_validated_x1qplus_C4",
            "contrast": r["contrast"], "gene": r["gene"],
            "log2FC_limma": r["log2FC_limma"], "p_limma": r["p_limma"],
            "FDR_limma": r["FDR_limma"],
            "log2FC_welch": r["log2FC_welch"], "p_welch": r["p_welch"],
            "FDR_welch": r["FDR_welch"],
            "validated_both": True,
            "note": "Validated by both tests and |log2FC|>=0.5 (copied "
                    "from source de_input_real.csv section A). Call it "
                    "x1qplus-associated, NOT 1q dose effect.",
        })
    for pair in [("multi-hit_vs_single-hit", "no TP53 mutation data"),
                 ("multi-hit_vs_wild-type", "no TP53 mutation data"),
                 ("single-hit_vs_wild-type", "no TP53 mutation data")]:
        rows.append({
            "section": "E_NOT_TESTABLE_GSE136337",
            "contrast": pair[0], "gene": "NOT_TESTABLE",
            "log2FC_limma": "", "p_limma": "", "FDR_limma": "",
            "log2FC_welch": "", "p_welch": "", "FDR_welch": "",
            "validated_both": False,
            "note": "NOT TESTABLE in GSE136337: " + pair[1] +
                    ". Awaits CoMMpass RNA-seq DE (see report section 6).",
        })
    out_csv = pd.DataFrame(rows, columns=[
        "section", "contrast", "gene", "log2FC_limma", "p_limma",
        "FDR_limma", "log2FC_welch", "p_welch", "FDR_welch",
        "validated_both", "note"])
    out_csv.to_csv(OUT / "09-de-tp53class-input.csv", index=False)

    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
