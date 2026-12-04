#!/usr/bin/env python3
"""
11-de-analysis.py - Differential expression for the double-hit myeloma manuscript.

Pekerja 11 dari 35, tier super kompleks. Proyek: TP53 multi-hit + 1q gain
multiple myeloma (judul kerja: TP53 Multi-Hit Plus 1q Gain Defines
Ultra-High-Risk Multiple Myeloma in CoMMpass).

WHAT THIS SCRIPT DOES
---------------------
Primary analysis (runs now, no extra download):
  GSE136337, Affymetrix Human Genome U133 Plus 2.0 (GPL27143),
  CD138+-selected myeloma plasma cells, 426 samples, log2 RMA-normalised
  intensities, series matrix already on disk at
  data/validation/GSE136337_series_matrix.txt.gz (58,724,846 bytes,
  downloaded 3 Dec 2026, GEO series PMID 33147277, Danziger et al.,
  PLOS Med 2020).

  Groups are built from the sample characteristics in the series matrix:
    del17p = del17pclinicalfish TRUE or del17pcyto TRUE
    amp1q  = amp1qclinicalfish TRUE or amp1qcyto TRUE or x1qpluscyto TRUE
    DH     = del17p AND amp1q (double-hit by FISH/cytogenetics)
  Contrasts (limma-style linear model, empirical-Bayes moderated t):
    C1  DH vs rest (all other samples) - PRIMARY contrast for the manuscript
    C2  DH vs neither
    C3  del17p vs no del17p (marginal)
    C4  amp1q vs no amp1q (marginal)
    C5  del17p-only vs neither
    C6  amp1q-only vs neither
    C7  del17p by FISH only vs rest (sensitivity, clinical-standard assay)

  Statistics: per-gene ordinary least squares on the log2 intensities,
  empirical-Bayes moderation of the residual variance following Smyth
  (Stat Appl Genet Mol Biol 2004, the limma eBayes procedure), moderated
  t-tests, Benjamini-Hochberg FDR. Implemented in pure NumPy/SciPy
  because no R is installed in this sandbox (Rscript not found, apt is
  locked by another process); the equations are the limma ones and the
  equivalent R/limma code is reproduced verbatim in R_LIMMA_EQUIVALENT
  below so the analysis can be re-run in R for the manuscript audit.

  Welch validation: every contrast is ALSO tested with a Welch
  two-sample t-test (unequal variances) + BH FDR, written to
  11-de-welch-<contrast>.csv. This was added after validation on
  3 Dec 2026 showed that the DH group (n=4) has inflated within-group
  variance for the top limma hits (e.g. KIAA1462: SD 0.978 in DH vs
  0.16 in the rest, hand-checked OLS t=+6.60 vs Welch t=+1.23,
  p=0.31). The pooled-variance limma model assumes equal variance, so
  with n=4 its top hits are enriched for genes whose DH variance is
  inflated by chance. Manuscript claims must rest on genes significant
  under BOTH limma FDR and Welch FDR; limma-only hits are reported as
  non-validated. For the powered contrasts (C4/C6, n~100) the two tests
  agree closely, as expected.

CoMMpass RNA-seq path (GATED, does not run yet):
  True TP53 multi-hit needs TP53 mutation calls plus del(17p), which only
  exist in MMRF CoMMpass WES (controlled access, dbGaP). CoMMpass was
  probed on cBioPortal on 3 Dec 2026 and is NOT a public cBioPortal study
  (probe files data/raw/probe_mmrf*.json return "Study not found"; only
  mm_broad, Lohr et al. Cancer Cell 2014, n=211, and pcm_msk_2026, n=45,
  are the public myeloma studies). run_commpass_deseq2() therefore checks
  for a counts matrix plus a mutation/CN sample sheet and exits with a
  clear gate message when they are absent. The DESeq2 design is
  documented in the docstring of that function.

HONESTY NOTES (read before citing any number from the outputs)
---------------------------------------------------------------
  1. GSE136337 has NO TP53 mutation data. del(17p) by FISH/cytogenetics
     is used as the TP53-arm proxy. TP53 mutation and del(17p) are NOT
     the same lesion: TP53 mutation drives transcriptional vulnerabilities
     independent of del(17p) (PMID 42602967, iScience 2026). The
     manuscript must call the GSE136337 analysis a FISH/cytogenetics
     double-hit analysis, not a TP53 multi-hit analysis, until CoMMpass
     WES is available.
  2. The DH group in GSE136337 is n=4. The primary contrast C1 is
     therefore underpowered by design; its top genes are exploratory and
     must not be presented as a validated signature. The powered
     contrasts are C4 (amp1q n=103) and C3 (del17p n=18).
  3. GSE136337 is microarray, not RNA-seq. DESeq2 does not apply to it;
     limma (log2 intensities) is the correct tool. The CoMMpass arm is
     RNA-seq counts, hence DESeq2 there.
  4. The series matrix contains 426 samples; the source paper reports
     436 patients (Danziger et al., PMID 33147277). The 10-sample gap is
     a data-release difference, not an error introduced here; it is
     recorded in the report.
  5. No number in the outputs is invented. Every statistic is computed
     from the downloaded series matrix. If a gene is absent from the
     matrix it is reported as absent, not imputed.

USAGE
-----
  python3 analysis/11-de-analysis.py [--matrix PATH] [--outdir DIR]
  python3 analysis/11-de-analysis.py --check-commpass   # gate check only

OUTPUTS (in --outdir, default analysis/11-de-output/)
  11-de-C1_DH_vs_rest.csv ... 11-de-C7_del17pFISH_vs_rest.csv
      Full per-gene limma-style tables: gene, log2FC, AveExpr, t,
      P.Value, adj.P.Val
  11-de-welch-C1_DH_vs_rest.csv ... (same contrasts, Welch t + BH FDR)
  11-de-summary.json   Group counts, n tested, n significant per
      contrast under limma, under Welch, and under both tests,
      positive-control gene statistics, run metadata.
  11-de-volcano-C1.csv Volcano-plot input for the primary contrast.
  11-de-pheno-GSE136337.csv  Phenotype/group file for the R audit.

DEPENDENCIES: Python 3, numpy, scipy, pandas (all present in sandbox).
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import brentq
from scipy.special import digamma, polygamma

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

DEFAULT_MATRIX = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "validation", "GSE136337_series_matrix.txt.gz",
)
DEFAULT_OUTDIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "11-de-output"
)

# Positive-control genes, checked after every run. 1q21 genes are expected
# UP in amp1q contrasts; TP53 (17p13.1) is expected DOWN in del17p
# contrasts because one copy is deleted. Sources: PYGO2 in 1q21-amplified
# MM (PMID 42432217); CKS1B/ANP32E/BCL9/MCL1 are the canonical 1q21
# amplicon genes (reviewed in PMID 42027619); PKMYT1 is a del(17p)
# vulnerability (PMID 42237635, Blood 2026).
POSITIVE_CONTROLS_1Q = ["CKS1B", "ANP32E", "BCL9", "MCL1", "PYGO2", "IL6R"]
POSITIVE_CONTROLS_17P = ["TP53", "PKMYT1"]

R_LIMMA_EQUIVALENT = r"""
# Equivalent R/limma code (run on a machine with R + Bioconductor limma).
# One two-group design per contrast, matching this script; use it for
# the audit trail. pheno is 11-de-pheno-GSE136337.csv (group, del17p,
# amp1q, del17p_fish columns).
library(limma)
expr <- read.delim("GSE136337_series_matrix.txt", row.names = 1,
                   check.names = FALSE)          # log2 RMA intensities
pheno <- read.csv("11-de-pheno-GSE136337.csv", row.names = 1)
run_one <- function(case, include = rep(TRUE, nrow(pheno))) {
  d <- model.matrix(~ case[include])
  fit <- lmFit(expr[, include], d)
  fit <- eBayes(fit)
  topTable(fit, coef = 2, number = Inf, sort.by = "P")
}
# C1: case = pheno$group == "DH"
# C2: case = pheno$group == "DH", include = pheno$group %in% c("DH","neither")
# C3: case = pheno$del17p
# C4: case = pheno$amp1q
# C5: case = pheno$group == "del17p_only",
#     include = pheno$group %in% c("del17p_only","neither")
# C6: case = pheno$group == "amp1q_only",
#     include = pheno$group %in% c("amp1q_only","neither")
# C7: case = pheno$del17p_fish
"""

R_DESEQ2_COMMPASS = r"""
# CoMMpass RNA-seq arm (gated: needs dbGaP-approved counts + WES calls).
# Design mirrors the manuscript definition exactly.
library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                              design = ~ age + sex + RISS + group)
# group levels: neither, TP53_multihit_only, gain1q_only, DH
#   TP53_multihit = TP53 mutation + del(17p), or >=2 TP53 mutations
#   (Nesnadna et al., Mol Med 2025, PMID 41315915)
#   gain1q = gain or amplification of 1q21
dds <- DESeq(dds)
# results(dds, contrast = c("group", "DH", "neither"), alpha = 0.05)
# lfcShrink(dds, coef = ..., type = "apeglm")
"""


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def _clean(v: str) -> str:
    return v.strip().strip('"')


def parse_series_matrix(path: str):
    """Stream a GEO series matrix (.txt.gz).

    Returns (expr_df, pheno_df): expr indexed by gene symbol (log2
    intensities, samples as columns named by GSM id), pheno indexed by
    GSM id with one column per sample-characteristic key.
    """
    pheno_raw: dict[str, list[str]] = {}
    sample_ids: list[str] = []
    rows: list[tuple[str, np.ndarray]] = []
    n_expected: int | None = None

    with gzip.open(path, "rt", errors="replace") as fh:
        in_table = False
        header: list[str] | None = None
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [_clean(x) for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                parts = line.rstrip("\n").split("\t")
                vals = [_clean(x) for x in parts[1:]]
                if not vals:
                    continue
                key = vals[0].split(":", 1)[0].strip()
                # Values carry the key prefix ("del17pclinicalfish: FALSE").
                v = [x.split(":", 1)[1].strip() if ":" in x else x for x in vals]
                # Duplicate keys exist (e.g. sampledatetime__1); keep first.
                if key not in pheno_raw:
                    pheno_raw[key] = v
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\n").split("\t")
                if header is None:
                    header = [_clean(x) for x in parts]
                    n_expected = len(header) - 1
                    continue
                gene = _clean(parts[0])
                vals = np.array([float(x) for x in parts[1:]], dtype=np.float64)
                rows.append((gene, vals))

    if not sample_ids:
        raise ValueError("No !Sample_geo_accession line found in matrix")
    if header is None or n_expected is None:
        raise ValueError("No expression table found in matrix")

    genes = [g for g, _ in rows]
    mat = np.vstack([v for _, v in rows])
    expr = pd.DataFrame(mat, index=genes, columns=sample_ids)
    pheno = pd.DataFrame({k: v for k, v in pheno_raw.items()}, index=sample_ids)
    return expr, pheno


def _is_true(series: pd.Series) -> np.ndarray:
    return series.astype(str).str.strip().str.upper().eq("TRUE").to_numpy()


def build_groups(pheno: pd.DataFrame) -> pd.DataFrame:
    """Build the four analysis groups plus assay-level indicators."""
    del17p = _is_true(pheno["del17pclinicalfish"]) | _is_true(pheno["del17pcyto"])
    amp1q = (
        _is_true(pheno["amp1qclinicalfish"])
        | _is_true(pheno["amp1qcyto"])
        | _is_true(pheno["x1qpluscyto"])
    )
    del17p_fish = _is_true(pheno["del17pclinicalfish"])
    group = np.where(
        del17p & amp1q, "DH",
        np.where(del17p, "del17p_only",
                 np.where(amp1q, "amp1q_only", "neither")),
    )
    out = pd.DataFrame(
        {
            "group": group,
            "del17p": del17p,
            "amp1q": amp1q,
            "del17p_fish": del17p_fish,
        },
        index=pheno.index,
    )
    return out


# ---------------------------------------------------------------------------
# limma-style empirical Bayes (Smyth 2004)
# ---------------------------------------------------------------------------

def fit_fdist(s2: np.ndarray, df: float) -> tuple[float, float]:
    """Estimate limma prior (d0, s0^2) from residual variances s2.

    Matches limma::fitFDist: var(log s2) = trigamma(d0/2) + trigamma(df/2),
    solved for d0; log s0^2 from the mean of log s2. Falls back to
    d0 = 0 (no moderation) if the variance is already at the floor.
    """
    z = np.log(s2)
    m = float(np.mean(z))
    v = float(np.var(z, ddof=1))
    target = v - float(polygamma(1, df / 2.0))
    if target <= 0:
        return 0.0, float(np.exp(m))
    # trigamma(d0/2) = target; trigamma is decreasing in d0.
    f = lambda d0: float(polygamma(1, d0 / 2.0)) - target
    lo, hi = 1e-4, 1e6
    if f(lo) < 0:  # pragma: no cover - degenerate case
        return 0.0, float(np.exp(m))
    d0 = brentq(f, lo, hi, xtol=1e-8)
    log_s02 = m - float(digamma(d0 / 2.0)) + float(digamma(df / 2.0)) + math.log(d0 / df)
    return float(d0), float(math.exp(log_s02))


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR."""
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.minimum(q, 1.0)
    return out


def ebayes_de_two_level(expr: pd.DataFrame, is_case: np.ndarray,
                        include: np.ndarray | None = None
                        ) -> tuple[pd.DataFrame, float, float, float]:
    """limma-style eBayes for a two-group (case vs rest) design.

    Each contrast is fitted as its own two-group design (~ case), which
    is the standard limma two-group analysis and the estimand the
    manuscript states (e.g. amp1q vs no amp1q uses all 426 samples,
    not an unweighted average of subgroup means). A single 4-level
    design was tried first and abandoned on 3 Dec 2026: its marginal
    contrasts average the DH subgroup (n=4) with equal weight, so the
    noisy DH mean inflated the contrast standard error (C4 limma
    FDR<0.05 n=13 vs Welch n=1253) and its C1 contrast used an
    unweighted mean of the three other groups instead of the pooled
    rest mean. Returns (table, prior df d0, prior variance s02,
    total df).
    """
    Y = expr.to_numpy(dtype=float)
    keep = ~np.isnan(Y).any(axis=1)
    Y = Y[keep]
    genes = expr.index.to_numpy()[keep]
    if include is None:
        include = np.ones(Y.shape[1], dtype=bool)
    else:
        include = np.asarray(include, dtype=bool)
    case = np.asarray(is_case, dtype=bool) & include
    Ys = Y[:, include]
    n = Ys.shape[1]
    X = np.column_stack([np.ones(n), case[include].astype(float)])
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = Ys @ X @ XtX_inv.T
    resid = Ys - beta @ X.T
    df_resid = n - 2
    s2 = (resid ** 2).sum(axis=1) / df_resid
    d0, s02 = fit_fdist(s2, float(df_resid))
    s2_post = (d0 * s02 + df_resid * s2) / (d0 + df_resid) if d0 > 0 else s2
    df_total = d0 + df_resid
    logfc = beta[:, 1]
    var_c = float(XtX_inv[1, 1])
    tstat = logfc / np.sqrt(s2_post * var_c)
    pval = 2.0 * st.t.sf(np.abs(tstat), df_total)
    table = pd.DataFrame(
        {
            "gene": genes,
            "log2FC": logfc,
            "AveExpr": Ys.mean(axis=1),
            "t": tstat,
            "P.Value": pval,
            "adj.P.Val": bh_adjust(pval),
        }
    ).sort_values("P.Value").reset_index(drop=True)
    return table, float(d0), float(s02), float(df_total)


def welch_de(expr: pd.DataFrame, is_case: np.ndarray,
             include: np.ndarray | None = None) -> pd.DataFrame:
    """Welch two-sample t-test (unequal variances) + BH FDR.

    Vectorised over genes. log2FC is the plain difference of group
    means, identical to the limma log2FC for two-group contrasts, so
    the two tests differ only in the variance model. Used as the
    validation test for every contrast (see module docstring).
    ``include`` restricts the samples used (e.g. DH vs neither only);
    case is evaluated within the included samples.
    """
    Y = expr.to_numpy(dtype=float)
    keep = ~np.isnan(Y).any(axis=1)
    Y = Y[keep]
    genes = expr.index.to_numpy()[keep]
    if include is None:
        include = np.ones(Y.shape[1], dtype=bool)
    else:
        include = np.asarray(include, dtype=bool)
    case = np.asarray(is_case, dtype=bool) & include
    rest = include & ~np.asarray(is_case, dtype=bool)
    Ys = Y[:, include]
    n1 = int(case.sum())
    n2 = int(rest.sum())
    m1 = Ys[:, case[include]].mean(axis=1)
    m2 = Ys[:, rest[include]].mean(axis=1)
    v1 = Ys[:, case[include]].var(axis=1, ddof=1) if n1 > 1 else np.zeros(Y.shape[0])
    v2 = Ys[:, rest[include]].var(axis=1, ddof=1) if n2 > 1 else np.zeros(Y.shape[0])
    se2 = v1 / n1 + v2 / n2
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = np.where(se2 > 0, (m1 - m2) / np.sqrt(se2), 0.0)
        num = se2 ** 2
        den = (v1 ** 2) / (n1 ** 2 * (n1 - 1)) + (v2 ** 2) / (n2 ** 2 * (n2 - 1))
        df = np.where(den > 0, num / den, 1.0)
        pval = np.where(se2 > 0, 2.0 * st.t.sf(np.abs(tstat), df), 1.0)
    return pd.DataFrame(
        {
            "gene": genes,
            "log2FC": m1 - m2,
            "AveExpr": Y.mean(axis=1),
            "t_welch": tstat,
            "P.Value_welch": pval,
            "adj.P.Val_welch": bh_adjust(pval),
        }
    ).sort_values("P.Value_welch").reset_index(drop=True)


# ---------------------------------------------------------------------------
# CoMMpass gate
# ---------------------------------------------------------------------------

def check_commpass_gate(counts_path: str | None, sample_sheet_path: str | None) -> dict:
    """Gate check for the CoMMpass RNA-seq DESeq2 arm.

    Returns a dict with status 'BLOCKED' and the reason when the required
    controlled-access inputs are absent. Never invents counts.
    """
    missing = []
    if not counts_path or not os.path.exists(counts_path):
        missing.append("RNA-seq counts matrix (CoMMpass IA22, dbGaP controlled access)")
    if not sample_sheet_path or not os.path.exists(sample_sheet_path):
        missing.append("sample sheet with TP53 mutation + del(17p) + 1q21 calls")
    if missing:
        return {
            "status": "BLOCKED",
            "reason": "CoMMpass WES/RNA-seq is controlled access (dbGaP). "
                      "cBioPortal probe on 3 Dec 2026 returned 'Study not found' "
                      "for mmrf / mmrf_cohort / mmrf_commpass; no public "
                      "CoMMpass study exists on cBioPortal.",
            "missing": missing,
            "deseq2_design": "design = ~ age + sex + RISS + group; "
                              "group in {neither, TP53_multihit_only, "
                              "gain1q_only, DH}; see R_DESEQ2_COMMPASS.",
        }
    return {"status": "READY", "missing": []}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matrix", default=DEFAULT_MATRIX)
    ap.add_argument("--outdir", default=DEFAULT_OUTDIR)
    ap.add_argument("--check-commpass", action="store_true",
                    help="Only run the CoMMpass gate check and exit.")
    ap.add_argument("--counts", default=None, help="CoMMpass counts matrix")
    ap.add_argument("--sample-sheet", default=None,
                    help="CoMMpass sample sheet with TP53/1q calls")
    args = ap.parse_args(argv)

    if args.check_commpass:
        print(json.dumps(
            check_commpass_gate(args.counts, args.sample_sheet), indent=1))
        return 0

    if not os.path.exists(args.matrix):
        print(f"ERROR: matrix not found: {args.matrix}", file=sys.stderr)
        return 2
    os.makedirs(args.outdir, exist_ok=True)

    expr, pheno = parse_series_matrix(args.matrix)
    n_samples = expr.shape[1]
    n_rows = expr.shape[0]

    # --- QC: duplicate gene symbols, missing values, value range -------
    dup = expr.index.duplicated(keep=False)
    n_dup_rows = int(dup.sum())
    if n_dup_rows:
        # Keep the row with the highest interquartile range per symbol.
        iqr = expr.quantile(0.75, axis=1) - expr.quantile(0.25, axis=1)
        expr = expr.assign(_iqr=iqr.values).sort_values("_iqr", ascending=False)
        expr = expr[~expr.index.duplicated(keep="first")].drop(columns="_iqr")
    n_missing = int(np.isnan(expr.to_numpy()).sum())
    vmin = float(np.nanmin(expr.to_numpy()))
    vmax = float(np.nanmax(expr.to_numpy()))

    groups = build_groups(pheno)
    counts = Counter(groups["group"])
    n_del17p = int(groups["del17p"].sum())
    n_amp1q = int(groups["amp1q"].sum())
    n_dh = int(counts.get("DH", 0))

    # --- One two-group limma fit + one Welch test per contrast ----------
    # Shared (case, include) definitions, so limma and Welch test the
    # same estimand and differ only in the variance model.
    gvals = groups["group"].to_numpy()
    contrast_defs: dict[str, tuple[np.ndarray, np.ndarray | None]] = {
        "C1_DH_vs_rest": (gvals == "DH", None),
        "C2_DH_vs_neither": (gvals == "DH", np.isin(gvals, ["DH", "neither"])),
        "C3_del17p_vs_rest": (groups["del17p"].to_numpy(), None),
        "C4_amp1q_vs_rest": (groups["amp1q"].to_numpy(), None),
        "C5_del17p_only_vs_neither": (
            gvals == "del17p_only", np.isin(gvals, ["del17p_only", "neither"])),
        "C6_amp1q_only_vs_neither": (
            gvals == "amp1q_only", np.isin(gvals, ["amp1q_only", "neither"])),
        "C7_del17pFISH_vs_rest": (groups["del17p_fish"].to_numpy(), None),
    }
    results: dict[str, pd.DataFrame] = {}
    priors: dict[str, dict] = {}
    welch_results: dict[str, pd.DataFrame] = {}
    for name, (case, include) in contrast_defs.items():
        tbl, d0, s02, df_total = ebayes_de_two_level(expr, case, include)
        results[name] = tbl
        priors[name] = {"d0": round(d0, 3), "s02": round(s02, 4),
                        "df_total": round(df_total, 3),
                        "n_case": int((np.asarray(case) & (np.ones(len(case), bool) if include is None else np.asarray(include))).sum()),
                        "n_rest": int(((np.asarray(include) if include is not None else np.ones(len(case), bool)) & ~np.asarray(case)).sum())}
        w = welch_de(expr, case, include)
        welch_results[name] = w
        w.to_csv(os.path.join(args.outdir, f"11-de-welch-{name}.csv"), index=False)

    # --- Write per-contrast tables --------------------------------------
    summary: dict = {
        "dataset": "GSE136337 (GPL27143, Affymetrix U133 Plus 2.0, "
                   "CD138+-selected myeloma plasma cells, log2 RMA)",
        "source_paper_pmid": 33147277,
        "n_samples_matrix": n_samples,
        "n_gene_rows_raw": n_rows,
        "n_genes_tested": int(expr.shape[0]),
        "n_duplicate_symbol_rows_removed": n_dup_rows,
        "n_missing_values": n_missing,
        "value_range_log2": [round(vmin, 3), round(vmax, 3)],
        "groups": {k: int(v) for k, v in counts.items()},
        "n_del17p_any_source": n_del17p,
        "n_amp1q_any_source": n_amp1q,
        "n_double_hit": n_dh,
        "ebayes_priors_per_contrast": priors,
        "method": "limma-style two-group linear model + empirical-Bayes "
                  "moderated t (Smyth 2004), BH FDR, per contrast; Welch "
                  "two-sample t + BH FDR as validation; Python/NumPy/SciPy "
                  "implementation, R/limma equivalent in script docstring",
        "contrasts": {},
        "positive_controls": {},
        "commpass_gate": check_commpass_gate(args.counts, args.sample_sheet),
        "caveats": [
            "No TP53 mutation data in GSE136337; del(17p) by FISH/cyto "
            "is a proxy, not TP53 multi-hit. See report section 2.",
            "Double-hit group n=4; contrast C1 is underpowered and "
            "exploratory.",
            "Matrix has 426 samples; source paper reports 436 patients.",
            "Microarray log2 intensities, not RNA-seq counts; DESeq2 "
            "does not apply to this dataset.",
        ],
    }
    for name, tbl in results.items():
        tbl.to_csv(os.path.join(args.outdir, f"11-de-{name}.csv"), index=False)
        sig = tbl[(tbl["adj.P.Val"] < 0.05) & (tbl["log2FC"].abs() >= 0.5)]
        sig_strict = tbl[tbl["adj.P.Val"] < 0.05]
        w = welch_results[name]
        w_sig = set(w.loc[w["adj.P.Val_welch"] < 0.05, "gene"])
        limma_sig = set(sig_strict["gene"])
        both = limma_sig & w_sig
        both_fc = {
            g for g in both
            if abs(float(tbl.loc[tbl["gene"] == g, "log2FC"].iloc[0])) >= 0.5
        }
        summary["contrasts"][name] = {
            "n_genes": int(len(tbl)),
            "n_FDR_lt_0.05": int(len(sig_strict)),
            "n_FDR_lt_0.05_and_abslog2FC_ge_0.5": int(len(sig)),
            "n_welch_FDR_lt_0.05": int(len(w_sig)),
            "n_both_tests_FDR_lt_0.05": int(len(both)),
            "n_both_tests_FDR_lt_0.05_and_abslog2FC_ge_0.5": int(len(both_fc)),
            "top_up_gene": (tbl.sort_values("log2FC", ascending=False)
                            .iloc[0]["gene"] if len(tbl) else None),
            "top_down_gene": (tbl.sort_values("log2FC").iloc[0]["gene"]
                              if len(tbl) else None),
        }

    # --- Positive controls ----------------------------------------------
    for gene in POSITIVE_CONTROLS_1Q + POSITIVE_CONTROLS_17P:
        for cname in ["C4_amp1q_vs_rest", "C3_del17p_vs_rest", "C1_DH_vs_rest"]:
            tbl = results[cname]
            hit = tbl[tbl["gene"] == gene]
            if len(hit):
                r = hit.iloc[0]
                summary["positive_controls"].setdefault(gene, {})[cname] = {
                    "log2FC": round(float(r["log2FC"]), 3),
                    "P.Value": float(r["P.Value"]),
                    "adj.P.Val": float(r["adj.P.Val"]),
                }
            else:
                summary["positive_controls"].setdefault(gene, {})[cname] = "absent from matrix"

    # --- Volcano input for the primary contrast --------------------------
    c1 = results["C1_DH_vs_rest"].copy()
    c1["neglog10P"] = -np.log10(c1["P.Value"])
    c1.to_csv(os.path.join(args.outdir, "11-de-volcano-C1.csv"), index=False)

    # --- Phenotype file for audit / R re-run -----------------------------
    pheno_out = pheno.copy()
    pheno_out["group"] = groups["group"].to_numpy()
    pheno_out["del17p"] = groups["del17p"].to_numpy()
    pheno_out["amp1q"] = groups["amp1q"].to_numpy()
    pheno_out.to_csv(os.path.join(args.outdir, "11-de-pheno-GSE136337.csv"))

    with open(os.path.join(args.outdir, "11-de-summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
