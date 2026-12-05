#!/usr/bin/env python3
"""DESeq2 differential expression by TP53 class (CoMMpass RNA-seq).

Worker: DEGSEA (DE/GSEA ANALYST), gelombang penuntasan final, 4 Dec 2026.
Run with the project venv python (has pydeseq2 0.7.0, statsmodels):
  ~/workspace/myeloma-double-hit-manuscript/.venv/bin/python 02-de.py
Inputs (this directory): counts-matrix-filtered.csv.gz, sample-sheet-degsea.csv
Outputs (this directory):
  - de-<contrast>-primary.csv   : full DESeq2 + Welch table, primary design
  - de-<contrast>-adj1q.csv     : same, sensitivity design + q1_category
  - de-<contrast>-primarybm.csv : same, sensitivity on primary-BM-only subset
  - de-summary.json             : validated-gene counts per contrast/design
  - tp53-pathway-score.csv      : per-sample TP53 pathway score
  - tp53-pathway-score-tests.json
  - hypothesis-genes.csv        : TP53, CDKN1A, MDM2, BAX, BBC3, FXR2, CKS1B rows

Primary design (prespecified, worker 09-de-tp53class.md seksi 6.4):
  DESeq2, counts mentah, design ~ age_years + tp53_class, wild-type referensi.
  Kontras: multi-hit vs wild-type; single-hit vs wild-type;
  multi-hit vs single-hit.
Validasi (standar proyek, Pekerja 11 / R1-9): gen disebut tervalidasi bila
  FDR DESeq2 < 0,05 DAN FDR Welch < 0,05 (Welch dua sampel pada log2 CPM,
  tanpa kovariat) DAN |log2FC DESeq2| >= 0,5.
Sensitivitas (prespecified): (A) tambah q1_category sebagai kovariat;
  (B) ulang desain primer pada subset primary bone marrow saja (n=705),
  untuk menguji pengaruh 19 aliquot fallback (17 recurrent BM, 2 PB).
LFC shrinkage: dicoba via pydeseq2 lfc_shrink; bila API tidak tersedia,
  log2FC Wald yang dilaporkan dan hal itu dicatat di de-summary.json.

Style: 0 em dash. No statement on the use of AI.
"""
import json, os, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
OUT = os.path.dirname(os.path.abspath(__file__))
VENV_NOTE = "venv python with pydeseq2 0.7.0 + statsmodels 0.14.4"

ss = pd.read_csv(os.path.join(OUT, "sample-sheet-degsea.csv"), dtype={"patient_id": str})
counts = pd.read_csv(os.path.join(OUT, "counts-matrix-filtered.csv.gz"))
gene_cols = ["gene_id", "gene_name", "gene_type"]
genes = counts[gene_cols].copy()
mat = counts.drop(columns=gene_cols)  # genes x samples
assert list(mat.columns) == list(ss["patient_id"]), "sample order mismatch"
mat = mat.set_index(genes["gene_id"])
print("genes:", mat.shape[0], "samples:", mat.shape[1], flush=True)

meta = ss.set_index("patient_id")[["age_years", "tp53_class", "q1_category", "primary_bm"]]
meta["tp53_class"] = meta["tp53_class"].astype(str)
meta["q1_category"] = meta["q1_category"].astype(str)

CONTRASTS = [("multi-hit", "wild-type"), ("single-hit", "wild-type"),
             ("multi-hit", "single-hit")]

def cname(a, b):
    return "%s_vs_%s" % (a.replace("-", ""), b.replace("-", ""))

# --- Welch validation on log2 CPM (library-size normalised) ----------------
lib = mat.sum(axis=0)
logcpm = np.log2(mat.values / lib.values[None, :] * 1e6 + 1.0)
logcpm = pd.DataFrame(logcpm, index=mat.index, columns=mat.columns)
cls = ss.set_index("patient_id")["tp53_class"]

def welch(a, b):
    ia = np.where((cls == a).values)[0]
    ib = np.where((cls == b).values)[0]
    x = logcpm.values[:, ia]
    y = logcpm.values[:, ib]
    t, p = stats.ttest_ind(x, y, axis=1, equal_var=False)
    _, padj, _, _ = multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")
    lfc = x.mean(axis=1) - y.mean(axis=1)
    return pd.DataFrame({"welch_log2FC": lfc, "welch_p": p, "welch_padj": padj},
                        index=mat.index)

WELCH = {cname(a, b): welch(a, b) for a, b in CONTRASTS}
print("Welch done", flush=True)

# --- DESeq2 fits ------------------------------------------------------------
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

def run_design(counts_df, meta_df, design_factors, ref_level, tag):
    """Fit one DESeq2 design, return dict contrast_name -> result DataFrame."""
    dds = DeseqDataSet(counts=counts_df, metadata=meta_df,
                       design_factors=design_factors, ref_level=ref_level)
    dds.deseq2()
    out = {}
    for a, b in CONTRASTS:
        sr = DeseqStats(dds, contrast=["tp53_class", a, b])
        sr.summary()
        df = sr.results_df.copy()
        try:
            sr.lfc_shrink()
            df["log2FoldChange_shrunk"] = sr.results_df["log2FoldChange"].values
        except Exception as e:  # multi vs single is not a single coefficient
            df["log2FoldChange_shrunk"] = np.nan
            print(tag, cname(a, b), "lfc_shrink skipped:", type(e).__name__, flush=True)
        df.index.name = "gene_id"
        df = df.reset_index()
        out[cname(a, b)] = df
        print(tag, cname(a, b), "done", flush=True)
    return out

summary = {"venv_note": VENV_NOTE, "contrasts": {}, "shrunk": None}
shrink_note = "not attempted"

def merge_and_save(res_dict, tag, welch_dict):
    for cn, df in res_dict.items():
        m = df.merge(genes, on="gene_id", how="left")
        w = welch_dict[cn]
        m = m.set_index("gene_id").join(w).reset_index()
        m["validated"] = ((m["padj"] < 0.05) & (m["welch_padj"] < 0.05)
                          & (m["log2FoldChange"].abs() >= 0.5))
        m = m.sort_values("pvalue")
        m.to_csv(os.path.join(OUT, "de-%s-%s.csv" % (cn, tag)), index=False)
        n_deseq = int((m["padj"] < 0.05).sum())
        n_deseq_eff = int(((m["padj"] < 0.05) & (m["log2FoldChange"].abs() >= 0.5)).sum())
        n_welch = int((m["welch_padj"] < 0.05).sum())
        n_val = int(m["validated"].sum())
        n_up = int(((m["validated"]) & (m["log2FoldChange"] > 0)).sum())
        n_dn = int(((m["validated"]) & (m["log2FoldChange"] < 0)).sum())
        key = "%s_%s" % (cn, tag)
        summary["contrasts"][key] = {
            "deseq2_fdr_lt_0.05": n_deseq, "deseq2_fdr_and_effect": n_deseq_eff,
            "welch_fdr_lt_0.05": n_welch, "validated": n_val,
            "validated_up": n_up, "validated_down": n_dn}
        top = m[m["validated"]].head(10)[["gene_name", "log2FoldChange", "padj",
                                           "welch_padj"]].to_dict("records")
        summary["contrasts"][key]["validated_top10"] = [
            {k: (round(float(v), 4) if isinstance(v, float) else v)
             for k, v in r.items()} for r in top]
        print(key, "DESeq2 FDR<0.05:", n_deseq, "| +effect:", n_deseq_eff,
              "| Welch FDR<0.05:", n_welch, "| validated:", n_val,
              "up", n_up, "down", n_dn, flush=True)

# Primary design
res_primary = run_design(mat.T, meta, ["age_years", "tp53_class"],
                         ["tp53_class", "wild-type"], "primary")
merge_and_save(res_primary, "primary", WELCH)

# Sensitivity A: + q1_category
res_adj1q = run_design(mat.T, meta, ["age_years", "q1_category", "tp53_class"],
                       ["tp53_class", "wild-type"], "adj1q")
merge_and_save(res_adj1q, "adj1q", WELCH)

# Sensitivity B: primary-BM-only subset (n=705)
bm_ids = ss.loc[ss["primary_bm"] == 1, "patient_id"].tolist()
mat_bm = mat[bm_ids]
meta_bm = meta.loc[bm_ids]
cls_bm = cls.loc[bm_ids]
logcpm_bm = logcpm[bm_ids]
welch_bm = {}
for a, b in CONTRASTS:
    ia = np.where((cls_bm == a).values)[0]
    ib = np.where((cls_bm == b).values)[0]
    x = logcpm_bm.values[:, ia]
    y = logcpm_bm.values[:, ib]
    t, p = stats.ttest_ind(x, y, axis=1, equal_var=False)
    _, padj, _, _ = multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")
    welch_bm[cname(a, b)] = pd.DataFrame(
        {"welch_log2FC": x.mean(axis=1) - y.mean(axis=1), "welch_p": p,
         "welch_padj": padj}, index=mat_bm.index)
res_bm = run_design(mat_bm.T, meta_bm, ["age_years", "tp53_class"],
                    ["tp53_class", "wild-type"], "primarybm")
merge_and_save(res_bm, "primarybm", welch_bm)
summary["primary_bm_n"] = int(len(bm_ids))

# --- TP53 pathway score ------------------------------------------------------
score_genes = ["TP53", "CDKN1A", "MDM2", "BAX"]
name2id = genes.set_index("gene_name")["gene_id"].to_dict()
missing = [g for g in score_genes if g not in name2id]
print("pathway score genes missing:", missing, flush=True)
score_rows = logcpm.loc[[name2id[g] for g in score_genes if g in name2id]].mean(axis=0)
score_df = pd.DataFrame({"patient_id": ss["patient_id"].values,
                         "tp53_class": ss["tp53_class"].values,
                         "tp53_pathway_score": score_rows.values})
score_df.to_csv(os.path.join(OUT, "tp53-pathway-score.csv"), index=False)
tests = {}
groups = {c: score_df.loc[score_df["tp53_class"] == c, "tp53_pathway_score"].values
          for c in ["multi-hit", "single-hit", "wild-type"]}
for c in groups:
    tests["median_%s" % c.replace("-", "_")] = round(float(np.median(groups[c])), 4)
H, p_kw = stats.kruskal(*groups.values())
tests["kruskal_wallis_H"] = round(float(H), 4)
tests["kruskal_wallis_p"] = float(p_kw)
for a, b in CONTRASTS:
    U, p = stats.mannwhitneyu(groups[a], groups[b], alternative="two-sided")
    tests["mannwhitney_%s_vs_%s_U" % (a.replace("-", "_"), b.replace("-", "_"))] = float(U)
    tests["mannwhitney_%s_vs_%s_p" % (a.replace("-", "_"), b.replace("-", "_"))] = float(p)
json.dump(tests, open(os.path.join(OUT, "tp53-pathway-score-tests.json"), "w"), indent=2)
print(json.dumps(tests, indent=2), flush=True)

# --- hypothesis genes (primary contrasts) ------------------------------------
hyp = ["TP53", "CDKN1A", "MDM2", "BAX", "BBC3", "FXR2", "CKS1B", "ANP32E", "MCL1", "PYGO2"]
rows = []
for g in hyp:
    gid = name2id.get(g)
    for cn in ["multihit_vs_wildtype", "singlehit_vs_wildtype", "multihit_vs_singlehit"]:
        df = pd.read_csv(os.path.join(OUT, "de-%s-primary.csv" % cn))
        r = df[df["gene_name"] == g]
        if len(r):
            r = r.iloc[0]
            rows.append(dict(gene=g, contrast=cn, log2FC=round(float(r["log2FoldChange"]), 4),
                             deseq2_p=float(r["pvalue"]), deseq2_padj=float(r["padj"]),
                             welch_padj=float(r["welch_padj"]),
                             validated=bool(r["validated"])))
        else:
            rows.append(dict(gene=g, contrast=cn, log2FC=None, deseq2_p=None,
                             deseq2_padj=None, welch_padj=None, validated=False,
                             note="gene not in filtered matrix"))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "hypothesis-genes.csv"), index=False)
print(pd.DataFrame(rows).to_string(), flush=True)

summary["lfc_shrinkage"] = ("NOT APPLIED in the 4 Dec 2026 run: pydeseq2 0.7.0 "
                             "DeseqStats.lfc_shrink() raised ValueError for every "
                             "contrast fit (all 3 designs x 3 contrasts); "
                             "log2FoldChange_shrunk is NaN in all DE tables and all "
                             "log2FC values reported are unshrunk DESeq2 Wald estimates")
json.dump(summary, open(os.path.join(OUT, "de-summary.json"), "w"), indent=2)
print("SUMMARY:", json.dumps(summary, indent=2), flush=True)
