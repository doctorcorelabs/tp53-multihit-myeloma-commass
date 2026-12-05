#!/usr/bin/env python3
"""Preranked GSEA (MSigDB Hallmark) from DESeq2 results by TP53 class.

Worker: DEGSEA (DE/GSEA ANALYST), gelombang penuntasan final, 4 Dec 2026.
Run with the project venv python (has gseapy 1.3.2):
  ~/workspace/myeloma-double-hit-manuscript/.venv/bin/python 03-gsea.py
Inputs (this directory): de-<contrast>-primary.csv (DESeq2 tables),
  gene set file (read-only):
  ~/workspace/myeloma-double-hit-manuscript/data/raw/h.all.v2024.1.Hs.symbols.gmt
Outputs (this directory):
  - gsea-<contrast>-primary.csv  : full Hallmark table per contrast (50 sets)
  - gsea-summary.json            : key sets per contrast (P53, E2F, G2M, MYC V1/V2,
                                   OXPHOS, DNA_REPAIR, MTORC1, UPR, PROTEASOME,
                                   APOPTOSIS, PROTEIN_SECRETION)
  - gsea-<contrast>-primary/     : gseapy prerank run folders (kept for audit)

Method: gseapy.prerank, ranking statistic = DESeq2 Wald statistic ("stat"),
  genes ranked by Ensembl ID mapped to symbol; when several Ensembl IDs map
  to one symbol, keep the entry with the largest |stat| (standard dedup).
  Gene sets: MSigDB Hallmark v2024.1 (50 sets), min_size 15, max_size 500,
  permutation_num 1000, seed 42. Significance: FDR q-value < 0.05.
  A priori hypotheses (worker 09-de-tp53class.md seksi 6.4, same as F2-11):
  P53 pathway down, proliferation (E2F, G2M, MYC) up, UPR/proteasome up.
  GSEA is run on the primary design only; the 1q-adjusted and primary-BM
  sensitivity DE tables are used for a check of the key sets if the primary
  result is significant (reported in gsea-summary.json when run).

Style: 0 em dash. No statement on the use of AI.
"""
import json, os
import numpy as np
import pandas as pd
import gseapy as gp

OUT = os.path.dirname(os.path.abspath(__file__))
GMT = os.path.expanduser("~/workspace/myeloma-double-hit-manuscript/data/raw/"
                         "h.all.v2024.1.Hs.symbols.gmt")
CONTRASTS = ["multihit_vs_wildtype", "singlehit_vs_wildtype", "multihit_vs_singlehit"]
KEY_SETS = ["HALLMARK_P53_PATHWAY", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
            "HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2",
            "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_DNA_REPAIR",
            "HALLMARK_MTORC1_SIGNALING", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
            "HALLMARK_PROTEASOME", "HALLMARK_APOPTOSIS", "HALLMARK_PROTEIN_SECRETION"]

summary = {"method": "gseapy 1.3.2 prerank, Hallmark v2024.1, 50 sets, "
                     "permutation_num 1000, seed 42, min_size 15, max_size 500, "
                     "ranking = DESeq2 Wald statistic",
           "contrasts": {}}

for cn in CONTRASTS:
    df = pd.read_csv(os.path.join(OUT, "de-%s-primary.csv" % cn))
    df = df[df["gene_name"].notna() & (df["gene_name"] != "")]
    df = df.sort_values("stat", key=lambda s: s.abs(), ascending=False)
    rnk = df.drop_duplicates("gene_name").set_index("gene_name")["stat"]
    rnk = rnk.sort_values(ascending=False)
    print(cn, "ranked genes:", len(rnk), flush=True)
    res = gp.prerank(rnk=rnk, gene_sets=GMT, outdir=os.path.join(OUT, "gsea-%s-primary" % cn),
                     permutation_num=1000, seed=42, min_size=15, max_size=500,
                     no_plot=True, verbose=False)
    table = res.res2d.copy()
    table.columns = [c.strip().lower().replace(" ", "_") for c in table.columns]
    # gseapy res2d: "name" is the method label ("prerank"), "term" is the
    # gene-set name. Keep them distinct.
    table = table.rename(columns={"name": "method", "nom_p-val": "pval",
                                  "fdr_q-val": "fdr", "fwer_p-val": "fwer"})
    table = table.sort_values("fdr")
    table.to_csv(os.path.join(OUT, "gsea-%s-primary.csv" % cn), index=False)
    n_sig = int((table["fdr"] < 0.05).sum())
    n_sig_pos = int(((table["fdr"] < 0.05) & (table["nes"] > 0)).sum())
    n_sig_neg = int(((table["fdr"] < 0.05) & (table["nes"] < 0)).sum())
    key = {}
    for s in KEY_SETS:
        r = table[table["term"] == s]
        if len(r):
            r = r.iloc[0]
            key[s] = dict(nes=round(float(r["nes"]), 4),
                          pval=float(r["pval"]), fdr=float(r["fdr"]),
                          significant=bool(r["fdr"] < 0.05))
    summary["contrasts"][cn] = {
        "ranked_genes": int(len(rnk)),
        "sets_tested": int(len(table)),
        "significant_fdr_lt_0.05": n_sig,
        "significant_positive": n_sig_pos,
        "significant_negative": n_sig_neg,
        "key_sets": key}
    print(cn, "significant sets:", n_sig, "pos", n_sig_pos, "neg", n_sig_neg, flush=True)
    for s, v in key.items():
        print("  ", s, "NES", v["nes"], "FDR", round(v["fdr"], 4), flush=True)

json.dump(summary, open(os.path.join(OUT, "gsea-summary.json"), "w"), indent=2)
print("GSEA SUMMARY:", json.dumps(summary, indent=2), flush=True)
