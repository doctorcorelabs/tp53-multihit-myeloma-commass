# Figure 9 caption

## Status: REAL DATA (CoMMpass RNA-seq, N = 724)

Figure 9 was built on 2026-12-05 by Pekerja GSEA-PLOT from the real
CoMMpass GSEA run (gseapy 1.3.2 prerank, MSigDB Hallmark v2024.1,
analysis/degsea/). It replaces nothing: fig1-fig7 and the DepMap figure
are untouched. The old GSE136337 proxy GSEA
(analysis/10-gsea-tp53class-summary.csv, 10-gsea-tp53class.md) was NOT
used; that proxy run had P53 failing in all contrasts and must not be
cited for this figure.

## Caption

**Figure 9. GSEA: P53 pathway down, proliferation up (CoMMpass RNA-seq,
N = 724).** (A) Running enrichment score for HALLMARK_P53_PATHWAY in
three contrasts (multi-hit vs wild-type, single-hit vs wild-type,
multi-hit vs single-hit); ticks mark member genes, dots mark the
enrichment score. Multi-hit vs wild-type: ES -0.40, NES -1.75,
FDR 0.001. Single-hit vs wild-type: ES -0.37, NES -1.64, FDR 0.007.
Multi-hit vs single-hit: ES -0.35, NES -1.56, FDR 0.019. (B) Normalized
enrichment score for proliferation gene sets E2F targets, G2M
checkpoint and MYC targets V1: multi-hit vs wild-type 3.80, 3.51, 3.17;
single-hit vs wild-type 3.56, 3.31, 2.94; multi-hit vs single-hit 2.67,
2.52, 2.31; all FDR q < 0.001. Preranked GSEA (gseapy 1.3.2), MSigDB
Hallmark v2024.1, 50 sets, ranking DESeq2 Wald statistic, 43,556 ranked
genes, seed 42. CoMMpass RNA-seq N = 724 (multi-hit 22, single-hit 64,
wild-type 638).

## Verification (script fails hard on any mismatch)

- Ranked lists: gsea-<contrast>-primary/prerank_data.rnk, 43,556 genes
  each, cross-checked gene-for-gene and stat-for-stat (max diff 0.00e+00)
  against a rebuild from de-<contrast>-primary.csv using the 03-gsea.py
  dedup rule (largest |stat| per symbol).
- P53 members in ranked list: 198 of 200 GMT genes, all three contrasts.
- Recomputed weighted (p = 1) running ES matches the gseapy table to
  3.6e-13 or better: -0.397057, -0.370839, -0.346153.
- Leading edge verified three ways per contrast: tag count 62 / 71 / 51,
  gene fraction 14.52% / 17.50% / 14.76%, and the leading-edge gene set
  identical to the CSV lead_genes column.
- All 12 NES values (P53, E2F, G2M, MYC V1 x 3 contrasts) match
  gsea-summary.json to 4 decimals.

## Technical details

- File: `figures/fig9-gsea.png`, 4050 x 1920 px, 300 dpi, SHA256
  9e39d0d6dd47b23960c7a231d4d349aaf05c4de077d969a5054548e2231adada
- Script: `figures/fig9-gsea.py` (matplotlib, venv python with
  gseapy 1.3.2); rerun reproduces the PNG (same inputs, same code);
  the script exits 2 on any verification failure and writes no figure).
- Inputs: `analysis/degsea/gsea-*-primary.csv`,
  `analysis/degsea/gsea-*-primary/prerank_data.rnk`,
  `analysis/degsea/de-*-primary.csv`,
  `~/workspace/myeloma-double-hit-manuscript/data/raw/h.all.v2024.1.Hs.symbols.gmt`
- Style: 0 em dash throughout; no statement on the use of AI in the figure.
