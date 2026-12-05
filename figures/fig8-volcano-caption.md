# Figure 8 caption

## Status: REAL DATA (CoMMpass RNA-seq, N = 724)

Figure 8 was built on 2026-12-05 from the real DESeq2 output tables
of the DEGSEA worker (completion wave, 2026-12-04). No synthetic values.

## Caption

**Figure 8. Volcano plots of differential expression by TP53 class
(CoMMpass RNA-seq, N = 724).** (A) Multi-hit vs wild-type (n = 22 vs
638). (B) Single-hit vs wild-type (n = 64 vs 638). x = log2 fold
change (DESeq2 Wald estimate, unshrunk); y = -log10 FDR (DESeq2).
Dashed lines mark |log2FC| = 0.5 and FDR = 0.05. Validated genes
(red, up; blue, down) pass FDR < 0.05 in DESeq2 and in Welch with
|log2FC| >= 0.5: 726 in panel A (265 up, 461 down) and 385 in panel B
(139 up, 246 down). Grey points are not validated. Labels show the
top 5 validated up-regulated and top 5 validated down-regulated genes
by FDR per panel, plus FXR2 in both panels (validated in both
contrasts vs wild-type: log2FC -0.90 in multi-hit, -0.53 in
single-hit), the one gene replicating the GSE136337 validated signal.

## How this figure was built

1. Inputs (unchanged worker outputs):
   - `analysis/degsea/de-multihit_vs_wildtype-primary.csv`
   - `analysis/degsea/de-singlehit_vs_wildtype-primary.csv`
   - 44,068 genes each; model DESeq2 `~ age + tp53_class`.
2. Renderer: `python3 figures/fig8-volcano.py`, matplotlib, 300 dpi.
   The script asserts the validated counts against
   `analysis/degsea/de-summary.json` (726/385) and exits non-zero on
   any mismatch; there is no synthetic fallback.
3. Verification: counts recomputed from the CSVs match de-summary.json
   exactly (726 = 265 up + 461 down; 385 = 139 up + 246 down); FXR2
   values checked in both tables (-0.903, FDR 3.7e-16; -0.532, FDR
   3.4e-15); all 22 labels placed (11 per panel) with a greedy
   non-overlapping layout; rendered PNG checked visually (title and
   subtitle complete, no clipped text, no overlapping labels).

## Limits (read before citing this figure)

- Genes with padj NaN are not plotted (12,929 in panel A, 7,077 in
  panel B; DESeq2 independent filtering). The grey mass near y = 0 is
  the bulk of tested genes.
- log2FC is the unshrunk Wald estimate: `lfc_shrink` in pydeseq2
  0.7.0 failed on all fits, so no shrinkage was applied.
- The multi-hit vs single-hit contrast (only 2 validated genes) is
  not plotted; it is reported in the text and in S-T19.
- The down-regulated signal is dominated by 17p dosage (19 of the
  top 20 down-regulated genes in panel A are on 17p13); the volcano
  alone does not prove the chromosomal origin.

## Technical details

- File: `figures/fig8-volcano.png`, 3750 x 1680 px, 300 dpi
- Script: `figures/fig8-volcano.py` (reproducible; rerun to regenerate)
- Input SHA-256 (frozen worker tables):
  - de-multihit_vs_wildtype-primary.csv:
    `59e3da3945bc0f0ffb1d5a5e6a9e8f774fcaaef13da5474f2903ab7cf4cd33d4`
  - de-singlehit_vs_wildtype-primary.csv:
    `06e840040605e8ab8c24b2c0f3e9874eedb9b60a4899e166517321a49fbf8abb`
- Style: 0 em dash throughout; no AI-use statement in the figure.
