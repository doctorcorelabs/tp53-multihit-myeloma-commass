# TP53 Multi-Hit Versus Single-Hit and Wild-Type in Multiple Myeloma: A CoMMpass Prognostic Analysis

Analysis code and reproducibility package for the manuscript
"TP53 Multi-Hit Versus Single-Hit and Wild-Type in Multiple Myeloma:
A CoMMpass Prognostic Analysis".

Repository URL: https://github.com/doctorcorelabs/tp53-multihit-myeloma-commass

License: MIT (see LICENSE).

Authors: Daivan; Ashilah; Ety (full names TBD). Affiliations: [TBD].

The manuscript itself is not part of this repository. The manuscript is
prepared and submitted separately; this repository holds only the analysis
code, the frozen analytic cohort, the GDC download manifests, and the
reproducibility harness.

## Research question

Does TP53 allelic state (multi-hit vs single-hit vs wild-type) predict
overall survival in newly diagnosed multiple myeloma in CoMMpass, and does
multi-hit disease carry a higher hazard of death than single-hit and
wild-type disease after age adjustment?

## What is in this repository

- `analysis/` - frozen analysis scripts that produce the primary numbers:
  Cox primary model (02), single-hit subtypes (03), VAF sensitivity S1/S2
  (04), 1q modifier and the double-hit interaction recomputation (05),
  GDSC per TP53 class (08), differential expression per TP53 class (09),
  1q stratified fallback (20), and Table 1 computation. The frozen
  classifier (`tp53-classify-frozen.py`, used by 04) and the Worker 11 DE
  module (`11-de-analysis.py`, used by 09) are included so the scripts
  run without the earlier project. Added 5 December 2026 (sync, see
  `PACKAGE-README.md` section 8): S2 cumulative-VAF Cox (`12-s2-cox.py`,
  with frozen result tables in `data/processed/s2_*`), the global
  Schoenfeld proportional-hazards test (`global-ph-test.py`, with
  `global-ph-test-results.json`), the Schoenfeld power statement
  (`sim-schoenfeld-power.py`, `schoenfeld-formula-power.py`,
  `sim-schoenfeld-power-results.json`), and the CoMMpass DE/GSEA
  pipeline (`analysis/degsea/01-build-matrix.py`, `02-de.py`,
  `03-gsea.py`) with the frozen primary DE and GSEA tables and the
  three summary JSONs.
- `figures/` - figure scripts (Figures 1-7) plus the Figure 3 input
  builder and the Figure 5 input builder inputs. Figures 4 and 5 are
  wired into `run-all.sh` (steps 14 and 15). Figures 8 (volcano plot of
  the CoMMpass DE results) and 9 (GSEA enrichment plot) are included as
  scripts plus captions (`fig8-volcano.py`, `fig8-volcano-caption.md`,
  `fig9-gsea.py`, `fig9-gsea-caption.md`); they are NOT wired into
  `run-all.sh`. The PNG renders are not in this repository.
- `data/cohort/` - the frozen analytic cohort
  `comm_pass_cohort.csv` (995 rows, SHA-256 pinned below) and the cohort
  flow counts (`cohort_flow.json`).
- `data/manifests/` - GDC download manifests for all 2,101 files used
  (SHA-256 pinned below). Raw GDC files are NOT in this repository.
- `data/processed/` - per-patient classification inputs (TP53 class,
  TP53 mutations per patient, 1q class, GDSC cohort tables, GDC clinical
  cases response), frozen reference tables (F2-7 Cox tables, F2-25
  Figure 5 sources, DepMap myeloma cohort and panel results), the
  Figure 5 input builder, and the Figure 6/7 input CSVs (in `figures/`).
  Also the frozen S2 result tables (`s2_cox_results.csv`,
  `s2_km_summary.csv`, `s2_ph_test.csv`, `s2_summary.json`).
- `scripts/download/` - the GDC download script used to fetch the raw
  files from the manifests.
- `scripts/source-project/` - the prespecified interaction script
  (`07-interaction.py`) from the earlier double-hit project, kept for
  provenance only. It requires R-ISS and progression-free survival columns
  that are empty in the GDC extract, and both of its runs failed, so the
  additive interaction (RERI, AP, S) has no confidence intervals in this
  study (see Expected results).
- `docs/` - the frozen definitions (TP53 classes, 1q gain, model, VAF
  thresholds), version 1.0.
- `reproducibility/` - pinned software versions (`requirements.txt`),
  environment checker (`check_env.py`), and the pipeline runner
  (`run-all.sh`).

## Data

Source: MMRF CoMMpass study (NCT01454297), obtained from the NCI Genomic
Data Commons as project MMRF-COMMPASS
(https://portal.gdc.cancer.gov/projects/MMRF-COMMPASS; 995 cases),
GDC Data Release 46.0 (released 10 August 2026), release label IA11,
accessed 3 December 2026.

All files used are open access: 1,091 Masked Somatic Mutation files
(45,701,992 bytes) and 1,010 open Copy Number Segment files (89,672,522
bytes). Raw sequencing reads are deposited in dbGaP under accession
phs000748 and require authorised access; they were not used.

### How to obtain the raw data

1. Download the manifests from this repository (`data/manifests/`), or
   re-query the GDC API for project MMRF-COMMPASS, data category
   Simple Nucleotide Variation (MAF, open access) and Copy Number
   Variation (masked copy number segment, open access).
2. Download each file with `scripts/download/f2-1-download.py`, which
   fetches `https://api.gdc.cancer.gov/data/{file_id}` per file from the
   manifests (retry up to 3 times, resume by skipping files already
   present with the correct size). The script reads the manifests from
   `data/manifests/` in this repository and writes to `data/raw/`.
3. Verify the download by file count and file size against the manifests.
   The GDC manifests carry file UUID, file name, and file size only;
   per-file md5 checksums are not recorded in them.

File inventory (verified 3 December 2026; SHA-256 of the manifest files
in this repository):

| Manifest | Files | SHA-256 |
| --- | --- | --- |
| `data/manifests/gdc_maf_manifest_p0.json` | 1,000 | `de0836e8f168bc79d07e55fa545767d906e1a53aa1b819462f203bf62983ce6c` |
| `data/manifests/gdc_maf_manifest_p1.json` | 91 | `717d72c1f21b0f86b343aad8e14727ef79a9e71d6252e53bf0747e512fd533c5` |
| `data/manifests/gdc_cnseg_open_manifest_p0.json` | 1,000 | `f7b8eca55fe09ec254e38580f786b3fd0e204b21eaf791ac0ed3794415d5d5de` |
| `data/manifests/gdc_cnseg_open_manifest_p1.json` | 10 | `b689950bc1d4ef9b13cb84adb8bb9a124b014f3cc1550e5c7385c2e0811ddb8b` |
| Total | 2,101 | - |

Analytic cohort file `data/cohort/comm_pass_cohort.csv`, SHA-256
`b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e`
(995 rows; analytic N 905).

## How to run the analysis

Software versions used for the reported results (verified in the run
environment, Python 3.12.3):

| Package | Version |
| --- | --- |
| Python | 3.12.3 |
| lifelines | 0.30.0 |
| pandas | 2.2.2 |
| numpy | 1.26.4 |
| scipy | 1.13.1 |
| matplotlib | 3.8.4 |
| seaborn | 0.13.2 |
| statsmodels | 0.14.4 |
| requests | 2.31.0 |

Steps:

```bash
python3 -m venv .venv
.venv/bin/pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/check_env.py
bash reproducibility/run-all.sh --check-only
bash reproducibility/run-all.sh --python .venv/bin/python --real-cohort
```

`--real-cohort` verifies the SHA-256 of the cohort file before running
anything and stops if it does not match. The pipeline runs, in order:
environment check, survival primary (02), single-hit subtypes (03),
VAF sensitivity (04), 1q modifier (05), GDSC (08), differential
expression (09), 1q stratified fallback (20), Table 1, Figure 3 input
builder, Figures 1, 2, 3, Figure 5 input builder, Figures 4, 5, 6, 7.

Known limitation of this snapshot: all analysis and figure scripts now
read their inputs from repo-local paths, and Figures 4 and 5 are wired
into `run-all.sh` (steps 14 and 15). Two steps still need external data
that is not included here. The differential-expression script (09)
needs the GEO series matrix for GSE136337
(`data/validation/GSE136337_series_matrix.txt.gz`), the Worker 11 DE
tables (`analysis/11-de-output/`), and the GDC GEQ manifest
(`data/raw/gdc_rna_geq_manifest.json`); it stops fail-closed with
instructions when they are missing. The DepMap figure script
(`figures/fig-depmap-mdm2-by-tp53-en.py`, not part of `run-all.sh`)
needs `data/validation/CRISPRGeneEffect.csv` (DepMap Public 24Q4,
Figshare article 27993248, 428 MB, MD5 pinned in the script). See
`reproducibility/check_env.py` for the full list of expected inputs.
The sync of 5 December 2026 adds scripts with the same pattern: the
CoMMpass DE/GSEA scripts (`analysis/degsea/01-build-matrix.py`,
`02-de.py`, `03-gsea.py`) and the Figure 9 script need the GDC RNA GEQ
download (859 files, 3.6 GB) and the Hallmark GMT file
(`h.all.v2024.1.Hs.symbols.gmt`), neither of which is in this
repository; the S2 script (`analysis/12-s2-cox.py`) reads the S1
classification table produced by step 04 (`s1_tp53_classification.csv`,
a pipeline output, not tracked); the Schoenfeld simulation script
(`analysis/sim-schoenfeld-power.py`) reads the cohort from the project
workspace path. In every case the frozen result tables are included in
this repository, so the headline numbers below verify without
re-running those scripts.

## Expected results

Primary model: Cox overall survival, TP53 class (3 levels) plus age per
10 years only, wild-type as reference. Analytic N 905, OS events 177
(19.6 percent), median follow-up by reverse Kaplan-Meier 29.4 months.
TP53 classes: multi-hit 27 (3.0 percent), single-hit 77 (8.5 percent),
wild-type 801 (88.5 percent).

- Multi-hit vs wild-type: HR 2.59 (95 percent CI 1.40-4.79, p = 0.0024).
- Single-hit vs wild-type: HR 1.31 (95 percent CI 0.83-2.05, p = 0.244).
- Age per 10 years: HR 1.61.
- Log-rank 3-class global p = 0.0013.

Secondary (double-hit, exploratory): double-hit group 5 patients with
4 OS events, below the prespecified gate of 20 patients or 10 events.
Multiplicative interaction TP53 multi-hit by 1q gain: HR 3.28
(95 percent CI 0.91-11.82, p = 0.069), not significant. Additive
interaction is reported only as derived point estimates without
confidence intervals, because the prespecified interaction script could
not run and no bootstrap was performed: RERI 11.32, AP 0.78, S 6.12.
No synergy claim is made from these point estimates alone.

S2 cumulative-VAF flag (descriptive only; it never changes the primary
class): S2-positive 26 of 905 analytic patients (12 OS events),
S2-negative 879 (165 events). Cox S2 flag plus age per 10 years:
HR 2.97 (95 percent CI 1.65-5.36, p = 0.00028); univariable HR 3.02.
Median OS S2-positive 28.58 months, S2-negative not reached;
log-rank p = 0.00010. The S2 result supports, and does not replace,
the primary multi-hit headline (HR 2.59).

Global Schoenfeld proportional-hazards test for the primary Cox model
(3 degrees of freedom): chi-square 0.53, p = 0.912; per-covariate
p = 0.688 (multi-hit), 0.903 (single-hit), 0.548 (age). Schoenfeld
power statement: power 86 percent for multi-hit vs wild-type at
HR 2.59 (minimum detectable HR 2.41 at 80 percent power); power only
21 percent for single-hit vs wild-type at HR 1.31 (minimum detectable
HR 1.91), so the non-significant single-hit result does not rule out
a moderate effect up to HR 1.9. The Schoenfeld residual test itself
is underpowered for multi-hit (11 events), so non-rejection is not
proof of proportional hazards and HR 2.59 is read as a time-averaged
hazard ratio over the observed follow-up.

CoMMpass differential expression and GSEA (DESeq2, N 724: 22
multi-hit, 64 single-hit, 638 wild-type; gseapy 1.3.2 prerank,
Hallmark v2024.1, 50 sets, seed 42): validated genes 726 multi-hit
vs wild-type (265 up, 461 down), 385 single-hit vs wild-type
(139 up, 246 down), 2 multi-hit vs single-hit.
HALLMARK_P53_PATHWAY NES -1.75 / -1.64 / -1.56 across the three
contrasts (FDR 0.001 / 0.007 / 0.019); proliferation up strongly
(E2F targets NES +3.80 / +3.56 / +2.67; G2M checkpoint +3.51 /
+3.31 / +2.52; MYC targets V1 +3.17 / +2.94 / +2.31).

## Frozen definitions (summary)

Full text: `docs/definitions-freeze.md` (version 1.0).

- Multi-hit: route M1 (del17p plus at least 1 pathogenic TP53 mutation),
  route M2 (at least 2 pathogenic TP53 mutations), or route M3
  (homozygous TP53 deletion alone). Single-hit: exactly 1 hit (del17p
  alone, or exactly 1 mutation alone). Wild-type: no del17p and no
  mutation.
- 1q gain: normal 2 copies, gain exactly 3 copies, amplification 4 or
  more copies; 1q+ is gain or amplification. Anchor 1q21: CKS1B.
- Primary VAF threshold 0.05; sensitivity S1 VAF 0.10; cumulative VAF
  0.50 is a sensitivity flag only and never changes the primary class.
- Outcome: overall survival only. Progression-free survival is not
  analysed: no progression dates exist in the GDC extract.
- The primary Cox model is age-adjusted only. No R-ISS-adjusted model
  exists, because R-ISS, ISS, treatment era, and sex are all empty in
  the GDC extract.

## Notes on this snapshot

- All scripts in `analysis/` and `figures/` are verbatim frozen copies
  from the project workspace (3 December 2026). Do not edit them without
  recording the reason and the date.
- No raw GDC data files are included in this repository. Only manifests,
  the derived analytic cohort, and processed per-patient classifications
  are included.
- Sync of 5 December 2026 (see `PACKAGE-README.md` section 8): S2 Cox,
  global Schoenfeld test, Schoenfeld power statement, CoMMpass DE/GSEA
  primary tables, and Figure 8-9 scripts and captions were added in one
  commit. The frozen primary numbers above (HR 2.59/1.31, RERI 11.32 /
  AP 0.78 / S 6.12) were re-verified in staging before that commit and
  are unchanged.
- No patient identifiers beyond the de-identified study IDs in the
  public GDC data are included.
