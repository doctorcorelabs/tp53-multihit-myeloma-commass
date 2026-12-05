#!/usr/bin/env python3
"""Build counts matrix from GDC GEQ STAR gene counts + dedup + QC.

Worker: DEGSEA (DE/GSEA ANALYST), gelombang penuntasan final, 4 Dec 2026.
Inputs (read-only):
  - ~/workspace/myeloma-double-hit-manuscript/data/raw/gdc_rna_geq_manifest.json
  - ~/workspace/myeloma-double-hit-manuscript/data/raw/rna_geq/*.rna_seq.augmented_star_gene_counts.tsv
  - ~/workspace/myeloma-tp53-class-manuscript/data/cohort/comm_pass_cohort.csv
    (SHA-256 b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e)
Outputs (this directory):
  - sample-sheet-degsea.csv      : one row per analytic case with GEQ (n=724)
  - dedup-log.csv                : every GEQ file, kept vs dropped + reason
  - counts-matrix.npz            : full counts (genes x 787 cases), int32
  - genes.tsv                    : gene_id, gene_name, gene_type
  - counts-matrix-filtered.csv.gz: low-count-filtered counts (genes x 724 DE samples)
  - qc-library.csv               : library size + genes detected per sample
  - qc-pca.csv                   : PC1-PC5 per sample (log2 CPM, top 1000 variable genes)
  - build-summary.json

Dedup rule (FROZEN in this script, before any DE):
  1. One aliquot per case (submitter_id MMRF_xxxx).
  2. Prefer "Primary Blood Derived Cancer - Bone Marrow".
  3. If no Primary BM aliquot exists, prefer "Recurrent Blood Derived
     Cancer - Bone Marrow" (same compartment, bone marrow) over
     "Primary/Recurrent Blood Derived Cancer - Peripheral Blood".
  4. Within the chosen sample type, keep the largest file_size;
     tie-break by smallest file_id (deterministic).
  Rationale: baseline diagnostic marrow is the cohort baseline; recurrent
  marrow is the same tissue at a later timepoint; peripheral blood is a
  different compartment and is kept only when it is the sole aliquot.
  The 19 fallback cases are flagged in the sample sheet and re-tested
  in a primary-BM-only sensitivity analysis (script 02).

QC rule (decided before DE, applied in script 02): a DE sample is
excluded only if library size < 1,000,000 counts or fewer than 10,000
genes detected; PCA outliers are reported, not excluded, unless they
also fail the library/detection rule.

Style: 0 em dash. No statement on the use of AI.
"""
import json, csv, hashlib, os
import numpy as np
import pandas as pd
from collections import Counter

ROOT = os.path.expanduser("~/workspace/myeloma-tp53-class-manuscript")
SRC = os.path.expanduser("~/workspace/myeloma-double-hit-manuscript")
GEQ_DIR = os.path.join(SRC, "data/raw/rna_geq")
OUT = os.path.join(ROOT, "analysis/degsea")
os.makedirs(OUT, exist_ok=True)

# --- 1. manifest + cohort -------------------------------------------------
man = json.load(open(os.path.join(SRC, "data/raw/gdc_rna_geq_manifest.json")))
recs = []
for h in man["data"]["hits"]:
    c = h["cases"][0]
    s = c["samples"][0]
    al = s["portions"][0]["analytes"][0]["aliquots"][0]["aliquot_id"]
    recs.append(dict(file_id=h["id"], file_name=h["file_name"],
                     file_size=int(h["file_size"]), case_id=c["case_id"],
                     submitter_id=c["submitter_id"], sample_type=s["sample_type"],
                     aliquot_id=al))
assert len(recs) == 859, len(recs)
coh = pd.read_csv(os.path.join(ROOT, "data/cohort/comm_pass_cohort.csv"),
                  dtype={"patient_id": str})
coh = coh.set_index("patient_id")
analytic = coh[coh["in_analytic"] == 1]
assert len(analytic) == 905

# --- 2. dedup --------------------------------------------------------------
TYPE_RANK = {
    "Primary Blood Derived Cancer - Bone Marrow": 0,
    "Recurrent Blood Derived Cancer - Bone Marrow": 1,
    "Primary Blood Derived Cancer - Peripheral Blood": 2,
    "Recurrent Blood Derived Cancer - Peripheral Blood": 3,
}
by_case = {}
for r in recs:
    by_case.setdefault(r["submitter_id"], []).append(r)

kept, dropped = {}, []
for submitter, files in sorted(by_case.items()):
    best_rank = min(TYPE_RANK[f["sample_type"]] for f in files)
    pool = [f for f in files if TYPE_RANK[f["sample_type"]] == best_rank]
    pool.sort(key=lambda f: (-f["file_size"], f["file_id"]))
    win = pool[0]
    kept[submitter] = win
    for f in files:
        if f is not win:
            dropped.append(dict(submitter_id=submitter, file_id=f["file_id"],
                                file_name=f["file_name"], file_size=f["file_size"],
                                sample_type=f["sample_type"],
                                reason="dedup: same case, kept %s (%s, %d bytes)"
                                % (win["file_id"], win["sample_type"], win["file_size"])))
assert len(kept) == 787 and len(dropped) == 72

dedup_rows = []
for submitter, f in sorted(kept.items()):
    dedup_rows.append(dict(submitter_id=submitter, file_id=f["file_id"],
                           file_name=f["file_name"], file_size=f["file_size"],
                           sample_type=f["sample_type"], kept=1, reason="kept"))
for d in dropped:
    dedup_rows.append(dict(d, kept=0))
pd.DataFrame(dedup_rows).sort_values(["submitter_id", "kept"],
                                     ascending=[True, False]).to_csv(
    os.path.join(OUT, "dedup-log.csv"), index=False)

# --- 3. sample sheet (analytic cases with GEQ) ------------------------------
rows = []
for pid, r in analytic.iterrows():
    if pid not in kept:
        continue
    f = kept[pid]
    cls = r["tp53_class"]
    cls3 = "multi-hit" if str(cls).startswith("multi-hit") else cls
    rows.append(dict(patient_id=pid, file_id=f["file_id"], file_name=f["file_name"],
                     sample_type=f["sample_type"],
                     sample_type_rank=TYPE_RANK[f["sample_type"]],
                     primary_bm=1 if TYPE_RANK[f["sample_type"]] == 0 else 0,
                     tp53_class=cls3, tp53_class_detail=cls,
                     gain_1q=int(r["gain_1q"]), q1_category=r["q1_category"],
                     age_years=int(r["age_years"]), os_months=float(r["os_months"]),
                     os_event=int(r["os_event"])))
ss = pd.DataFrame(rows).sort_values("patient_id").reset_index(drop=True)
ss.to_csv(os.path.join(OUT, "sample-sheet-degsea.csv"), index=False)
print("sample sheet n =", len(ss))
print(ss["tp53_class"].value_counts().to_dict())
print("primary BM:", int(ss["primary_bm"].sum()), "fallback:", int((1 - ss["primary_bm"]).sum()))

# --- 4. counts matrix (all 787 kept cases) ----------------------------------
gene_ids = None
gene_meta = None
mat = np.zeros((60660, 787), dtype=np.int32)  # placeholder, resized after first file
samples = sorted(kept.keys())
mismatch = 0
for j, pid in enumerate(samples):
    f = kept[pid]
    path = os.path.join(GEQ_DIR, f["file_name"])
    df = pd.read_csv(path, sep="\t", comment="#",
                     usecols=["gene_id", "gene_name", "gene_type", "unstranded"])
    df = df[df["gene_id"].str.startswith("ENSG", na=False)].reset_index(drop=True)
    if gene_ids is None:
        gene_ids = df["gene_id"].to_numpy()
        gene_meta = df[["gene_id", "gene_name", "gene_type"]].copy()
        mat = np.zeros((len(gene_ids), len(samples)), dtype=np.int32)
    else:
        if not np.array_equal(df["gene_id"].to_numpy(), gene_ids):
            mismatch += 1
    mat[:, j] = df["unstranded"].to_numpy(dtype=np.int64)
    if (j + 1) % 100 == 0:
        print("read", j + 1, "files", flush=True)
print("gene_id mismatches:", mismatch, "genes:", len(gene_ids))
assert mismatch == 0
np.savez_compressed(os.path.join(OUT, "counts-matrix.npz"),
                    counts=mat, gene_id=gene_ids,
                    sample=np.array(samples))
gene_meta.to_csv(os.path.join(OUT, "genes.tsv"), sep="\t", index=False)
print("matrix shape:", mat.shape, "total counts:", int(mat.sum()))

# --- 5. QC ------------------------------------------------------------------
lib = mat.sum(axis=0)
det = (mat > 0).sum(axis=0)
qc = pd.DataFrame(dict(patient_id=samples, library_size=lib.astype(np.int64),
                       genes_detected=det.astype(int)))
qc = qc.merge(ss[["patient_id", "tp53_class", "sample_type"]], on="patient_id", how="left")
qc["in_de"] = qc["patient_id"].isin(ss["patient_id"]).astype(int)
qc.to_csv(os.path.join(OUT, "qc-library.csv"), index=False)
print(qc["library_size"].describe().to_string())
print("genes detected: min", int(det.min()), "median", int(np.median(det)))
print("QC fail (lib<1e6 or det<10000):",
      int(((qc["library_size"] < 1_000_000) | (qc["genes_detected"] < 10_000)).sum()))

# PCA on log2 CPM, top 1000 variable genes, DE samples only
de_idx = [samples.index(p) for p in ss["patient_id"]]
sub = mat[:, de_idx].astype(np.float64)
cpm = sub / sub.sum(axis=0, keepdims=True) * 1e6
logcpm = np.log2(cpm + 1.0)
var = logcpm.var(axis=1)
top = np.argsort(var)[::-1][:1000]
X = logcpm[top, :] - logcpm[top, :].mean(axis=1, keepdims=True)
U, S, Vt = np.linalg.svd(X, full_matrices=False)
var_exp = (S ** 2) / (S ** 2).sum()
pcs = pd.DataFrame(Vt[:5, :].T, columns=["PC%d" % (i + 1) for i in range(5)])
pcs.insert(0, "patient_id", ss["patient_id"].values)
pcs.to_csv(os.path.join(OUT, "qc-pca.csv"), index=False)
print("PCA variance explained PC1-5:", np.round(var_exp[:5], 4).tolist())
for c in pcs.columns[1:]:
    z = (pcs[c] - pcs[c].mean()) / pcs[c].std()
    print(c, "max |z|:", round(float(np.abs(z).max()), 2),
          "n |z|>4:", int((np.abs(z) > 4).sum()))

# --- 6. low-count filter + filtered matrix -----------------------------------
tot = sub.sum(axis=1)
det_n = (sub > 0).sum(axis=1)
keep = (tot >= 100) & (det_n >= 20)
print("genes kept by filter (total>=100 and detected in >=20 samples):",
      int(keep.sum()), "of", len(keep))
filt = pd.DataFrame(sub[keep, :], index=gene_ids[keep], columns=ss["patient_id"].values)
filt = filt.reset_index().rename(columns={"index": "gene_id"})
filt = filt.merge(gene_meta[["gene_id", "gene_name", "gene_type"]], on="gene_id", how="left")
cols = ["gene_id", "gene_name", "gene_type"] + list(ss["patient_id"].values)
filt[cols].to_csv(os.path.join(OUT, "counts-matrix-filtered.csv.gz"),
                  index=False, compression="gzip")

summary = dict(
    manifest_files=859, manifest_cases=787, kept_cases=787, dropped_files=72,
    multi_file_cases=int(sum(1 for v in by_case.values() if len(v) > 1)),
    analytic_n=905, de_n=int(len(ss)),
    de_by_class={k: int(v) for k, v in ss["tp53_class"].value_counts().items()},
    de_primary_bm=int(ss["primary_bm"].sum()),
    de_fallback=int((1 - ss["primary_bm"]).sum()),
    fallback_recurrent_bm=int(((ss["primary_bm"] == 0)
                               & ss["sample_type"].str.contains("Recurrent.*Bone Marrow")).sum()),
    fallback_peripheral_blood=int(((ss["primary_bm"] == 0)
                                   & ss["sample_type"].str.contains("Peripheral Blood")).sum()),
    genes_total=int(len(gene_ids)), genes_kept_filter=int(keep.sum()),
    gene_id_mismatches=int(mismatch),
    library_size_min=int(lib.min()), library_size_median=int(np.median(lib)),
    library_size_max=int(lib.max()),
    genes_detected_min=int(det.min()), genes_detected_median=int(np.median(det)),
    qc_fail_n=int(((qc["library_size"] < 1_000_000)
                   | (qc["genes_detected"] < 10_000)).sum()),
    pca_var_pc1_5=[round(float(x), 4) for x in var_exp[:5]],
    cohort_sha256="b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e",
    gene_model="GENCODE v36", counts_column="unstranded (STAR)",
)
json.dump(summary, open(os.path.join(OUT, "build-summary.json"), "w"), indent=2)
print(json.dumps(summary, indent=2))
