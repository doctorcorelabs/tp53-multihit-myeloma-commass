import csv, os, statistics
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "data", "processed")
OUT = ROOT
os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
cohort = list(csv.DictReader(open(f"{SRC}/10-gdsc-myeloma-cohort.csv")))
perline = list(csv.DictReader(open(f"{SRC}/10-gdsc-myeloma-perline-auc.csv")))

def to_f(x):
    try: return float(x)
    except: return None

def classify(row):
    mut = row["tp53_mut"] == "1"
    ndist = int(row["n_tp53_distinct"] or 0)
    cn = to_f(row["cn_17p_tp53"])
    if cn is None:
        return "unknown", ""
    dele = cn <= 0.5
    homdel = cn < 0.05
    if (dele and mut) or ndist >= 2 or homdel:
        route = "M1" if (dele and mut) else ("M2" if ndist >= 2 else "M3")
        return "multi-hit", route
    if mut or dele:
        return "single-hit", ("mut-only" if mut else "del-only")
    return "wild-type", ""

lines_with_data = defaultdict(set)
for p in perline:
    lines_with_data[p["dataset"]].add(p["CellLineName"])
has_data = set.union(*lines_with_data.values()) if lines_with_data else set()

cls = {}
rows = []
for r in cohort:
    c, route = classify(r)
    cls[r["CellLineName"]] = c
    rows.append({
        "ModelID": r["ModelID"], "CellLineName": r["CellLineName"],
        "tp53_mut": r["tp53_mut"], "n_tp53_distinct": r["n_tp53_distinct"],
        "tp53_protein_changes": r["tp53_protein_changes"],
        "cn_17p_tp53": r["cn_17p_tp53"], "del17p_locus_le_0.5": str(to_f(r["cn_17p_tp53"]) <= 0.5) if to_f(r["cn_17p_tp53"]) is not None else "",
        "tp53_class_strict_v1": c, "route": route,
        "l4_state": r["l4_state"],
        "SangerModelID": r["SangerModelID"],
        "gdsc_data": "yes" if r["CellLineName"] in has_data else "no",
    })
with open(f"{OUT}/tables/gdsc-tp53class-lines.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

groups = defaultdict(list)
for p in perline:
    groups[(p["dataset"], p["drug"], cls[p["CellLineName"]])].append(float(p["auc"]))
med = []
for k in sorted(groups):
    v = sorted(groups[k])
    med.append({"dataset": k[0], "drug": k[1], "tp53_class": k[2], "n": len(v),
                "median_auc": f"{statistics.median(v):.3f}", "min_auc": f"{min(v):.3f}",
                "max_auc": f"{max(v):.3f}", "lines": ""})
with open(f"{OUT}/tables/gdsc-tp53class-medians.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(med[0].keys()))
    w.writeheader(); w.writerows(med)
print("lines rows:", len(rows), "| medians rows:", len(med))
print("class counts:", {c: sum(1 for r in rows if r['tp53_class_strict_v1']==c) for c in ['multi-hit','single-hit','wild-type','unknown']})
print("with GDSC data per class:", {c: sum(1 for r in rows if r['tp53_class_strict_v1']==c and r['gdsc_data']=='yes') for c in ['multi-hit','single-hit','wild-type','unknown']})
