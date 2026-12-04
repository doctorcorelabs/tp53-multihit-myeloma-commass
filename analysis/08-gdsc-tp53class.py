import csv, os, statistics
from collections import defaultdict

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                "data", "processed")
cohort = list(csv.DictReader(open(f"{SRC}/10-gdsc-myeloma-cohort.csv")))

def to_f(x):
    try: return float(x)
    except: return None

def classify(row, arm=False):
    mut = row["tp53_mut"] == "1"
    ndist = int(row["n_tp53_distinct"] or 0)
    cn = to_f(row["cn_17p_tp53"])
    armcn = to_f(row["cn_17p_arm_w"])
    if cn is None and armcn is None:
        return "unknown", None
    locus_del = (cn is not None and cn <= 0.5)
    arm_del = (armcn is not None and armcn <= 0.5)
    dele = arm_del if arm else locus_del
    homdel = (cn is not None and cn < 0.05)
    if (dele and mut) or ndist >= 2 or homdel:
        route = "M1" if (dele and mut) else ("M2" if ndist >= 2 else "M3")
        return "multi-hit", route
    if mut or dele:
        return "single-hit", ("mut-only" if mut else "del-only")
    return "wild-type", None

for arm in (False, True):
    cnt = defaultdict(int); routes = defaultdict(int); gdsc_lines = defaultdict(list)
    for r in cohort:
        c, route = classify(r, arm)
        cnt[c] += 1
        if route: routes[route] += 1
    print("ARM" if arm else "LOCUS", dict(cnt), dict(routes))

# per-line AUC
perline = list(csv.DictReader(open(f"{SRC}/10-gdsc-myeloma-perline-auc.csv")))
cls = {}
for r in cohort:
    c, route = classify(r, False)
    cls[r["CellLineName"]] = (c, route)
lines_with_data = sorted(set((p["dataset"], p["CellLineName"]) for p in perline))
by_ds = defaultdict(set)
for ds, name in lines_with_data:
    by_ds[ds].add(name)
for ds in sorted(by_ds):
    print(ds, "lines with data:", len(by_ds[ds]), sorted(by_ds[ds]))
    cc = defaultdict(int)
    for name in by_ds[ds]:
        cc[cls[name][0]] += 1
    print("  per class:", dict(cc))

# descriptive medians per dataset/drug/class
groups = defaultdict(list)
for p in perline:
    c, route = cls[p["CellLineName"]]
    groups[(p["dataset"], p["drug"], c)].append(float(p["auc"]))
print()
for k in sorted(groups):
    v = groups[k]
    print(f"{k[0]} | {k[1]} | {k[2]} | n={len(v)} | median={statistics.median(v):.3f} | range={min(v):.3f}-{max(v):.3f}")
