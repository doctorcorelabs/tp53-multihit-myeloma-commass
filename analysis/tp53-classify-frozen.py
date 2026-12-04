#!/usr/bin/env python3
"""Klasifikasi TP53 multi-hit pada multiple myeloma (definisi v1.0, beku).

Pekerja 4 dari 35, proyek manuskrip full-text double-hit myeloma.
Definisi operasional: lihat analysis/04-tp53-multihit-definition.md.

Aturan klasifikasi (prasetel, jangan diubah tanpa amandemen definisi):
  MULTI-HIT bila salah satu rute terpenuhi:
    M1: del17p heterozigot (CN=1) DAN >= 1 mutasi TP53 patogenik (VAF >= ambang)
    M2: >= 2 mutasi TP53 patogenik (masing-masing VAF >= ambang)
    M3: delesi homozigot TP53 (CN=0) saja (inaktivasi bi-alel oleh delesi)
  SINGLE-HIT bila tepat satu hit dan bukan multi-hit:
    del17p heterozigot saja, ATAU tepat 1 mutasi TP53 saja.
  WILD-TYPE bila tidak ada del17p dan tidak ada mutasi TP53.
  UNKNOWN bila status del17p atau data mutasi tidak tersedia dan tidak ada
  rute multi-hit yang sudah terpenuhi.

Kontrak input (CSV, header wajib memuat patient_id; kolom lain opsional,
minimal satu sumber untuk del17p dan satu sumber untuk mutasi):
  patient_id            ID pasien (wajib, unik)
  del17p                0/1, TRUE/FALSE, yes/no, pos/neg (opsional bila tp53_cn ada)
  tp53_cn               copy number lokus TP53: 0, 1, 2 (opsional)
  tp53_mut_count        jumlah mutasi TP53 patogenik (opsional bila tp53_mutations ada)
  tp53_mutations        daftar "p.R175H:0.42;p.R248Q:0.12" atau "MUT:0.42"
                        (hanya mutasi patogenik/likely pathogenic yang sudah
                        difilter di QC hulu; lihat dokumen definisi)
  tp53_vaf_max          VAF maksimum mutasi TP53 (opsional, dihitung bila ada daftar)
  tp53_vaf_sum          jumlah VAF mutasi TP53 (opsional, dihitung bila ada daftar)

VAF kumulatif HANYA dipakai sebagai analisis sensitivitas (S2), bukan kriteria
primer: tanpa phasing, jumlah VAF tidak membuktikan dua hit ada pada alel
yang berbeda. Analisis sensitivitas S1 mengulang klasifikasi dengan ambang
VAF 0,10.

Penggunaan:
  python3 04-tp53-classify.py --input pasien.csv --out klasifikasi.csv --summary ringkasan.json
  python3 04-tp53-classify.py --self-test
  python3 04-tp53-classify.py --check-data ../data/raw

Stdlib only. Tanpa em dash di output.
"""

import argparse
import csv
import json
import math
import os
import sys

DEFINITION_VERSION = "v1.0"
VAF_THRESHOLD_PRIMARY = 0.05
VAF_THRESHOLD_SENS = 0.10

TRUE_VALUES = {"1", "true", "yes", "y", "pos", "positive", "del", "deleted"}
FALSE_VALUES = {"0", "false", "no", "n", "neg", "negative", "wt", "normal"}


def parse_bool(value):
    """Kembalikan True/False, atau None bila kosong atau tidak dikenali.

    String kosong berarti data hilang (None), BUKAN negatif.
    """
    if value is None:
        return None
    text = str(value).strip().lower()
    if text == "":
        return None
    if text in TRUE_VALUES:
        return True
    if text in FALSE_VALUES:
        return False
    return None


def parse_vaf_list(text):
    """Parse 'p.R175H:0.42;p.R248Q:0.12' menjadi list float VAF.

    Entri tanpa ':vaf' dihitung sebagai mutasi tanpa info VAF (None).
    """
    vafs = []
    if text is None:
        return None
    text = str(text).strip()
    if text == "":
        return []
    for item in text.split(";"):
        item = item.strip()
        if not item:
            continue
        if ":" in item:
            try:
                vafs.append(float(item.rsplit(":", 1)[1]))
            except ValueError:
                vafs.append(None)
        else:
            vafs.append(None)
    return vafs


def wilson_ci(k, n, z=1.96):
    """Interval kepercayaan Wilson 95 persen untuk proporsi k/n."""
    if n == 0:
        return (None, None)
    p = k / n
    denom = 1 + z * z / n
    centre = p + z * z / (2 * n)
    margin = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((centre - margin) / denom, (centre + margin) / denom)


def classify_patient(del17p, tp53_cn, mut_vafs, vaf_threshold):
    """Klasifikasikan satu pasien.

    del17p: True/False/None. tp53_cn: 0/1/2/None.
    mut_vafs: list VAF (boleh berisi None) atau None bila data mutasi hilang.
    Kembalikan (kelas, rute, catatan).
    """
    muts = None
    if mut_vafs is not None:
        muts = [v for v in mut_vafs if v is not None and v >= vaf_threshold]
        unknown_vaf = any(v is None for v in mut_vafs)
    else:
        unknown_vaf = False

    homozygous_del = tp53_cn == 0
    het_del = (del17p is True) or (tp53_cn == 1)
    del_known = (del17p is not None) or (tp53_cn is not None)
    mut_known = muts is not None

    # Rute M3: delesi homozigot saja sudah inaktivasi bi-alel.
    if homozygous_del:
        return ("multi-hit", "M3", "delesi homozigot TP53 (CN=0)")
    # Rute M1: del17p heterozigot + mutasi.
    if het_del and muts is not None and len(muts) >= 1:
        return ("multi-hit", "M1", "del17p + mutasi TP53")
    # Rute M2: dua mutasi atau lebih.
    if muts is not None and len(muts) >= 2:
        return ("multi-hit", "M2", ">=2 mutasi TP53")
    # Single-hit: tepat satu hit.
    if het_del and muts is not None and len(muts) == 0:
        return ("single-hit", "S-del", "del17p saja")
    if (not het_del) and del_known and muts is not None and len(muts) == 1:
        return ("single-hit", "S-mut", "1 mutasi TP53 saja")
    # Wild-type: kedua sumber diketahui negatif.
    if del_known and (not het_del) and muts is not None and len(muts) == 0:
        return ("wild-type", "WT", "tanpa del17p dan tanpa mutasi TP53")
    # Selebihnya: tidak dapat diklasifikasi.
    reasons = []
    if not del_known:
        reasons.append("status del17p hilang")
    if not mut_known:
        reasons.append("data mutasi hilang")
    if unknown_vaf:
        reasons.append("ada mutasi tanpa info VAF")
    return ("unknown", "UNK", "; ".join(reasons) if reasons else "data tidak lengkap")


def primary_route(route_list):
    """Rute primer bila pasien memenuhi lebih dari satu rute (prioritas M3 > M1 > M2)."""
    for route in ("M3", "M1", "M2"):
        if route in route_list:
            return route
    return route_list[0] if route_list else "UNK"


def classify_rows(rows, vaf_threshold):
    """Klasifikasikan semua baris, kembalikan (hasil, masalah)."""
    results = []
    problems = []
    seen_ids = set()
    for i, row in enumerate(rows, start=2):
        pid = (row.get("patient_id") or "").strip()
        if not pid:
            problems.append("baris %d: patient_id kosong, dilewati" % i)
            continue
        if pid in seen_ids:
            problems.append("baris %d: patient_id duplikat %s" % (i, pid))
        seen_ids.add(pid)

        del17p = parse_bool(row.get("del17p"))
        tp53_cn = None
        cn_raw = (row.get("tp53_cn") or "").strip()
        if cn_raw != "":
            try:
                tp53_cn = int(float(cn_raw))
            except ValueError:
                problems.append("baris %d: tp53_cn tidak valid (%s)" % (i, cn_raw))

        mut_vafs = None
        mut_text = row.get("tp53_mutations")
        if mut_text is not None and str(mut_text).strip() != "":
            mut_vafs = parse_vaf_list(mut_text)
        elif (row.get("tp53_mut_count") or "").strip() != "":
            try:
                count = int(float(row.get("tp53_mut_count")))
                # Tanpa daftar VAF, asumsikan tiap mutasi lolos ambang (dicatat).
                mut_vafs = [1.0] * count
            except ValueError:
                problems.append("baris %d: tp53_mut_count tidak valid" % i)

        vaf_max = None
        vaf_sum = None
        if mut_vafs:
            known = [v for v in mut_vafs if v is not None]
            if known:
                vaf_max = max(known)
                vaf_sum = sum(known)

        kelas, rute, catatan = classify_patient(del17p, tp53_cn, mut_vafs, vaf_threshold)
        results.append({
            "patient_id": pid,
            "tp53_class": kelas,
            "tp53_route": rute,
            "tp53_note": catatan,
            "del17p": "" if del17p is None else ("1" if del17p else "0"),
            "tp53_cn": "" if tp53_cn is None else str(tp53_cn),
            "tp53_mut_count_vaf_pass": "" if mut_vafs is None else str(len(
                [v for v in mut_vafs if v is not None and v >= vaf_threshold])),
            "tp53_vaf_max": "" if vaf_max is None else "%.4f" % vaf_max,
            "tp53_vaf_sum": "" if vaf_sum is None else "%.4f" % vaf_sum,
        })
    return results, problems


def summarise(results):
    """Hitung ringkasan prevalensi dari hasil klasifikasi."""
    total = len(results)
    known = [r for r in results if r["tp53_class"] != "unknown"]
    n_known = len(known)
    summary = {
        "definition_version": DEFINITION_VERSION,
        "vaf_threshold_primary": VAF_THRESHOLD_PRIMARY,
        "vaf_threshold_sensitivity_S1": VAF_THRESHOLD_SENS,
        "n_total": total,
        "n_classified": n_known,
        "n_unknown": total - n_known,
        "classes": {},
        "routes_multi_hit": {},
    }
    for kelas in ("multi-hit", "single-hit", "wild-type", "unknown"):
        k = sum(1 for r in results if r["tp53_class"] == kelas)
        if kelas == "unknown":
            denom = total
            prev_classified = None
        else:
            denom = n_known
            prev_classified = round(100.0 * k / n_known, 2) if n_known else None
        lo, hi = wilson_ci(k, denom)
        summary["classes"][kelas] = {
            "n": k,
            "prevalence_pct_of_total": round(100.0 * k / total, 2) if total else None,
            "prevalence_pct_of_classified": prev_classified,
            "wilson95_low_pct": round(100 * lo, 2) if lo is not None else None,
            "wilson95_high_pct": round(100 * hi, 2) if hi is not None else None,
        }
    for rute in ("M1", "M2", "M3"):
        summary["routes_multi_hit"][rute] = sum(
            1 for r in results if r["tp53_class"] == "multi-hit" and r["tp53_route"] == rute)
    return summary


def read_input(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "patient_id" not in reader.fieldnames:
            raise ValueError("input harus CSV dengan kolom patient_id")
        return list(reader)


def write_output(results, path):
    fields = ["patient_id", "tp53_class", "tp53_route", "tp53_note", "del17p",
              "tp53_cn", "tp53_mut_count_vaf_pass", "tp53_vaf_max", "tp53_vaf_sum"]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)


def check_data(data_dir):
    """Periksa ketersediaan data CoMMpass level pasien di direktori data."""
    found = []
    for root, _dirs, files in os.walk(data_dir):
        for name in files:
            found.append(os.path.join(root, name))
    commpass = [f for f in found
                if any(key in os.path.basename(f).lower()
                       for key in ("mmrf", "commass", "compass"))]
    patient_level = [f for f in commpass
                     if os.path.splitext(f)[1].lower() in (".csv", ".tsv", ".maf", ".txt")]
    return found, commpass, patient_level


SELF_TEST_CASES = [
    # (patient_id, del17p, tp53_cn, mut_vafs, kelas_harapan, rute_harapan)
    ("T01", True, 1, [0.42], "multi-hit", "M1"),
    ("T02", True, 1, [], "single-hit", "S-del"),
    ("T03", False, 2, [0.35, 0.18], "multi-hit", "M2"),
    ("T04", False, 2, [0.35], "single-hit", "S-mut"),
    ("T05", False, 2, [], "wild-type", "WT"),
    ("T06", None, 0, [], "multi-hit", "M3"),
    ("T07", True, 1, [0.30, 0.12], "multi-hit", "M1"),  # M1 prioritas atas M2
    ("T08", None, None, [0.40], "unknown", "UNK"),      # status del17p hilang
    ("T09", False, 2, None, "unknown", "UNK"),          # data mutasi hilang
    ("T10", None, None, None, "unknown", "UNK"),        # kedua sumber hilang
    ("T11", True, 1, [0.04], "single-hit", "S-del"),    # VAF di bawah ambang 0,05
    ("T12", False, 2, [0.04, 0.03], "wild-type", "WT"),  # kedua mutasi di bawah ambang
]


def run_self_test():
    failures = []
    for pid, del17p, cn, vafs, exp_class, exp_route in SELF_TEST_CASES:
        kelas, rute, _note = classify_patient(del17p, cn, vafs, VAF_THRESHOLD_PRIMARY)
        status = "OK " if (kelas, rute) == (exp_class, exp_route) else "GAGAL"
        print("%s %s: %s/%s (harapan %s/%s)" % (status, pid, kelas, rute, exp_class, exp_route))
        if (kelas, rute) != (exp_class, exp_route):
            failures.append(pid)
    # Uji sensitivitas S1: T11 (VAF 0,04) tetap single-hit del; T03 tetap multi-hit.
    kelas, rute, _ = classify_patient(False, 2, [0.35, 0.18], VAF_THRESHOLD_SENS)
    assert (kelas, rute) == ("multi-hit", "M2"), "S1 T03 gagal"
    print("OK  S1 ambang 0,10: T03 tetap multi-hit/M2")
    if failures:
        print("SELF-TEST GAGAL: %s" % ", ".join(failures))
        return 1
    print("SELF-TEST LULUS: %d kasus" % len(SELF_TEST_CASES))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description="Klasifikasi TP53 multi-hit myeloma, definisi v1.0")
    parser.add_argument("--input", help="CSV level pasien (kolom patient_id wajib)")
    parser.add_argument("--out", help="CSV hasil klasifikasi")
    parser.add_argument("--summary", help="JSON ringkasan prevalensi")
    parser.add_argument("--vaf-threshold", type=float, default=VAF_THRESHOLD_PRIMARY,
                        help="Ambang VAF primer (default 0,05)")
    parser.add_argument("--self-test", action="store_true", help="Jalankan uji mandiri")
    parser.add_argument("--check-data", help="Periksa ketersediaan data CoMMpass di direktori")
    args = parser.parse_args(argv)

    if args.self_test:
        return run_self_test()

    if args.check_data:
        found, commpass, patient_level = check_data(args.check_data)
        print("Direktori data: %s" % args.check_data)
        print("Berkas ditemukan: %d" % len(found))
        for path in found:
            print("  - %s" % path)
        print("Berkas CoMMpass: %d" % len(commpass))
        print("Berkas CoMMpass level pasien: %d" % len(patient_level))
        if not patient_level:
            print("HASIL: data CoMMpass level pasien TIDAK DITEMUKAN. "
                  "Prevalensi nyata tidak dapat dihitung.")
            return 3
        print("HASIL: data CoMMpass level pasien ditemukan.")
        return 0

    if not args.input:
        parser.error("--input wajib bila bukan --self-test atau --check-data")

    rows = read_input(args.input)
    results, problems = classify_rows(rows, args.vaf_threshold)
    for problem in problems:
        print("PERINGATAN: %s" % problem, file=sys.stderr)

    # Analisis sensitivitas S1 (ambang VAF 0,10).
    results_s1, _ = classify_rows(rows, VAF_THRESHOLD_SENS)
    summary = summarise(results)
    summary["sensitivity_S1_vaf_0.10"] = summarise(results_s1)["classes"]

    if args.out:
        write_output(results, args.out)
        print("Hasil klasifikasi ditulis ke %s (%d pasien)" % (args.out, len(results)))
    else:
        for result in results:
            print(result)

    if args.summary:
        with open(args.summary, "w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2)
        print("Ringkasan ditulis ke %s" % args.summary)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
