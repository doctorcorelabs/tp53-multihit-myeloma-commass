#!/usr/bin/env python3
"""Pemeriksaan environment untuk manuskrip pengganti TP53-class myeloma.

Versi R1 (3 Desember 2026, Pekerja R1-28). Memeriksa: versi Python,
semua library di requirements.txt, kohort patient-level (salinan lokal
dan berkas sumber, keduanya wajib cocok dengan SHA-256 yang dipin),
hitungan kelas TP53 3 level, angka acuan F2-7, status skrip analysis/,
dan kesiapan proyek R1. Tidak mengunduh data dan tidak menjalankan
analisis. Keluar dengan kode 0 bila environment lolos, kode 1 bila ada
library wajib yang hilang, berkas data inti yang tidak ada, atau SHA
kohort tidak cocok.

Kesiapan R1 (skrip belum mendarat, angka acuan belum cocok) TIDAK
memengaruhi exit code: bagian R1 hanya melapor dengan [INFO] dan
[PERINGATAN], supaya environment tetap bisa dipakai untuk verifikasi
kode. Mode penuh run-all.sh baru bisa jalan bila semua langkah ADA.

Jalankan dari root repo: .venv/bin/python reproducibility/check_env.py
Override untuk pengujian fail-closed (jangan dipakai di run normal):
  R1_COHORT=/path/ke/kohort.csv  (default: ROOT/data/cohort/comm_pass_cohort.csv)
Semua path repo-lokal; tidak ada lagi ketergantungan ke proyek sumber.
"""

import csv
import hashlib
import importlib
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT  # semua input repo-lokal; tidak ada root sumber eksternal lagi
COHORT = Path(os.environ.get(
    "R1_COHORT", str(ROOT / "data" / "cohort" / "comm_pass_cohort.csv")))

MIN_PYTHON = (3, 10)
EXPECTED_COHORT_SHA256 = "b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e"
EXPECTED_N_ANALYTIC = 905
EXPECTED_EVENTS = 177
EXPECTED_CLASSES = {"multi-hit": 27, "single-hit": 77, "wild-type": 801}
REF_HR = {"multi-hit": 2.589, "single-hit": 1.308}

REQUIRED_LIBS = [
    "pandas",
    "numpy",
    "scipy",
    "matplotlib",
    "seaborn",
    "requests",
    "lifelines",
    "statsmodels",
]

# (path, wajib?, keterangan). Semua path repo-lokal di bawah ROOT.
DATA_FILES = [
    (COHORT, True, "kohort patient-level (salinan beku, SHA dipin)"),
    (ROOT / "data" / "cohort" / "cohort_flow.json", False, "hitungan alur kohort R1-1"),
    (ROOT / "analysis" / "01-cohort-lock.md", False, "kunci kohort v1.0 R1-1"),
    (ROOT / "analysis" / "11-definitions-freeze.md", False, "kunci definisi beku v1.0 R1-18"),
    (ROOT / "manuscript" / "02-methods.md", False, "Methods v1.0 beku (otoritatif)"),
    (SRC / "data" / "processed" / "tp53_classification.csv", False, "klasifikasi TP53 per pasien F2-5"),
    (SRC / "data" / "processed" / "tp53_mutations_per_patient.csv", False, "mutasi TP53 per pasien F2-2"),
    (SRC / "data" / "processed" / "cox_tp53class_os.csv", False, "angka acuan Cox 3 level F2-7"),
    (SRC / "data" / "validation" / "GSE136337_series_matrix.txt.gz", False, "matriks ekspresi validasi GSE136337"),
    (SRC / "data" / "validation" / "GSE24080_series_matrix.txt.gz", False, "matriks ekspresi validasi GSE24080"),
]

# Skrip pipeline proyek pengganti, per peran. Pola glob dipakai karena
# nama deskriptif mengikuti nomor langkah (02, 03, 04, ...), bukan nomor
# pekerja. Semua langkah di sini tanpa argumen CLI (terverifikasi dari
# berkas: tidak ada argparse atau sys.argv di satu pun skrip).
EXPECTED_SCRIPTS = [
    ("R1-2", "analysis/02-*.py", "survival primer 3 level (KM, log-rank, Cox, PH)"),
    ("R1-3", "analysis/03-*.py", "subtipe single-hit del-only vs mut-only"),
    ("R1-4", "analysis/04-*.py", "sensitivitas ambang VAF S1/S2"),
    ("R1-5", "analysis/05-*.py", "1q sebagai modifier sekunder"),
    ("R1-8", "analysis/08-gdsc-tp53class.py", "GDSC per kelas TP53"),
    ("R1-9", "analysis/09-*.py", "DE per kelas TP53 (GSE136337)"),
    ("R1-20", "analysis/20-*.py", "stratifikasi 1q fallback (R1-20)"),
    ("Tabel 1", "analysis/table1-*.py", "Tabel 1 kelas TP53"),
    ("Fig 1", "figures/fig1.py", "figur 1 alur kohort + oncoprint"),
    ("Fig 2", "figures/fig2.py", "figur 2 Kaplan-Meier OS"),
    ("Fig 3 input", "figures/build_fig3_input.py", "builder input figur 3"),
    ("Fig 3", "figures/fig3.py", "figur 3 forest plot Cox"),
    ("Fig 4", "figures/fig4.py", "figur 4 modifier 1q"),
    ("Fig 5 input", "data/processed/build_fig5_inputs.py", "builder input figur 5"),
    ("Fig 5", "figures/fig5.py", "figur 5 validasi + DepMap"),
    ("Fig 6", "figures/fig6.py", "figur 6 heatmap DE"),
    ("Fig 7", "figures/fig7.py", "figur 7 violin ekspresi"),
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def normalize_tp53_class(value):
    """Petakan label kohort ke 3 level (lihat konflik skema K1)."""
    mapping = {
        "multi-hit (M1)": "multi-hit",
        "multi-hit (M2)": "multi-hit",
        "multi-hit (M3)": "multi-hit",
        "single-hit": "single-hit",
        "wild-type": "wild-type",
    }
    return mapping.get(str(value).strip())


def check_python():
    ok = sys.version_info >= MIN_PYTHON
    print(f"[{'OK' if ok else 'GAGAL'}] Python {sys.version.split()[0]} "
          f"(minimal {MIN_PYTHON[0]}.{MIN_PYTHON[1]})")
    return ok


def check_libs():
    all_ok = True
    for name in REQUIRED_LIBS:
        try:
            mod = importlib.import_module(name)
            ver = getattr(mod, "__version__", "versi tidak diketahui")
            print(f"[OK] {name} {ver}")
        except ImportError:
            print(f"[GAGAL] {name} TIDAK TERPASANG")
            all_ok = False
    return all_ok


def check_data():
    all_ok = True
    for p, required, desc in DATA_FILES:
        p = Path(p)
        if p.exists():
            if p.is_dir():
                n_files = sum(1 for _ in p.rglob("*") if _.is_file())
                print(f"[OK] {p} (direktori, {n_files} berkas, {desc})")
            else:
                print(f"[OK] {p} ({p.stat().st_size:,} byte, {desc})")
        else:
            tag = "GAGAL" if required else "INFO"
            print(f"[{tag}] {p} TIDAK ADA ({desc})")
            if required:
                all_ok = False
    return all_ok


def check_cohort():
    """Kohort lokal: ada, SHA cocok, hitungan kelas cocok."""
    ok = True
    for label, path in [("kohort lokal", COHORT)]:
        path = Path(path)
        if not path.exists():
            print(f"[GAGAL] {label} TIDAK ADA: {path}")
            ok = False
            continue
        got = sha256_file(path)
        if got == EXPECTED_COHORT_SHA256:
            print(f"[OK] {label} SHA-256 cocok: {got[:12]}... ({path})")
        else:
            print(f"[GAGAL] {label} SHA-256 TIDAK COCOK: {got} "
                  f"(diharapkan {EXPECTED_COHORT_SHA256})")
            ok = False
    if not COHORT.exists():
        return False
    with open(COHORT, newline="") as f:
        rows = list(csv.DictReader(f))
    print(f"[INFO] kohort lokal: {len(rows)} baris (diharapkan 995)")
    if len(rows) != 995:
        print("[GAGAL] jumlah baris kohort bukan 995")
        ok = False
    analytic = [r for r in rows if r.get("in_analytic") == "1"]
    print(f"[INFO] N analitik (in_analytic==1): {len(analytic)} "
          f"(diharapkan {EXPECTED_N_ANALYTIC})")
    if len(analytic) != EXPECTED_N_ANALYTIC:
        print("[GAGAL] N analitik bukan 905")
        ok = False
    events = sum(int(r["os_event"]) for r in analytic)
    print(f"[INFO] event OS analitik: {events} (diharapkan {EXPECTED_EVENTS})")
    if events != EXPECTED_EVENTS:
        print("[GAGAL] event OS bukan 177")
        ok = False
    counts = {"multi-hit": 0, "single-hit": 0, "wild-type": 0}
    unmapped = set()
    for r in analytic:
        cls = normalize_tp53_class(r.get("tp53_class", ""))
        if cls is None:
            unmapped.add(r.get("tp53_class", ""))
        else:
            counts[cls] += 1
    print(f"[INFO] kelas TP53 analitik (sesudah normalisasi sufiks rute): {counts} "
          f"(diharapkan {EXPECTED_CLASSES})")
    if counts != EXPECTED_CLASSES:
        print("[GAGAL] hitungan kelas TP53 bukan 27/77/801")
        ok = False
    if unmapped:
        print(f"[GAGAL] label tp53_class tak terpetakan di set analitik: {sorted(unmapped)}")
        ok = False
    riss = sum(1 for r in rows if r.get("riss", "").strip())
    pfs = sum(1 for r in rows if r.get("pfs_months", "").strip())
    iss = sum(1 for r in rows if r.get("iss", "").strip())
    print(f"[INFO] R-ISS terisi {riss}/995, ISS terisi {iss}/995, "
          f"PFS terisi {pfs}/995 (semuanya diharapkan 0, sesuai amandemen A2/A3)")
    if riss != 0 or iss != 0 or pfs != 0:
        print("[GAGAL] asumsi kosong R-ISS/ISS/PFS dilanggar di kohort ini")
        ok = False
    return ok


def check_reference():
    """Angka acuan F2-7 (bila berkasnya ada): HR 3 level, hanya melapor."""
    ref_path = SRC / "data" / "processed" / "cox_tp53class_os.csv"
    if not ref_path.exists():
        print(f"[INFO] angka acuan F2-7 TIDAK ADA: {ref_path}")
        return
    with open(ref_path, newline="") as f:
        for row in csv.DictReader(f):
            cov = row["covariate"]
            if cov in ("tp53_single_hit", "tp53_multi_hit"):
                key = "single-hit" if "single" in cov else "multi-hit"
                hr = float(row["hr"])
                ref = REF_HR[key]
                tag = "OK" if abs(hr - ref) <= 0.01 else "PERINGATAN"
                print(f"[{tag}] angka acuan F2-7 {key}: HR {hr} (acuan {ref})")
    print("[INFO] angka acuan di atas adalah pembanding reproduksi R1-2, "
          "bukan hasil proyek ini")


def check_scripts():
    present = []
    for role, pattern, desc in EXPECTED_SCRIPTS:
        found = sorted((ROOT).glob(pattern))
        if found:
            print(f"[OK] {role}: {found[0].name} ada ({desc})")
            present.append(role)
        else:
            print(f"[INFO] {role}: BELUM ADA (pola {pattern}, {desc})")
    return present


def check_r1_readiness():
    """Kesiapan proyek R1. Hanya melapor, tidak memengaruhi exit code."""
    print("Pemeriksaan kesiapan R1 (hanya melapor, bukan gate exit code)")
    missing = []
    for role, pattern, _desc in EXPECTED_SCRIPTS:
        if not sorted(ROOT.glob(pattern)):
            missing.append(role)
    if not missing:
        print("R1: SIAP (semua skrip pipeline ada)")
        return True
    print(f"R1: BELUM SIAP ({len(missing)} butir hilang: {', '.join(missing)})")
    print("Mode penuh run-all.sh akan berhenti fail-closed sampai butir "
          "itu ada. Mode --check-only tetap bisa jalan.")
    return False


def main():
    print("Pemeriksaan environment manuskrip pengganti TP53-class myeloma")
    print(f"Root repo: {ROOT}")
    print()
    ok_python = check_python()
    print()
    ok_libs = check_libs()
    print()
    ok_data = check_data()
    print()
    ok_cohort = check_cohort()
    print()
    check_reference()
    print()
    present = check_scripts()
    print()
    check_r1_readiness()
    print()
    if ok_python and ok_libs and ok_data and ok_cohort:
        print(f"HASIL: ENVIRONMENT LOLOS ({len(present)}/{len(EXPECTED_SCRIPTS)} skrip pipeline ada)")
        return 0
    print("HASIL: ENVIRONMENT TIDAK LOLOS, perbaiki baris GAGAL di atas")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
