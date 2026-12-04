#!/usr/bin/env bash
# run-all.sh: menjalankan seluruh pipeline analisis manuskrip pengganti
# TP53-class myeloma secara berurutan, dari root repo baru.
#
# Versi R1 (3 Desember 2026, Pekerja R1-28). Adaptasi dari run-all.sh
# fase 2 proyek double-hit (F2-32). Perbedaan utama:
#
#   - Paparan primer BUKAN lagi double-hit 4 kelompok, melainkan kelas
#     TP53 3 level (multi-hit vs single-hit vs wild-type, wild-type
#     referensi). Model primer AMENDED (A2, freeze v1.0 R1-18): Cox OS =
#     kelas TP53 3 level + usia per 10 tahun SAJA, TANPA R-ISS.
#     PFS DIHAPUS (A3): tidak ada analisis PFS di proyek ini.
#   - Tidak ada mode self-test/example sintetis. Semua langkah memakai
#     data nyata; verifikasi reproduksi tinggal di dalam skrip R1-2
#     (02-survival-primary.py membandingkan HR dengan acuan F2-7 dan
#     gagal bila menyimpang lebih dari toleransi).
#   - Kohort TIDAK dibangun ulang di proyek ini. Kohort patient-level
#     adalah salinan lokal data/cohort/comm_pass_cohort.csv (SHA-256
#     dipin, lihat bawah). Pipeline hanya memakai salinan lokal itu dan
#     berhenti fail-closed bila berkasnya hilang atau SHA tidak cocok.
#     Mode --real-cohort memverifikasi SHA itu sebelum menjalankan apa
#     pun dan berhenti fail-closed bila kohort hilang atau SHA tidak cocok.
#
# Model primer (beku, docs/definitions-freeze.md v1.0, R1-18):
#   Cox OS, kovariat tp53_single_hit, tp53_multi_hit, age_per_10y.
#   N analitik 905, event OS 177, median follow-up reverse KM 29,4 bulan.
#   Acuan F2-7 (lifelines 0.30.0): multi-hit HR 2,589 (1,400-4,786,
#   p=0,0024); single-hit HR 1,308 (0,833-2,054, p=0,244).
#   EPV 59 (177 event / 3 parameter). Bootstrap 1.000 resample.
#
# Kohort (kunci R1-1, analysis/01-cohort-lock.md):
#   GDC MMRF-COMMPASS, rilis IA11 (BUKAN IA22, BUKAN cBioPortal),
#   995 baris, SHA-256 b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e.
#   N analitik 905 (in_analytic==1); kelas 27 multi-hit / 77 single-hit /
#   801 wild-type; R-ISS, ISS, PFS kosong 0/995.
#
# Konflik skema (ringkas; detail di README seksi 8):
#   K1: tp53_class membawa sufiks rute "multi-hit (M1)"/"(M2)"; samakan
#     dengan "multi-hit" dulu (pemetaan ada di 02-survival-primary.py
#     dan check_env.py), jangan bandingkan langsung dengan "multi-hit".
#   K2: dua kode hilang tp53_class ("" dan "unknown"); filter resmi
#     adalah in_analytic==1, bukan tp53_class tidak kosong.
#   K3: 06-survival.py proyek lama menuntut R-ISS dan PFS tidak hilang,
#     sehingga N=0 pada kohort ini. Jangan pakai 06 apa adanya; R1-2
#     adalah skrip adaptasi yang benar untuk kohort ini.
#   K4: skema 07-interaction.py lama (os_time, age, riss numerik) tidak
#     cocok dengan kolom kohort (os_months, age_years). Interaksi bukan
#     lagi analisis primer (pensiun bersama pivot); tidak ada langkah 07
#     di pipeline ini.
#
# Langkah 6 (DE per kelas TP53) butuh berkas eksternal yang TIDAK
# termasuk di repo ini: matriks seri GEO GSE136337
# (data/validation/GSE136337_series_matrix.txt.gz) dan tabel Worker 11
# (analysis/11-de-output/). Langkah itu berhenti fail-closed bila
# berkasnya belum ada; langkah lain tidak terpengaruh bila dijalankan
# satu per satu. Lihat README seksi "Known limitation".
#
# Urutan pipeline (semua langkah tanpa argumen CLI, terverifikasi):
#   0. reproducibility/check_env.py
#   1. analysis/02-survival-primary.py          (R1-2, survival primer)
#   2. analysis/03-singlehit-subtypes.py       (R1-3, subtipe single-hit)
#   3. analysis/04-vaf-sensitivity.py          (R1-4, sensitivitas VAF S1/S2)
#   4. analysis/05-1q-modifier.py              (R1-5, 1q modifier sekunder)
#   5. analysis/08-gdsc-tp53class.py           (R1-8, GDSC per kelas TP53)
#   6. analysis/09-de-tp53class.py             (R1-9, DE per kelas TP53)
#   7. analysis/20-1q-modifier-stratified.py   (R1-20, stratifikasi 1q fallback)
#   8. analysis/table1-tp53class-compute.py    (Tabel 1 kelas TP53)
#   9. figures/build_fig3_input.py             (input Figur 3, dari output 02/05/20)
#   10. figures/fig1.py                        (Figur 1 alur kohort + oncoprint)
#   11. figures/fig2.py                        (Figur 2 Kaplan-Meier OS)
#   12. figures/fig3.py                        (Figur 3 forest plot Cox)
#   13. data/processed/build_fig5_inputs.py    (input Figur 5, dari data beku)
#   14. figures/fig4.py                        (Figur 4 modifier 1q)
#   15. figures/fig5.py                        (Figur 5 validasi + DepMap)
#   16. figures/fig6.py                        (Figur 6 heatmap DE)
#   17. figures/fig7.py                        (Figur 7 violin ekspresi)
#
# Perilaku bila ada skrip yang BELUM ADA: berhenti dengan error
# (fail-closed), tidak berpura-pura sukses. Bila satu langkah gagal
# (misalnya data input tidak ada), pipeline berhenti di langkah itu
# dan log menunjukkan penyebabnya.
#
# Pemakaian:
#   bash reproducibility/run-all.sh [--check-only] [--python PYTHON] [--real-cohort]
#   --check-only : hanya laporkan status tiap langkah dan kohort, tanpa menjalankan apa pun
#   --python     : interpreter Python yang dipakai (default: python3)
#   --real-cohort: mode ketat; verifikasi SHA-256 kohort sebelum apa pun, lalu jalankan langkah di atas
# Contoh:
#   bash reproducibility/run-all.sh --check-only
#   bash reproducibility/run-all.sh --check-only --real-cohort
#   bash reproducibility/run-all.sh --python .venv/bin/python --real-cohort

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

PYTHON="python3"
CHECK_ONLY=0
REAL_COHORT=0

while [ $# -gt 0 ]; do
  case "$1" in
    --check-only)
      CHECK_ONLY=1
      shift
      ;;
    --python)
      PYTHON="$2"
      shift 2
      ;;
    --real-cohort)
      REAL_COHORT=1
      shift
      ;;
    -h|--help)
      sed -n '2,100p' "$0"
      exit 0
      ;;
    *)
      echo "ERROR: argumen tidak dikenal: $1" >&2
      echo "Pemakaian: bash reproducibility/run-all.sh [--check-only] [--python PYTHON] [--real-cohort]" >&2
      exit 2
      ;;
  esac
done

EXPECTED_SHA="b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e"

# ---- Resolusi kohort (gate fail-closed di semua mode) ----
# Hanya salinan lokal di repo ini yang dipakai. Bila R1_COHORT diset
# eksplisit, jalur itu WAJIB ada; tidak ada fallback diam-diam.
if [ -n "${R1_COHORT:-}" ]; then
  COHORT="$R1_COHORT"
  if [ ! -f "$COHORT" ]; then
    echo "HILANG: kohort patient-level tidak ditemukan di $COHORT (R1_COHORT diset eksplisit)." >&2
    echo "ERROR: pipeline berhenti fail-closed. Kohort adalah input semua langkah; jangan lanjutkan tanpa kohort." >&2
    exit 2
  fi
else
  COHORT="$ROOT/data/cohort/comm_pass_cohort.csv"
  if [ ! -f "$COHORT" ]; then
    echo "HILANG: kohort patient-level tidak ditemukan di $ROOT/data/cohort/comm_pass_cohort.csv." >&2
    echo "ERROR: pipeline berhenti fail-closed. Kohort adalah input semua langkah; jangan lanjutkan tanpa kohort." >&2
    exit 2
  fi
fi
if [ "$REAL_COHORT" -eq 1 ]; then
  GOT_SHA="$(sha256sum "$COHORT" | awk '{print $1}')"
  if [ "$GOT_SHA" != "$EXPECTED_SHA" ]; then
    echo "HILANG: SHA-256 kohort TIDAK COCOK: $GOT_SHA (diharapkan $EXPECTED_SHA)." >&2
    echo "ERROR: mode --real-cohort berhenti fail-closed. Kohort yang dipakai bukan kohort terkunci R1-1." >&2
    exit 2
  fi
  echo "Kohort OK: $COHORT (SHA-256 cocok dengan kunci R1-1)."
fi

# Format tiap baris: nomor|pola glob skrip|argumen|mode|deskripsi
# Semua skrip pipeline proyek ini tanpa argumen CLI (terverifikasi:
# tidak ada argparse atau sys.argv di satu pun skrip). Argumen "-"
# berarti dijalankan tanpa argumen.
STEPS=(
  "0|reproducibility/check_env.py|-|real|Pemeriksaan environment"
  "1|analysis/02-*.py|-|real|Survival primer 3 level (R1-2)"
  "2|analysis/03-*.py|-|real|Subtipe single-hit del-only vs mut-only (R1-3)"
  "3|analysis/04-*.py|-|real|Sensitivitas ambang VAF S1/S2 (R1-4)"
  "4|analysis/05-*.py|-|real|1q sebagai modifier sekunder (R1-5)"
  "5|analysis/08-gdsc-tp53class.py|-|real|GDSC per kelas TP53 (R1-8)"
  "6|analysis/09-*.py|-|real|DE per kelas TP53 (R1-9)"
  "7|analysis/20-*.py|-|real|Stratifikasi 1q fallback (R1-20)"
  "8|analysis/table1-*.py|-|real|Tabel 1 kelas TP53"
  "9|figures/build_fig3_input.py|-|real|Input Figur 3 (dari output 02/05/20)"
  "10|figures/fig1.py|-|real|Figur 1 alur kohort + oncoprint"
  "11|figures/fig2.py|-|real|Figur 2 Kaplan-Meier OS"
  "12|figures/fig3.py|-|real|Figur 3 forest plot Cox"
  "13|data/processed/build_fig5_inputs.py|-|real|Input Figur 5 (dari data beku)"
  "14|figures/fig4.py|-|real|Figur 4 modifier 1q"
  "15|figures/fig5.py|-|real|Figur 5 validasi + DepMap"
  "16|figures/fig6.py|-|real|Figur 6 heatmap DE"
  "17|figures/fig7.py|-|real|Figur 7 violin ekspresi"
)

# Resolusi pola glob ke satu berkas (yang pertama menurut urutan abjad).
resolve_script() {
  local pattern="$1"
  local found
  found="$(ls $ROOT/$pattern 2>/dev/null | head -n 1 || true)"
  echo "$found"
}

missing=0
declare -a RESOLVED
for entry in "${STEPS[@]}"; do
  n="${entry%%|*}"
  rest="${entry#*|}"
  pattern="${rest%%|*}"
  rest2="${rest#*|}"
  args="${rest2%%|*}"
  rest3="${rest2#*|}"
  mode="${rest3%%|*}"
  desc="${rest3#*|}"
  script="$(resolve_script "$pattern")"
  RESOLVED+=("$script")
  if [ -n "$script" ] && [ -f "$script" ]; then
    echo "Langkah $n: ADA    [$mode] ${script#$ROOT/} ($desc)"
  else
    echo "Langkah $n: BELUM ADA  [$mode] $pattern ($desc)"
    missing=$((missing + 1))
  fi
done

if [ "$CHECK_ONLY" -eq 1 ]; then
  echo "Mode --check-only: tidak ada skrip yang dijalankan."
  echo "Kohort: $COHORT"
  if [ "$missing" -gt 0 ]; then
    echo "Status: $missing dari ${#STEPS[@]} langkah BELUM ADA. Pipeline belum bisa jalan penuh."
    exit 1
  fi
  if [ "$REAL_COHORT" -eq 1 ]; then
    echo "Status: semua langkah ADA, kohort ADA dan SHA-256 cocok."
  else
    echo "Status: semua langkah ADA, kohort ADA."
  fi
  exit 0
fi

if [ "$missing" -gt 0 ]; then
  echo "ERROR: pipeline berhenti fail-closed. $missing dari ${#STEPS[@]} skrip BELUM ADA." >&2
  echo "Jalankan 'bash reproducibility/run-all.sh --check-only' untuk daftar lengkap." >&2
  exit 2
fi

LOGDIR="$ROOT/reproducibility/logs"
mkdir -p "$LOGDIR" "$ROOT/results"
LOGFILE="$LOGDIR/run-$(date +%Y%m%d-%H%M%S).log"

log() {
  echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOGFILE"
}

log "Mulai pipeline TP53-class myeloma. Log: $LOGFILE"
log "Python: $PYTHON ($("$PYTHON" --version 2>&1))"
log "Kohort: $COHORT"
if [ "$REAL_COHORT" -eq 1 ]; then
  log "Mode: --real-cohort (ketat, SHA-256 kohort terverifikasi)"
else
  log "Mode: default (data nyata; tidak ada langkah sintetis di pipeline ini)"
fi
log "PERINGATAN: semua langkah memakai data nyata CoMMpass IA11. Output langkah 1 adalah hasil primer (HR 3 level)."

i=0
for entry in "${STEPS[@]}"; do
  n="${entry%%|*}"
  rest="${entry#*|}"
  pattern="${rest%%|*}"
  rest2="${rest#*|}"
  args="${rest2%%|*}"
  rest3="${rest2#*|}"
  mode="${rest3%%|*}"
  desc="${rest3#*|}"
  script="${RESOLVED[$i]}"
  i=$((i + 1))
  log "Langkah $n [$mode]: ${script#$ROOT/} ($desc)"
  "$PYTHON" "$script" 2>&1 | tee -a "$LOGFILE"
  log "Langkah $n selesai."
done

log "Pipeline selesai. Hasil di $ROOT/analysis/02-outputs/, $ROOT/figures/, dan output tiap skrip."
