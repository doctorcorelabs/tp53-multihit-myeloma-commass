# Kunci Definisi Beku - Kelas TP53 Myeloma (Satu Halaman untuk Semua Pekerja)

**Versi:** FROZEN v1.0, 3 Desember 2026, Pekerja R1-18
**Proyek:** TP53 Multi-Hit Versus Single-Hit and Wild-Type in Multiple Myeloma: A CoMMpass Prognostic Analysis (proyek pengganti; judul kerja)
**Sumber otoritatif:** `manuscript/02-methods.md` v1.0 (beku). Bila ada yang bertentangan dengan berkas ini, Methods v1.0 yang berlaku.
**Diadaptasi dari:** Proyek double-hit, Methods v2.0 (F2-19) + kunci definisi v2.0. Semua perubahan dicatat sebagai amandemen A1-A8 di Methods Seksi 2.13.
**Aturan gaya:** 0 em dash di semua berkas proyek.

## 1. Sumber data (beku)

- GDC proyek MMRF-COMMPASS, open access, rilis IA11, 995 kasus. Akses 3 Des 2026.
- BUKAN cBioPortal (CoMMpass tidak ada di sana; 554 studi, `mmrf` HTTP 404).
- BUKAN IA22 (IA22 adalah rilis publikasi Skerget dkk. 2024, PMID 39160255; tidak ada klaim kesetaraan dengan GDC).
- MAF: 1.091 berkas (959 kasus), unduhan lengkap 1.091/1.091. Segmen CN: 1.010 berkas open (908 kasus), unduhan lengkap 1.010/1.010. Gabungan keduanya: 906 kasus. Batas atas N analitik: 906.
- **N analitik beku: 905.** Dikeluarkan 90 pasien (89 kelas TP53 unknown, 34 di antaranya tanpa berkas MAF maupun segmen, plus 1 pasien wild-type dengan OS tidak valid, MMRF_1994).
- Build genom: GRCh38 (terverifikasi dari kolom NCBI_Build MAF, F2-3). BUKAN hg19.
- Koreksi hitungan: wild-type analitik 801, BUKAN 802. Angka 802 adalah hitungan di berkas penuh 995 baris, termasuk MMRF_1994 yang dikeluarkan.

## 2. Kelas TP53 3 level v1.0 (Pekerja 4, Nesnadna 2025) - PAPARAN PRIMER

| Rute | Kriteria |
|---|---|
| M1 | del17p (CN=1) DAN >= 1 mutasi TP53 patogenik |
| M2 | >= 2 mutasi TP53 patogenik |
| M3 | Delesi homozigot TP53 (CN=0) saja |

| Kelas | Kriteria | n analitik | Event OS |
|---|---|---|---|
| Multi-hit | Rute M1, M2, atau M3 terpenuhi | 27 (M1 25, M2 2, M3 0) | 11 |
| Single-hit | Tepat 1 hit (del17p saja, atau tepat 1 mutasi saja) | 77 | 22 |
| Wild-type (referensi) | Tanpa del17p dan tanpa mutasi | 801 | 144 |

- Total event OS: 177 dari 905. Perbandingan primer: multi-hit vs wild-type. Sekunder: single-hit vs wild-type, multi-hit vs single-hit.
- Prioritas rute bila pasien memenuhi lebih dari satu rute multi-hit: M3, lalu M1, lalu M2. Tiap pasien dihitung sekali di total multi-hit. Catatan: 4 pasien analitik membawa >= 2 mutasi patogenik, tetapi hanya 2 diklasifikasi lewat rute M2, karena 2 lainnya sudah memenuhi rute M1.
- Single-hit = tepat 1 hit. Wild-type = tanpa del17p dan tanpa mutasi. Unknown = del17p atau data mutasi hilang (kecuali rute M2/M3 sudah terpenuhi).
- Hanya mutasi patogenik/likely pathogenic yang dihitung. VUS dan synonymous dibuang, jumlahnya dilaporkan di QC.
- VAF primer >= 0,05. Sensitivitas S1: VAF >= 0,10 (klasifikasi penuh diulang, dilaporkan berdampingan; di proyek sumber S1 mengubah multi-hit 27 menjadi 26).
- VAF kumulatif >= 0,50 hanya flag S2 (deskriptif). TIDAK PERNAH mengubah kelas primer.
- Istilah "TP53 loss" DILARANG sebagai kriteria. Hanya rute M1/M2/M3 yang berlaku.
- del17p dari segmen: CN = 2 x 2^(segment mean); CN < 0,5 = 0; 0,5 s.d. < 1,5 = 1; 1,5 s.d. < 2,5 = 2. Teramati analitik: del17p (CN=1) 90 pasien; CN=0 nol pasien.
- Aturan n kecil: multi-hit n=27 dengan 11 event MELEWATI ambang prasetel (20 pasien / 10 event), jadi perbandingan primer tidak dilabeli eksploratori atas dasar ukuran.

## 3. 1q gain v1.0 (Pekerja 5) - VARIABEL SEKUNDER, BUKAN PAPARAN PRIMER

| Istilah | Arti | Kopi 1q21 |
|---|---|---|
| Normal | Tanpa gain 1q21 | 2 |
| Gain | Tepat 3 kopi | 3 |
| Amplifikasi | 4 kopi atau lebih | 4+ |
| 1q+ | Gain ATAU amplifikasi | 3+ |

- Paparan primer proyek ini TIDAK memuat 1q. 1q hanya dipakai di analisis sekunder prasetel (Seksi 6).
- Jangkar: lokus 1q21, gen CKS1B. Segmen: CN = 2 x 2^(segment mean), window chr1:149.000.000-156.000.000 (valid GRCh38 dan GRCh37); < 2,5 normal, 2,5 s.d. < 3,5 gain, >= 3,5 amplifikasi. GISTIC diutamakan bila tersedia (1 = gain, 2 = amplifikasi).
- Copy number TIDAK PERNAH diimputasi. Pasien tanpa hasil CNA 1q21 = missing di analisis sekunder 1q, dikeluarkan dari analisis itu, dihitung di diagram alir.
- Deskriptif analitik: 1q+ 213/905 (23,5 persen; gain 178, amplifikasi 35), normal 692. Di bawah publikasi IA22 35,2 persen; dicatat sebagai temuan data.
- **Butir terbuka (hanya menghalangi analisis sekunder 1q, bukan analisis primer):** call 1q belum tereksiliasi penuh antara build kohort F2-4 dan klasifikasi F2-5 (5 tidak sepakat biner, 7 tidak sepakat tiga kategori dari 908 kasus; semuanya kasus multi-file alikuot, tidak satu pun pasien multi-hit). Aturan pemilihan alikuot wajib dibekukan sebelum hasil sekunder 1q dibekukan.

## 4. Kelompok paparan dan outcome

- Paparan primer: kelas TP53 3 level (wild-type referensi, single-hit, multi-hit). Perbandingan primer: multi-hit vs wild-type.
- Tidak ada grup "double-hit" di naskah ini. Grup double-hit proyek lama (TP53 multi-hit DAN 1q+, n=5, eksploratori) hanya muncul di silang 6 grup sebagai analisis sekunder, dan di rasional proyek pengganti.
- OS = primer (diagnosis ke kematian; sensor di kontak terakhir). Median follow-up dihitung reverse Kaplan-Meier.
- **PFS DIHAPUS (Amandemen A3).** Semua field progresi GDC kosong (0/995 kasus) dan 0 dari 9.049 catatan follow-up memuat tanggal progresi. Tidak ada analisis PFS di naskah ini, tidak ada nilai PFS yang diestimasi atau diimputasi.

## 5. Model Cox (satu spesifikasi primer, AMANDEMEN A2)

- **M1 (primer):** kelas TP53 (single-hit dan multi-hit vs wild-type) + usia per 10 tahun SAJA. TIDAK ADA yang lain: tanpa R-ISS, tanpa ISS, tanpa sex, tanpa t(4;14), tanpa t(14;16), tanpa LDH, tanpa del17p, tanpa 1q+, tanpa kelas terapi.
- Alasan: R-ISS, ISS, era terapi, dan sex semuanya 0 dari 995 di ekstrak klinis GDC. Tidak satu pun diimputasi atau diasumsikan. Naskah menyebut model ini "age-adjusted only" di mana pun model disebut, tidak pernah "R-ISS-adjusted".
- **M3 (sekunder, interaksi):** TP53 multi-hit biner + 1q+ + produk keduanya + usia/10 tahun. RERI, AP, S dengan CI bootstrap. Interaksi adalah analisis sekunder di proyek ini (di proyek lama tidak signifikan: HR multiplikatif 3,28, 95 persen CI 0,91-11,82, p=0,069); tidak ada klaim sinergi dari sini.
- Bootstrap: 1.000 resample untuk semua prosedur.
- Uji PH: residual Schoenfeld global + per kovariat + plot log-log. EPV dilaporkan; M1 punya 177 event / 3 parameter = 59.
- Ties Breslow. Tidak ada seleksi stepwise.

## 6. Sensitivitas prasetel + validasi

1. TP53 multi-hit biner (multi-hit vs single-hit + wild-type). 2. Silang 6 grup (kelas TP53 x 1q+). 3. M1 + 1q+ sebagai kovariat tambahan. 4. 1q tiga level disilangkan dengan kelas TP53. 5. VAF S1/S2. 6. Usia dengan restricted cubic splines. 7. Model terstratifikasi bila ada kovariat melanggar PH.
- Imputasi ganda: TIDAK BERLAKU untuk model primer (usia lengkap 905/905, paparan lengkap menurut konstruksi di set analitik).
- Validasi internal: C-index koreksi optimisme + calibration slope via bootstrap 1.000 resample.
- Validasi eksternal: definisi primer 3 level TIDAK DAPAT divalidasi di GSE136337/GSE24080 (keduanya tanpa sekuensing TP53). Analisis proksi del17p saja di GSE136337 boleh dilaporkan sebagai pendukung, BUKAN sebagai validasi definisi primer.
- Diskriminasi: C-index model usia saja vs usia + kelas TP53; NRI/IDI horizon OS 36 bulan; AUC time-dependent 3 dan 5 tahun; kalibrasi di tertil risiko.

## 7. Gate (jangan dikarang angkanya)

- **Terselesaikan di freeze ini (jangan dibuka ulang tanpa amandemen):** N analitik 905 dengan hitungan kelas eksak; unduhan MAF 1.091/1.091 dan segmen 1.010/1.010 lengkap; build GRCh38 terverifikasi; PFS dihapus lewat amandemen A3; model primer diamandemen ke usia saja (A2).
- **Masih terbuka:** nomor GDC Data Release; tanggal cutoff data dan field tanggal indeks OS; rekonsiliasi call 1q (hanya untuk sekunder); penentuan IRB bila diperlukan; pernyataan power pada run pertama (rumus Schoenfeld, N 905, kelas 27/77/801, 177 event).
- Estimasi perencanaan lama "30-50 pasien double-hit dari 1.100" DICABUT sejak proyek lama dan tidak berlaku di sini.

## 8. Daftar larangan (jangan ditulis di naskah mana pun)

- CoMMpass dari cBioPortal; study id `mmrf_cohort`; IA22 sebagai sumber data; klaim kesetaraan IA11 dengan IA22.
- "TP53 loss" sebagai kriteria multi-hit; VAF kumulatif sebagai bukti bi-alel.
- "Gain" berarti 3 kopi atau lebih (gain = tepat 3; 1q+ = 3 atau lebih).
- Model primer disebut "R-ISS-adjusted" atau "ISS-adjusted"; R-ISS/ISS/era/sex di model mana pun.
- Endpoint PFS atau sel PFS di tabel/figur proyek ini.
- Grup double-hit (n=5) sebagai grup paparan primer; klaim sinergi dari interaksi sekunder.
- Angka hasil dari data sintetis atau placeholder (fig2, fig3, self-test) sebagai hasil nyata.
- Klaim validasi eksternal definisi primer pada GSE136337/GSE24080 (keduanya tanpa sekuensing TP53).
- Wild-type analitik 802 (yang benar 801; 802 adalah hitungan di berkas penuh 995 baris).

## 9. Perangkat lunak (beku)

Python 3.12.3, lifelines 0.30.0, pandas 2.2.2, numpy 1.26.4, scipy 1.13.1, matplotlib 3.8.4 (skrip Pekerja 6, diadaptasi; koreksi G-2 3 Des 2026: lifelines 0.30.0 sesuai Methods 2.8 dan run_log R1-2, menggantikan 0.30.3; koreksi T-4 4 Des 2026: pandas 2.2.2, scipy 1.13.1, dan matplotlib 3.8.4 sesuai Methods 2.8, blok `versions` run_log F2-7 proyek sumber, dan import langsung di venv proyek, menggantikan 2.1.4/1.11.4/3.6.3 yang merupakan paket distro system Python dan bukan environment run). Skrip Pekerja 4/5 stdlib only (klasifikasi TP53 dipakai ulang tanpa perubahan; klasifikasi 1q hanya untuk sekunder). Skrip Pekerja 7 numpy/pandas/scipy only (hanya untuk M3 sekunder). R tidak dipakai. Versi dicatat di `run_log.json` tiap run; tidak ada field seed di run log karena tidak ada prosedur stokastik yang dijalankan (tidak ada bootstrap atau imputasi), jadi tidak ada seed yang dikonsumsi. Catatan: `reproducibility/requirements.txt` proyek sumber mem-pin versi yang sama (pandas 2.2.2, lifelines 0.30.0, scipy 1.13.1, matplotlib 3.8.4); angka primer dihitung dengan pin ini.

## 10. Log perubahan definisi

| Versi | Tanggal | Perubahan |
|---|---|---|
| v1.0 | 3 Des 2026 | Beku pertama proyek pengganti. Paparan primer = kelas TP53 3 level (A1); model primer = kelas TP53 + usia/10 th saja (A2); PFS dihapus (A3); grup double-hit dipensiunkan (A4); 1q jadi variabel sekunder (A5); N analitik beku 905 dengan hitungan kelas eksak, koreksi wild-type 801 (A6); build GRCh38 beku (A7); Gateway bukan sumber data (A8). Semua angka hitungan diverifikasi langsung dari `data/cohort/comm_pass_cohort.csv` proyek sumber. |
