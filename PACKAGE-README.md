# PACKAGE-README: Paket B3a Siap-Push (Repo Publik TP53)

Pekerja: P-B3A (paket awal) + B3a (repointing dan push).
Tanggal paket awal: 4 Desember 2026. Repointing + push: 4 Desember 2026.
Status: DIPUBLIKASIKAN di https://github.com/doctorcorelabs/tp53-multihit-myeloma-commass
(lihat seksi 7 untuk catatan repointing dan verifikasi push).
Sinkronisasi 5 Desember 2026: 26 berkas ditambahkan dalam satu commit
(S2 Cox, uji global PH, pernyataan power Schoenfeld, tabel DE/GSEA
primer CoMMpass, skrip + caption Figure 8 dan 9); lihat seksi 8.

Folder staging (kini root repo lokal):
`~/workspace/myeloma-tp53-class-manuscript/b3a-staging/`

## 1. Isi paket

- `README.md` - README repo publik (bahasa Inggris): isi repo, cara
  memperoleh data, cara menjalankan analisis, hasil yang diharapkan,
  lisensi MIT, URL repo. Naskah TIDAK termasuk dalam repo;
  README menyatakan naskah disiapkan dan diserahkan secara terpisah.
- `LICENSE` - lisensi MIT.
- `.gitignore` - mengecualikan `data/raw/`, `__pycache__`, `.venv`,
  `results/`, log, output pipeline, dan berkas eksternal besar.
- `analysis/` (11 skrip .py) - skrip beku proyek TP53: Cox primer (02),
  subtipe single-hit (03), sensitivitas VAF S1/S2 (04), 1q modifier dan
  hitung ulang interaksi double-hit (05), GDSC per kelas TP53 (08 dan
  08-generate), DE per kelas TP53 (09), stratifikasi 1q fallback (20),
  Tabel 1 (table1), plus dua modul beku yang dipakai skrip itu
  (`tp53-classify-frozen.py` untuk 04, `11-de-analysis.py` untuk 09).
  Sinkronisasi 5 Desember 2026 menambah: `12-s2-cox.py`,
  `global-ph-test.py` + `global-ph-test-results.json`,
  `sim-schoenfeld-power.py`, `schoenfeld-formula-power.py`,
  `sim-schoenfeld-power-results.json`, dan direktori `degsea/`
  (3 skrip, 3 tabel DE primer, 3 tabel GSEA primer, 3 summary JSON).
- `figures/` (9 skrip .py + 2 CSV input) - fig1 sampai fig7,
  build_fig3_input.py, fig-depmap-mdm2-by-tp53-en.py, serta
  fig6-input.csv dan fig7-input.csv (input beku fig6/fig7).
  Sinkronisasi 5 Desember 2026 menambah skrip + caption Figure 8
  (volcano) dan Figure 9 (GSEA); PNG figur tidak termasuk.
- `reproducibility/` - requirements.txt (pin versi), check_env.py,
  run-all.sh (18 langkah, termasuk build_fig3_input, fig4, build_fig5_inputs,
  dan fig5).
- `data/cohort/` - kohort analitik beku comm_pass_cohort.csv (995 baris)
  dan cohort_flow.json.
- `data/manifests/` - 4 manifest GDC (2.101 berkas). Data mentah GDC
  TIDAK disalin (1.091 MAF + 1.010 segmen).
- `data/processed/` - salinan provenance input yang dibaca skrip beku:
  tp53_classification.csv, tp53_mutations_per_patient.csv,
  q1_classification.csv, gdc_cases_clinical.json, gdc_project_mmrf.json,
  10-gdsc-myeloma-cohort.csv, 10-gdsc-myeloma-perline-auc.csv,
  tp53_classify_input.csv, de_input_real.csv, cox_tp53class_os.csv,
  cox_multivariable_os.csv, fig5_validation_f2-25.csv,
  fig5_depmap_f2-25.csv, 09-myeloma-cohort.csv, 09-panel-results.csv,
  build_fig5_inputs.py.
- `scripts/download/f2-1-download.py` - skrip unduh GDC (verbatim dari
  proyek double-hit, pekerja F2-1): GET
  `https://api.gdc.cancer.gov/data/{file_id}` per berkas, retry maks 3x,
  resume berdasarkan ukuran berkas. Sudah diarahkan ke
  `data/manifests/` dan `data/raw/` repo ini (lihat seksi 7).
- `scripts/source-project/07-interaction.py` - skrip interaksi prespecified
  (RERI/AP/S) dari proyek double-hit, HANYA untuk provenance. Skrip ini
  membutuhkan kolom R-ISS dan PFS yang kosong di ekstrak GDC; kedua
  run-nya gagal, sehingga RERI/AP/S tidak punya CI dan tidak ada bootstrap.
  Nilai yang dilaporkan naskah adalah estimasi titik turunan aritmetika
  dari HR model sekunder: RERI 11.32, AP 0.78, S 6.12, tanpa klaim sinergi.
- `docs/definitions-freeze.md` - definisi beku v1.0 (salinan
  analysis/11-definitions-freeze.md).

Total: 80 berkas terlacak (termasuk berkas ini), 32,572,289 byte
untuk 79 berkas selain berkas ini.

## 2. Inventaris lengkap (ukuran + SHA-256)

| Berkas | Ukuran (byte) | SHA-256 |
| --- | ---: | --- |
| `.gitignore` | 1,243 | `4600884b94fa26a61d0a5bbc4e51e94e08932f4d31f92a054c991901da3636a1` |
| `LICENSE` | 1,077 | `b7d2821839c03129a35229371c8ef02d1287a59cf47c9c1a67af9139d6920e29` |
| `README.md` | 13,514 | `83a33a220aa0c97776555f4979b7f57062908f2bfb77682459f56dccf683d160` |
| `analysis/02-survival-primary.py` | 11,019 | `424ed5fdece37c72a535d09b2dfd7fb4cf6c00d82c5e07c1e53e6f384e9465a7` |
| `analysis/03-singlehit-subtypes.py` | 9,983 | `3dd4b6fca880a1adefab6873722cbcc8922a164701981471a8f9ad0d11aa286a` |
| `analysis/04-vaf-sensitivity.py` | 11,368 | `b5b1273ef430808bf45e83a0b8d99885d16d13c69bb8d9b753ccbf08b354bbac` |
| `analysis/05-1q-modifier.py` | 9,651 | `0ff6d7b2c5b7cb70770e26bfd4cf30178aa0ac4ac6018e7409663ab9cf4ab15f` |
| `analysis/08-gdsc-tp53class-generate.py` | 2,955 | `f99cc6d8248c237d59fecdbad9a33a285c87d393ff86ca2f5f99912b79f7e7c0` |
| `analysis/08-gdsc-tp53class.py` | 2,247 | `db733a7975c98a014c045099b6ef83479c15421969792ec5732a9606d1d43efd` |
| `analysis/09-de-tp53class.py` | 16,592 | `b48ed212bf145cddcb1f25e7927d0ec5dea43d9286626bdb1834777d7ccd0b3d` |
| `analysis/11-de-analysis.py` | 27,405 | `0c94aae2780051a1485c66325e16d25b8a357270ffc38202fc915fc38e946b71` |
| `analysis/12-s2-cox.py` | 9,278 | `45b7f0e3771df930fc28dd695fc9ba0c6c60fbff4916f8210b3e26626ce8972c` |
| `analysis/20-1q-modifier-stratified.py` | 5,668 | `34a72da5897c3963a67a004388a8b63de8362ee613beebdaef98028166cccee9` |
| `analysis/degsea/01-build-matrix.py` | 11,518 | `4a9aae9c083fa5b633341bcdb9cdf019b0078d413680ebec9b5775e9104eebc0` |
| `analysis/degsea/02-de.py` | 11,085 | `a0f9b437681d8ffa72aafbb9d48c261d510844ac29e1236722919b173f9d17e3` |
| `analysis/degsea/03-gsea.py` | 4,863 | `570e1a0b02e8425b15283a9879b9c07aad4d8d5640585128d6a68d18a174e0c0` |
| `analysis/degsea/build-summary.json` | 862 | `02d0d634e91702ec624154162229e3e943d42b6c0218cc5aab302f16ae4795f5` |
| `analysis/degsea/de-multihit_vs_singlehit-primary.csv` | 9,670,203 | `3f12df7a2b285887e799c5e5c9dba29ac4ec19e97b79ad89c7f459eb925a96f2` |
| `analysis/degsea/de-multihit_vs_wildtype-primary.csv` | 9,587,057 | `59e3da3945bc0f0ffb1d5a5e6a9e8f774fcaaef13da5474f2903ab7cf4cd33d4` |
| `analysis/degsea/de-singlehit_vs_wildtype-primary.csv` | 9,708,448 | `06e840040605e8ab8c24b2c0f3e9874eedb9b60a4899e166517321a49fbf8abb` |
| `analysis/degsea/de-summary.json` | 12,506 | `6564dbd57cc64e501a8c3ab43f30ea1bf1a899af78ad197b2e9f33b1741dedc3` |
| `analysis/degsea/gsea-multihit_vs_singlehit-primary.csv` | 20,063 | `4a52210703503c394f95b18e2e38a2ea0021cf0156ed140ebefc61e1e11f607a` |
| `analysis/degsea/gsea-multihit_vs_wildtype-primary.csv` | 20,808 | `b01e4d09d39d99229ca831a60c1aedabd7674df06c8188b539816a8adda3d1c8` |
| `analysis/degsea/gsea-singlehit_vs_wildtype-primary.csv` | 20,720 | `d4c2ae2fe0dfae1e15ea807c6b2dd065892b28c73be14965a6eedbfa55a1a424` |
| `analysis/degsea/gsea-summary.json` | 6,162 | `2dade57bbd780032549525678e4351324d0cfc9049f87dd3363f413d5394fcea` |
| `analysis/global-ph-test-results.json` | 1,408 | `4cd44fdf325cce9e2eb4f2755ed3354861df9ec1f4e80e15ffe592ac9d200de5` |
| `analysis/global-ph-test.py` | 8,664 | `f738e5ae3c5c4119586d8bb1ef5618464182b01c977b1171ad20a3c6b19be72e` |
| `analysis/schoenfeld-formula-power.py` | 2,551 | `a01dbdb25c1254ffccd6ac4bf4128b9c90f449892090c6f660d26572135c6371` |
| `analysis/sim-schoenfeld-power-results.json` | 1,693 | `f2f1596c3278d626128b9a416a5b1f5cf77d8bbc4217966a04faff965859b910` |
| `analysis/sim-schoenfeld-power.py` | 7,964 | `af23353047b151b801560d0ba5ca5bafaa4aa7fd692c9f2b8c514642fc017b69` |
| `analysis/table1-tp53class-compute.py` | 16,260 | `d29889be2e85eb1161e2f6eae45e308efea82dc9ea6cd5fbd14165966183c569` |
| `analysis/tp53-classify-frozen.py` | 15,412 | `c059ba2a47048b693c8afba2e0719bd7edd1a0d5fa75977e783b27bedf3e9758` |
| `data/cohort/cohort_flow.json` | 2,938 | `9ed95081d3e56956f7d7f0f7aa39e9617cda17375326950268a4b8279d7385b9` |
| `data/cohort/comm_pass_cohort.csv` | 71,902 | `b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e` |
| `data/manifests/gdc_cnseg_open_manifest_p0.json` | 321,317 | `f7b8eca55fe09ec254e38580f786b3fd0e204b21eaf791ac0ed3794415d5d5de` |
| `data/manifests/gdc_cnseg_open_manifest_p1.json` | 3,355 | `b689950bc1d4ef9b13cb84adb8bb9a124b014f3cc1550e5c7385c2e0811ddb8b` |
| `data/manifests/gdc_maf_manifest_p0.json` | 318,144 | `de0836e8f168bc79d07e55fa545767d906e1a53aa1b819462f203bf62983ce6c` |
| `data/manifests/gdc_maf_manifest_p1.json` | 29,079 | `717d72c1f21b0f86b343aad8e14727ef79a9e71d6252e53bf0747e512fd533c5` |
| `data/processed/09-myeloma-cohort.csv` | 813 | `4519680de10ed8966f5b721593025598137d1ea58a9242da7067a9993b4d3141` |
| `data/processed/09-panel-results.csv` | 9,856 | `24021f70517f42b4294d46a2298a121872250b6651c92a4093815fc12ed04333` |
| `data/processed/10-gdsc-myeloma-cohort.csv` | 7,722 | `651db789534770004302ee1336a3e28f339496d03cee44ee3eb1a8c318df2015` |
| `data/processed/10-gdsc-myeloma-perline-auc.csv` | 30,108 | `109907f9fdd2557fc94065deed100c4eab0c369433a3a1ca0d0050f73dd01b24` |
| `data/processed/build_fig5_inputs.py` | 6,741 | `60ad73e3f1b8305d5fe3a6b60fd3a29668f3578d3330b90ef1b6ca6af677483c` |
| `data/processed/cox_multivariable_os.csv` | 355 | `7458b7a19681f58ccc0b4d7e84f49e70771aec57b43dc5816240d85dde462cf7` |
| `data/processed/cox_tp53class_os.csv` | 282 | `94a8e9aa9cde9718f9b2d0be5c6a45c158f6879d3fa76e69ffb4957525fc2496` |
| `data/processed/de_input_real.csv` | 20,131 | `479c1c56d3d6200c7cd428e1a96c732c305bdf31bdccc7d7f2f09c75677d3349` |
| `data/processed/fig5_depmap_f2-25.csv` | 492 | `51e5ad45f61e28e82482dec5d094a96be4501a2ee3cced461d267837eb55f537` |
| `data/processed/fig5_validation_f2-25.csv` | 919 | `64bdfe803bcfb683bbc0719a539236030ecbaf77d85f73de2f59789467889268` |
| `data/processed/gdc_cases_clinical.json` | 1,916,571 | `d016cb41c51acb961b088cffab2fa59350650c7704c0ce075138a06d626a62b6` |
| `data/processed/gdc_project_mmrf.json` | 1,167 | `0a8abc769cabbb131fb6455ceeb2b507a96aedaf4f37857c69b4193a8e25ff46` |
| `data/processed/q1_classification.csv` | 161,772 | `f38e31f2ca8ef298ea5005cdc0687a36844f437f943908e7a3207c50fa137ab1` |
| `data/processed/s2_cox_results.csv` | 328 | `ad140ca85007cac6defa350497f453d0962ad51716222ee3529bb837cfd6a094` |
| `data/processed/s2_km_summary.csv` | 81 | `3e81fdf072d7753589c9c2f22c43af97a86e3407e1a58125470e7932ca5cb672` |
| `data/processed/s2_ph_test.csv` | 108 | `be76a24d5606aa006be7f950b1c6b3ce1fb74064d8a5d3428c16b3509cc3484e` |
| `data/processed/s2_summary.json` | 1,593 | `0be47d82bad1537eac00f514bb044e7427d13184a6a1d497477daac1c664fe44` |
| `data/processed/tp53_classification.csv` | 64,642 | `599c048cd668f0165213702c4f61e8e69e52b1573b8ba04d77dc28dc5f9c0f6a` |
| `data/processed/tp53_classify_input.csv` | 35,144 | `e2efdc939d99184d8a032b351e4c42be6ec8603f1dd48a85d6647020e12c0b79` |
| `data/processed/tp53_mutations_per_patient.csv` | 62,300 | `6e684d9b9f25faf8fb19bea58724ba2eb0d6f566f8639341da596dde09d9771c` |
| `docs/definitions-freeze.md` | 10,636 | `559f27bf03b2567ea2f6c977d5bce248fda525abf495938ff09500653ee8553c` |
| `figures/build_fig3_input.py` | 16,954 | `0c15b9b13e35a09abc70473d30157f643d77f5961c97ab52e7b00cba20fe7f11` |
| `figures/fig-depmap-mdm2-by-tp53-en.py` | 6,932 | `49d0f6b628b6f9614c1b1e1f6230f993774b3058bf1aef19424697aa65cf28d9` |
| `figures/fig1.py` | 21,730 | `d8eac14019008088d35b52f1b197aeffffe07f1f76d4dbd8fd98ce00e29c59ac` |
| `figures/fig2.py` | 29,004 | `de24f6af5b787a644c15c67f84b433bc9a32f0520e07c871b479b7d5586f90be` |
| `figures/fig3.py` | 15,065 | `5602cdc327b8eb899a368b6beed0eb5d52d47d748f76dbcd660c79f95b60b9b1` |
| `figures/fig4.py` | 14,618 | `dee24128fe3d8215edec256aa2767fc52e1213fe0a79ef98a010a57d95eaf456` |
| `figures/fig5.py` | 16,130 | `af316c05e35e7e0f422642ccd1fa9081b2ece360c1b7ee61fa1594b85e657ca8` |
| `figures/fig6-input.csv` | 592 | `832488ebcb850fb399022f82a0af8a596ee8ce0c0dae4834d22bfcf719cb39a7` |
| `figures/fig6.py` | 7,855 | `bbaf66acf22d2a789009667806bac5c06c47ebac434c5f1577935b7c0626c867` |
| `figures/fig7-input.csv` | 14,386 | `2e037908e0f8a5dde1dcb65499f655df7f78251e2c46f3d15045092a88d25556` |
| `figures/fig7.py` | 9,841 | `bb565544ae2e0fb7187cea931f50f65d55336e1b7fe7441bc3afea713b7e39d4` |
| `figures/fig8-volcano-caption.md` | 3,028 | `70542a7cdf2ac39d956cbab5d239dbd070edade6164963279215f292500091ce` |
| `figures/fig8-volcano.py` | 9,483 | `5fdc2d413b6640bf80dc8a978791a0f98fac1d576ba828509df1dc0b41ef630d` |
| `figures/fig9-gsea-caption.md` | 2,858 | `5974ab84c1a91512ffa97d405aa5317da4034249d2272dc712bd709855bb996d` |
| `figures/fig9-gsea.py` | 12,506 | `9603330d2c8b88927cc03a8589bc7035df09f5ac967af014e977e5e5af283bdc` |
| `reproducibility/check_env.py` | 11,279 | `0602dd0c0814e07cebf75d5771331c44226b93c6c142edfb8506b84cabfa62f2` |
| `reproducibility/requirements.txt` | 1,514 | `8a3d01de660e7e59bd486a3cc556f3d947f9b475d7be229d7adaa29e000cdef4` |
| `reproducibility/run-all.sh` | 11,221 | `ea4644651ddde22616d73a2b95cc2582ec1165a89aa324d85ac870c8ed76d472` |
| `scripts/download/f2-1-download.py` | 5,828 | `d2afa60b38b742d6e6aef089aa8f748ce7c8f68a8a270fb2628f98be5ad6bee7` |
| `scripts/source-project/07-interaction.py` | 32,722 | `e45268a8beb5734ef7a244492565055239021aeb240b17d98d415e4973bb4113` |

SHA-256 berkas ini (PACKAGE-README.md) dicatat di laporan B3a
(`~/workspace/myeloma-tp53-class-manuscript/b3a-repo-report.md`), bukan di
sini, karena isinya berubah saat tabel ini ditulis.

## 3. Hasil verifikasi paket awal (P-B3A, 4 Desember 2026)

Dilakukan terhadap berkas sumber (tidak ada berkas sumber yang diubah):

1. py_compile semua 22 berkas .py di staging: LOLOS, 0 error.
2. SHA-256 keempat manifest di staging COCOK PERSIS dengan Methods 2.9
   naskah rakitan (manuscript/02-methods.md seksi 2.9):
   - gdc_maf_manifest_p0.json: de0836e8f168bc79d07e55fa545767d906e1a53aa1b819462f203bf62983ce6c
   - gdc_maf_manifest_p1.json: 717d72c1f21b0f86b343aad8e14727ef79a9e71d6252e53bf0747e512fd533c5
   - gdc_cnseg_open_manifest_p0.json: f7b8eca55fe09ec254e38580f786b3fd0e204b21eaf791ac0ed3794415d5d5de
   - gdc_cnseg_open_manifest_p1.json: b689950bc1d4ef9b13cb84adb8bb9a124b014f3cc1550e5c7385c2e0811ddb8b
   - Jumlah hit di manifest: 1.000 + 91 = 1.091 MAF; 1.000 + 10 = 1.010
     segmen; total 2.101 berkas, cocok dengan Methods 2.9.
3. SHA-256 kohort di staging COCOK dengan kunci R1-1 dan Methods 2.9:
   b520cc846643244235e2d61dde28ad158061d0f571667efbc126e75c4922830e.
4. Byte-identitas: ke-38 salinan sumber di staging diverifikasi
   byte-identik dengan berkas sumbernya (cmp, 0 perbedaan). Berkas
   sumber TIDAK diubah.
5. Versi software diverifikasi langsung di .venv proyek
   (Python 3.12.3): lifelines 0.30.0, pandas 2.2.2, numpy 1.26.4,
   scipy 1.13.1, matplotlib 3.8.4, seaborn 0.13.2, statsmodels 0.14.4,
   requests 2.31.0. Semua cocok dengan pin di requirements.txt dan
   dengan angka yang dicantumkan di README.
6. Angka primer yang dicantumkan di README dibaca dari sumber
   terverifikasi, bukan dikarang: N analitik 905, event OS 177,
   multi-hit 27 / single-hit 77 / wild-type 801, multi-hit HR 2,589
   (1,400-4,786, p=0,0024), single-hit HR 1,308 (0,833-2,054, p=0,244),
   interaksi HR 3,28 (0,91-11,82, p=0,069), RERI 11.32 / AP 0,78 /
   S 6,12 (estimasi titik turunan saja, tanpa CI).
7. 0 em dash di README.md, PACKAGE-README.md, .gitignore, dan
   docs/definitions-freeze.md. Semua 22 skrip .py juga 0 em dash
   (diperiksa sebelum penyalinan; skrip adalah salinan verbatim).
8. Penulis yang dicantumkan hanya Daivan, Ashilah, Ety (nama lengkap TBD), afiliasi [TBD].

## 4. Catatan jujur (bukan kekurangan yang disembunyikan)

- Semua skrip kini membaca input dari path repo-lokal (lihat seksi 7);
  tidak ada lagi path absolut proyek double-hit di kode.
- `run-all.sh` kini 18 langkah, termasuk build_fig3_input (langkah 9),
  fig4 (langkah 14), build_fig5_inputs (langkah 13), dan fig5 (langkah 15).
- Skrip DE (09) membutuhkan matriks seri GEO GSE136337 yang tidak
  disertakan (berkas besar, eksternal), tabel Worker 11
  (`analysis/11-de-output/`), dan manifest GEQ GDC (`data/raw/`);
  skrip berhenti fail-closed dengan petunjuk bila berkas itu belum ada.
- Skrip DepMap (`figures/fig-depmap-mdm2-by-tp53-en.py`, di luar
  `run-all.sh`) membutuhkan `data/validation/CRISPRGeneEffect.csv`
  (428 MB, tidak disertakan); dua CSV beku kecil yang dibutuhkannya
  sudah ada di `data/processed/`.
- Skrip unduh f2-1-download.py sudah diarahkan ke `data/manifests/`
  dan `data/raw/` repo ini.
- Satu perbedaan angka yang dicatat, bukan disembunyikan:
  analysis/05-1q-modifier.md baris 113 di proyek menulis RERI 11,37
  sebagai nilai turunan aritmetika, sedangkan naskah rakitan melaporkan
  triple prespecified RERI 11.32 / AP 0,78 / S 6,12 di semua 7 tempat
  (perbaikan T-6). README repo memakai triple naskah (11.32).

## 5. Langkah berikut yang butuh user

1. Lengkapi nama lengkap Ety dan afiliasi semua penulis
   (saat ini [TBD]).
2. Determinasi IRB (B3b) - draf ada di
   `manuscript/10b-irb-determination-request-draft.md`, belum dikirim.
3. Unduh matriks GEO GSE136337 + tabel Worker 11 + manifest GEQ bila
   langkah DE (09) dan figur DepMap hendak dijalankan penuh.

## 6. Batasan yang dipatuhi

- Berkas sumber di `~/workspace/myeloma-tp53-class-manuscript/` tidak
  diubah; root double-hit hanya dibaca.
- `~/workspace/research-dua-proyek/eksekusi/baru/shared/final-tier-s/`
  tidak disentuh.
- Naskah rakitan tidak disalin ke staging.
- Nama penulis hanya nama depan (Daivan, Ashilah, Ety) + [TBD];
  tidak ada pernyataan pemakaian AI di naskah/README; 0 em dash.

## 7. Repointing + push B3a (4 Desember 2026)

- Nama repo (README staging tidak menyebut nama): tp53-multihit-myeloma-commass,
  dibuat via API GitHub (PAT) sebagai repo publik di akun doctorcorelabs,
  lisensi MIT. URL: https://github.com/doctorcorelabs/tp53-multihit-myeloma-commass
- Repointing: semua path absolut root double-hit di 15 berkas skrip
  diarahkan ke path repo-lokal (relatif terhadap root repo). 13 berkas
  input beku kecil disalin dari root double-hit (baca saja, byte-identik,
  diverifikasi cmp): 04-tp53-classify.py (disimpan sebagai
  analysis/tp53-classify-frozen.py agar tidak bentrok dengan glob
  `analysis/04-*.py` di run-all.sh), 11-de-analysis.py,
  tp53_classify_input.csv, de_input_real.csv, cox_tp53class_os.csv,
  cox_multivariable_os.csv, fig5_validation_f2-25.csv,
  fig5_depmap_f2-25.csv, 09-myeloma-cohort.csv, 09-panel-results.csv,
  fig6-input.csv, fig7-input.csv, gdc_project_mmrf.json.
- Verifikasi pasca-repointing (dengan .venv proyek, baca saja):
  py_compile 24 berkas .py LOLOS; check_env.py LOLOS (17/17 skrip,
  kohort SHA cocok, kelas 27/77/801); run-all.sh --check-only
  --real-cohort LOLOS (18/18 langkah ADA, kohort SHA cocok).
  Langkah pipeline dijalankan satu per satu dan LOLOS: 02 (HR multi-hit
  2,589 / single-hit 1,308, cocok dengan acuan F2-7), 03, 04, 05,
  08, 08-generate, 20, table1, build_fig3_input, fig1, fig2, fig3,
  build_fig5_inputs, fig4 (produk interaksi HR 3,28, p=0,069),
  fig5, fig6, fig7. Langkah 09 dan fig-depmap berhenti fail-closed
  sesuai desain (matriks GEO dan CRISPRGeneEffect.csv belum ada di repo).
- Push via SSH (ssh://git@ssh.github.com:443, doctorcorelabs), satu
  commit awal di branch main. Verifikasi clone segar + SHA manifest
  dicatat di laporan B3a (`b3a-repo-report.md`).

## 8. Sinkronisasi 5 Desember 2026

- Dasar: audit read-only `~/workspace/full-manuscripts-wave/qa/b3a-repo-audit.md`
  (5 Des 2026, sekitar 21:40 WIB). Remote HEAD saat itu masih commit awal
  `79a0d3ab` (4 Des 2026); staging cocok persis dengan remote; yang lebih
  baru adalah tree live proyek.
- Satu commit di branch `main`: 26 berkas baru (25 dari tabel audit +
  `analysis/global-ph-test-results.json`, yang direkomendasikan audit bila
  sudah dihitung NR8-PLACE, dan sudah dihitung). Total repo: 54 menjadi
  80 berkas terlacak, 3.432.266 menjadi 32.572.289 byte (di luar berkas ini).
- Isi: S2 Cox + 4 tabel hasil S2; uji global PH + hasil JSON; pernyataan
  power Schoenfeld (simulasi, rumus, hasil); pipeline DE/GSEA CoMMpass
  (3 skrip, 3 tabel DE primer, 3 tabel GSEA primer, 3 summary JSON);
  skrip + caption Figure 8 dan 9. PNG figur, naskah, suplemen, B3b, DSS,
  visual abstract, build DOCX/PDF, data GEQ, matriks counts, dan varian
  DE tidak ikut.
- `.gitignore` diperbarui untuk intermediate degsea (`counts-matrix*`,
  `*-adj1q.csv`, `*-primarybm.csv`, direktori `gsea-*-primary/`, `*.log`).
- Verifikasi di staging sebelum commit (dengan .venv proyek, Python 3.12.3,
  lifelines 0.30.0): py_compile semua skrip .py LOLOS 0 error;
  check_env.py LOLOS 17/17; run-all.sh --check-only --real-cohort LOLOS
  18/18 langkah ADA, kohort SHA cocok; langkah 02 dijalankan ulang:
  multi-hit HR 2,589 (1,400-4,786, p=0,0024), single-hit HR 1,308
  (0,833-2,054, p=0,244), cocok dengan acuan beku; global-ph-test.py
  dijalankan ulang dan menghasilkan JSON identik dengan yang dibekukan
  (chi2 0,532, df 3, p=0,912); schoenfeld-formula-power.py dijalankan
  ulang dari output langkah 02: power multi-hit 86 persen, single-hit
  21 persen, HR minimum terdeteksi 2,41/1,91; angka S2 (HR 2,974), DE
  (726/385/2 gen tervalidasi), dan GSEA (NES P53 -1,75/-1,64/-1,56)
  dicocokkan dari tabel staging.
- Catatan: beberapa skrip baru masih merujuk path workspace asal untuk
  input eksternal (12-s2-cox.py, sim-schoenfeld-power.py, degsea 01/02/03,
  fig9-gsea.py); tabel hasil beku ikut di repo sehingga angka headline
  terverifikasi tanpa menjalankan ulang. README mencatat batasan ini.
- Push dan verifikasi pasca-push dicatat di laporan sinkronisasi
  (`~/workspace/full-manuscripts-wave/qa/b3a-sync-report.md`).
