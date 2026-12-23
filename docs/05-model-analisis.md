# 5. Model analisis lanjutan

[← Daftar modul](README.md)

Modul ini mengisi panel tambahan di kalkulator. Mode konsultan tidak memakainya.

> Model di sini bersifat perkiraan. Banyak konstantanya berupa heuristik di kode, bukan hasil pengukuran. Beberapa rumus juga punya masalah yang dicatat di [modul 10](10-catatan-teknis.md).

## Penguapan — [evaporation.dart](../lib/evaporation.dart)

Model yang sama dengan [dry-down backend](07-backend-engine.md#dry-down): hukum Raoult dengan γ UNIFAC, ditambah penyerapan ke kulit. Pelarut ikut dihitung. Tes `evaporation_test.dart` memastikan hasil keduanya sama.

`computeEvaporationTrajectory()` menghasilkan komposisi, kadar headspace, dan OV dari 0 sampai 24 jam. OV pada jam 0 sama dengan OV di tabel hasil. Hasilnya dipakai panel Fragrance Evolution, Profil Aroma ABC, dan linimasa accord.

## Relative Odor Impact dan umur bau — [pw_roi_database.dart](../lib/pw_roi_database.dart)

Semua nilai dihitung dari data ASKREATIF. Tabel PerfumersWorld yang dulu dipakai sudah dihapus karena alasan lisensi. Awalan `pw` di nama fungsi hanya sisa nama lama.

    S   = Psat · M / Thr
    ROI = 100 · S(bahan) / S(Linalool)
    Umur bau (jam) = 600 · 7870 / (3600 · Psat), maksimal 2000 jam

[pw_roi_integration.dart](../lib/pw_roi_integration.dart) menampilkan ROI tiap bahan, lalu menentukan peran persepsi dari **dominasi**, yaitu porsi OV ideal bahan di dalam campuran. Berbeda dari ROI, dominasi bergantung pada takaran:

| Dominasi | Peran |
|---|---|
| ≥ 25 % | Dominant |
| ≥ 8 % | Supporting |
| ≥ 1 % | Accent |
| < 1 % | Subliminal |

| ROI | Kekuatan |
|---|---|
| ≥ 1000 | Sangat kuat |
| ≥ 200 | Kuat |
| ≥ 67 | Sedang |
| ≥ 20 | Lemah |
| < 20 | Sangat lemah |

ROI campuran adalah rata-rata ROI menurut fraksi mol. Sampai 23 Desember 2026 aplikasi memakai RI (*Relative Impact*), yaitu kebalikannya: `RI = 10.000 / ROI`, makin kecil makin kuat.

Fungsi `pwRoiVector()` dan `normalisedPwRoi()` menghitung dominasi, bukan ROI ini. Namanya sisa nama lama.

`computeMixtureRoiSummary()` di [classify_note.dart](../lib/classify_note.dart) merangkum seluruh campuran.

## Dominasi lama — [roi.dart](../lib/roi.dart)

Memakai rumus `x · Psat / (M · Thr)`, yang **membagi** dengan M, sedangkan model baru **mengalikan**. File ini masih dipakai oleh modul accord.

## Accord — [accord_intelligence.dart](../lib/accord_intelligence.dart)

Menilai kemiripan campuran dengan 8 accord: Floral, Woody, Amber / Oriental, Musk, Fresh / Citrus, Gourmand, Aromatic / Spicy, dan Fougère.

- **Skor** = porsi ROI × (75 % kecocokan gugus kimia + bonus 0,25 untuk bahan kunci), lalu dibagi skor tertinggi.
- **Harmoni** = rata-rata nilai pasangan dari matriks keluarga accord, ditimbang skor.
- Pasangan bernilai < 0,50 dianggap konflik, dan ≥ 0,85 dianggap sinergi.
- `computeAccordEvolution()` menghitung perubahan accord terhadap waktu.

## Psikofisika — [psycho_odor.dart](../lib/psycho_odor.dart)

- Intensitas mengikuti hukum Stevens, `I = C^0,55`. Di bawah ambang bau, nilainya 0.
- `OdorInteractionMatrix` berisi koefisien antarpasangan bahan: lebih dari 1 saling menguatkan, kurang dari 1 saling menutupi.

Hasilnya sudah dihitung kalkulator, tetapi belum ditampilkan.

## Iklim — [climate_model.dart](../lib/climate_model.dart)

Mengoreksi laju penguapan dengan suhu kulit, kelembapan, aliran udara, dan retensi kulit. Laju dasarnya memakai konstanta yang sama dengan model penguapan, ditambah penyerapan ke kulit.

| Iklim | Udara | Kulit | Kelembapan |
|---|---|---|---|
| European Spring | 18 °C | 32 °C | 55 % |
| Tropical Hot | 34 °C | 36,5 °C | 85 % |
| Middle East Dry | 40 °C | 37,5 °C | 15 % |
| Nordic Winter | −5 °C | 30 °C | 70 % |
| SE Asia Indoor (AC) | 24 °C | 33 °C | 60 % |

Hasil per iklim: ketahanan (waktu sampai bau turun 90 %), kekuatan proyeksi, intensitas awal, dan keseimbangan setelah 2 jam.

## Keamanan — [ifra_safety.dart](../lib/ifra_safety.dart)

`checkFormulaSafety()` memeriksa kadar tiap bahan di **produk jadi**. Dipakai kalkulator dan [mode konsultan](02-mode-konsultan.md#pemeriksaan-keamanan).

| Tingkat | Kapan muncul |
|---|---|
| Kritis | Dilarang di Uni Eropa, atau melebihi batas IFRA |
| Peringatan | Bahan belum ada di tabel, atau Alpha Hexyl Cinnamaldehyde di atas 8,8 % (batas penilaian RIFM 2026, lebih ketat dari IFRA 9,9 %) |
| Info | Kadar dalam batas, alergen untuk label (> 0,001 %), bahan yang mudah teroksidasi, dan bahan tanpa standar IFRA |

**Batas IFRA Kategori 4 (parfum), % dari produk jadi:**

| Bahan | Batas | Standar |
|---|---|---|
| Trans-2-Hexenal | 0,0077 | [IFRA_STD_039](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_039.pdf) |
| Phenylacetaldehyde | 0,25 | [IFRA_STD_073](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_073.pdf) |
| Benzaldehyde | 0,25 | [IFRA_STD_007](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_007.pdf) |
| Cinnamaldehyde | 0,25 | [IFRA_STD_018](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_018.pdf) |
| Carvone | 0,59 | [IFRA_STD_016](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_016.pdf) |
| Citral | 0,60 | [IFRA_STD_021](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_021.pdf) |
| Anisaldehyde | 1,4 | [IFRA_STD_054](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_054.pdf) |
| Lily Aldehyde | 1,4 (dilarang di UE) | [IFRA_STD_015](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_015.pdf) |
| Coumarin | 1,5 | [IFRA_STD_023](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_023.pdf) |
| Macrolide | 2,4 | [IFRA_STD_026](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_026.pdf) |
| Eugenol | 2,5 | [IFRA_STD_035](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_035.pdf) |
| Cashmeran | 3,8 | [IFRA_STD_028](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_028.pdf) |
| Geraniol | 4,7 | [IFRA_STD_037](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_037.pdf) |
| Alpha Hexyl Cinnamaldehyde | 9,9 | [IFRA_STD_040](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_040.pdf) |
| Citronellol | 12 | [IFRA_STD_022](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_022.pdf) |
| Iso E Super | 20 | [IFRA_STD_068](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_068.pdf) |

Limonene dan Linalool tidak punya batas kadar, tetapi nilai peroksidanya harus di bawah 20 mmol/L. Untuk Alpha-Pinene dan Beta-Pinene batasnya 10 mmol/L ([IFRA_STD_184](https://d3t14p1xronwr0.cloudfront.net/docs/standards/IFRA_STD_184.pdf), turunan pinus).

Aturan kerja:

- Bahan dicocokkan lewat **nomor CAS**. Nama hanya dipakai jika CAS kosong.
- Zat yang sama dengan dua nama dijumlahkan.
- Pemeriksaan ini tidak memblokir penyimpanan atau order.

**Bahan terlarang** (`euProhibited`, saat ini hanya Lily Aldehyde) tidak muncul di pemilih bahan, halaman Cium bahan, saran pengganti, dan `/suggest/materials`. Bahan yang pernah disukai pelanggan pun tidak ikut masuk ke formula baru. Datanya tetap ada di katalog dengan tanda **Dilarang**, supaya formula lama tetap bisa dibuka. Daftar untuk server ada di [regulatory.py](../backend/app/engine/regulatory.py), dan tes memastikan isinya sama dengan daftar di aplikasi.

Sumber lain: [indeks IFRA Amandemen 51](https://d3t14p1xronwr0.cloudfront.net/docs/Standards-Documentation/ifra-51st-amendment-index-of-ifra-standards.pdf), [Regulasi UE 2023/1545](https://eur-lex.europa.eu/eli/reg/2023/1545/oj) dan [daftar 26 alergen Komisi Eropa](https://ec.europa.eu/health/scientific_committees/opinions_layman/perfume-allergies/en/l-3/1-introduction.htm) untuk alergen, serta [Regulasi UE 2021/1902](https://eur-lex.europa.eu/legal-content/EN/TXT/HTML/?uri=CELEX:32021R1902) untuk larangan Lilial. Semuanya dibaca pada 23 Desember 2026.

**Menambah bahan:** cek CAS-nya di indeks IFRA dan daftar alergen UE, lalu tambahkan satu `SafetyRule`. Tes akan gagal jika bahan di data awal yang punya CAS belum tercakup.

## Formulasi — [formulation_engine.dart](../lib/formulation_engine.dart)

- `buildFormulation()`: gram, ml, dan % massa tiap bahan. Densitas berasal dari server jika katalog sudah disinkronkan, lalu dari tabel di file ini. Bahan padat dan bahan tanpa densitas tidak punya ml.
- `batchVolumeMl()`: perkiraan volume total. Penyusutan campuran diabaikan, dan bahan tanpa densitas dianggap 1 g/ml.
- `projectedLongevityHours()`: perkiraan waktu sampai bau turun 90 %.
- `generateFormulationSheet()`: lembar formula teks; belum dipakai.

## Riwayat formula — [ml_data_layer.dart](../lib/ml_data_layer.dart)

`FormulaHistoryStore` menyimpan paling banyak 200 formula **di memori**. `extractFeatures()` disiapkan untuk pembelajaran mesin, tetapi belum dipakai. Belum ada model ML di project ini.

## Kode yang belum dipakai

| Kode | Keterangan |
|---|---|
| [perceptual_state.dart](../lib/perceptual_state.dart) | Model adaptasi dan kelelahan penciuman; tidak diimpor file lain |
| [compound_search_field.dart](../lib/compound_search_field.dart) | Pencarian senyawa versi lama, digantikan `abc_compound_picker.dart` |
| `DynamicNoteBadgesWidget`, `suggestAccords`, `evaporationConstantCorrected`, `solventRetentionFactor`, `totalBlendedIntensity` | Didefinisikan, tidak dipanggil |
