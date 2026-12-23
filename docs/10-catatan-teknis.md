# 10. Catatan teknis

[← Daftar modul](README.md)

Temuan saat dokumentasi ini disusun, 23 Desember 2026. Pemeriksaan keamanan bahan sudah diperbaiki; temuan lain belum.

## Perlu ditangani lebih dulu

### Sisa pekerjaan pemeriksaan keamanan

Pemeriksa sudah ditulis ulang pada 23 Desember 2026 dan berlaku di kedua mode ([modul 5](05-model-analisis.md#keamanan--ifra_safetydart)). Yang masih terbuka:

- **Famili M (Muguet) tidak punya bahan lagi.** Lily Aldehyde satu-satunya bahan dengan aroma M di data awal, dan sekarang tidak ditawarkan. Brief bernuansa muguet butuh bahan pengganti yang diizinkan.
- Aturan **BPOM** belum tercakup.
- `b-caryophyllenol` tidak punya CAS, jadi selalu ditandai "belum ada data".
- Kadar pengotor atau zat yang sama dari minyak alami tidak dihitung.
- API tidak memeriksa keamanan. Pemeriksaan hanya berjalan di aplikasi.

### API tanpa autentikasi

Data pelanggan, termasuk nama, telepon, dan email, bisa dibaca siapa pun yang menjangkau server. `CORS_ORIGINS` juga terbuka untuk semua asal. Aman hanya untuk jaringan tepercaya.

## Kesalahan perhitungan

### Skor accord memakai `tan`, seharusnya `tanh`

Lokasi: `scoreAccords()` di [accord_intelligence.dart](../lib/accord_intelligence.dart)

Komentar menyebut `tanh(count/3)`, tetapi kodenya memanggil `tan(count / 3.0)`. Hasilnya melonjak lalu negatif:

| Jumlah gugus | `tan` (sekarang) |
|---|---|
| 3 | 1,56 |
| 4 | 4,13 |
| 5 | −10,40 |
| 6 | −2,19 |

Sebanyak 22 dari 43 bahan punya gugus berjumlah 5 atau lebih. Radar accord, harmoni, dan linimasa accord ikut terpengaruh.

### OV di grafik penguapan terlalu besar

Lokasi: [evaporation.dart](../lib/evaporation.dart)

Kadar headspace dalam mg/m³ dibagi ambang bau dalam g/m³, sehingga OV membesar 1000 kali. Selain itu, komposisi dinormalkan tanpa pelarut. Pada contoh dengan fraksi mol pelarut 0,3, OV awal menjadi sekitar 1.429 kali OV solver.

Faktornya sama untuk semua bahan pada satu waktu, jadi perbandingan antarbahan dan porsi ABC tidak berubah oleh faktor ini. Yang tidak bisa dipakai adalah angka mutlaknya. Intensitas Stevens memakai data yang sama, tetapi belum ditampilkan.

Di `solver_page.dart`, γ untuk grafik ini juga dihitung dari komposisi yang totalnya lebih dari 1 (bahan wangi 1 ditambah pelarut).

### Satuan tekanan di model iklim

Lokasi: `_estimateDeltaHvap()` di [climate_model.dart](../lib/climate_model.dart)

Batasnya ditulis untuk kPa, tetapi nilai yang masuk dalam Pa. Bahan sering masuk golongan yang lebih mudah menguap dari seharusnya, sehingga koreksi suhunya terlalu kecil.

### Simpangan baku tanpa akar

Lokasi: `_std()` di [ml_data_layer.dart](../lib/ml_data_layer.dart). Fungsi mengembalikan varians. Belum berdampak karena `extractFeatures()` belum dipakai.

## Perilaku yang perlu diketahui

| Perilaku | Akibat |
|---|---|
| "Simpan formula" di kalkulator hanya menyimpan ke memori | Formula hilang saat aplikasi ditutup, dan riwayat belum bisa dibuka |
| Mengubah penilaian bahan menambah baris baru | Satu pelanggan bisa terhitung dua kali di statistik dan peringkat |
| `/suggest/materials` dan halaman Cium bahan hanya melihat famili utama | Bahan dengan famili itu sebagai sisi sekunder tidak muncul. Untuk X: 5 bahan, dibanding 9 di `/materials?family=X` |
| Volume dan konsentrasi bisa diubah di dialog order | Resep tersimpan tidak ikut dihitung ulang |
| Kalkulator dan mode konsultan memakai model penguapan berbeda | Grafik waktunya bisa berbeda untuk formula yang sama |
| Densitas kalkulator (`formulation_engine.dart`) terpisah dari database | Nilainya bisa berbeda, misalnya Hedione 0,980 dan 0,999 |
| Daftar API tanpa pembagian halaman | Bisa melambat saat data banyak |

## Data yang belum lengkap

- `b-caryophyllenol`: CAS, densitas, wujud, dan famili utama masih kosong.
- Profil ABC semua bahan masih perkiraan awal dan perlu dinilai konsultan.
- Hanya 7 dari 43 bahan yang ditandai `verified`.
- Ambang bau enam bahan (Benzyl Acetate, Isoamyl Acetate, Hexyl Acetate, Hedione, Cinnamaldehyde, Coumarin) diganti pada 23 Desember 2026 karena meleset 5 sampai 130.000 kali. Sumbernya tercatat di `sources` tiap bahan.
- Ambang bau Romandolide diganti dari 4 × 10⁻⁵ menjadi 4 × 10⁻⁷ g/m³ (0,4 ng/L), dari Liu dkk., *Eur. J. Org. Chem.* 2016, 976–982.
- Ambang bau Cashmeran diganti dari 1 × 10⁻⁵ menjadi 8,9 × 10⁻⁷ g/m³ (0,89 ng/L), dari Felker dkk., *Angew. Chem. Int. Ed.* 2015, 54, 1960–1964.
- Ambang bau Helvetolida diganti dari 1,7 × 10⁻⁶ menjadi 1,1 × 10⁻⁶ g/m³ (1,1 ng/L), dari Liu dkk. 2016 dan Kraft dkk., *Chem. Biodivers.* 2014, 11, 1567.
- Ambang bau enam bahan lagi diganti (migrasi 0009):

  | Bahan | Lama (g/m³) | Baru (g/m³) | Sumber |
  |---|---|---|---|
  | Sandalmysore Core | 0,051 | 1 × 10⁻⁷ | Gautschi dkk., *Chimia* 2001, 55, 379–387 |
  | Citronellol | 0,018 | 1 × 10⁻⁵ | *Food Chem.* 2017, doi:10.1016/j.foodchem.2017.04.053 (abstrak) |
  | Nerol | 6 × 10⁻⁷ | 6 × 10⁻⁵ | *J. Agric. Food Chem.* 2016, doi:10.1021/acs.jafc.6b04534 (abstrak) |
  | Macrolide | 0,001 | 2,1 × 10⁻⁶ | Gautschi dkk. 2001 |
  | Octyl Acetate | 1,9 × 10⁻⁴ | 1,41 × 10⁻⁴ | *Physiol. Behav.* 2008, doi:10.1016/j.physbeh.2008.09.021 (abstrak) |
  | Lily Aldehyde | 2,7 × 10⁻⁴ | 2,7 × 10⁻⁷ | ScenTree (sumber sekunder) |

- Javanol, Galaxolide, Ambroxan, dan Evernyl tidak berubah nilainya, hanya sumbernya yang dicatat. Sumber Evernyl dan Ambroxan adalah sumber sekunder.
- Ambang bau Patchouli Alcohol diganti dari 1,27 × 10⁻⁹ menjadi 9,3 × 10⁻⁷ g/m³ (sekitar 0,93 ng/L, migrasi 0010), dari van Beek & Joulain, *Flavour Fragr. J.* 2018, 33, 6–51.
- Ambang bau Menthol diganti dari 2,1 × 10⁻³ menjadi 1,4 × 10⁻⁴ g/m³ (0,022 ppm, migrasi 0011), dari Abraham dkk., *Chem. Senses* 2012 (doi:10.1093/chemse/bjr094, Tabel 3). Ini batas atas: menurut penulisnya seri data itu rata-rata sekitar 100 kali lebih tinggi daripada data Nagata, jadi ambang sebenarnya mungkin lebih rendah.
- Ambang Heptyl Acetate belum diganti. Tabel yang sama memuat 0,98 ppm (6,3 × 10⁻³ g/m³), yang kemungkinan terlalu tinggi karena alasan tadi.
- Ambang `a- ionone` belum diganti. Gautschi dkk. menulis 0,8 ng/L untuk α-/β-ionone sekaligus, sedangkan data khusus α-ionone tersebar dari 0,03 sampai 328 ppb.
- **Tiga ambang bau adalah ambang di air, bukan di udara:** Caryophyllene Oxide (410 µg/L), Oenanthic Ether (2 µg/L), dan `a- ionone` (0,03 nL/L). Angkanya sama persis dengan kolom air di Yang dkk., *Compr. Rev. Food Sci. Food Saf.* 2026, e70533, Tabel 1. Nilainya belum diganti karena ambang di udara yang jelas belum ditemukan; catatannya ada di `sources` (migrasi 0012). Hasil solver untuk ketiganya jangan dijadikan acuan takaran; kalkulator dan mode konsultan menampilkan peringatan saat salah satunya dipakai. Peringatan hilang setelah catatan sumber ambang bau diganti di halaman edit bahan (teks penandanya `NOT an air threshold`).
- Heptyl Acetate mungkin bernasib sama: tabel itu memuat 420 (di air), dan project menyimpan 4,2 × 10⁻⁴ g/m³.
- **Hati-hati memakai kolom udara di tabel Yang dkk.** Judulnya ng/L, tetapi sebagian isinya memakai satuan lain. Contohnya Acrolein 0,21, yang di dokumen AIHA tercatat sebagai 0,21 ppm (Leonardos 1969). Karena itu nilai Dodecanal di sana (0,0151) tidak dipakai.
- Ambang bau bahan lain yang `sources`-nya berisi "legacy dataset" belum punya rujukan.

## Perapian

- Hapus atau pakai kode di [daftar kode yang belum dipakai](05-model-analisis.md#kode-yang-belum-dipakai).
- Hapus `fl_chart` dan `dropdown_search` dari `pubspec.yaml` jika memang tidak diperlukan.
- `lib/` mencampur layar, model, dan data di satu folder. Kode kalkulator bisa dipindah ke foldernya sendiri, seperti `lib/consultant/`.
- Bagian "Next" di [backend/README.md](../backend/README.md) masih menyebut klien Flutter sebagai rencana, padahal sudah ada.
