# 10. Catatan teknis

[← Daftar modul](README.md)

Temuan saat dokumentasi ini disusun, 23 Desember 2026. Yang sudah diperbaiki ditandai di bawah.

## Perlu ditangani lebih dulu

### Sisa pekerjaan pemeriksaan keamanan

Pemeriksa sudah ditulis ulang pada 23 Desember 2026 dan berlaku di kedua mode ([modul 5](05-model-analisis.md#keamanan--ifra_safetydart)). Yang masih terbuka:

- **Famili M (Muguet) tidak punya bahan lagi.** Lily Aldehyde satu-satunya bahan dengan aroma M di data awal, dan sekarang tidak ditawarkan. Brief bernuansa muguet butuh bahan pengganti yang diizinkan.
- Aturan **BPOM** belum tercakup.
- `b-caryophyllenol` tidak punya CAS, jadi selalu ditandai "belum ada data".
- Kadar pengotor atau zat yang sama dari minyak alami tidak dihitung.
- API tidak memeriksa keamanan. Pemeriksaan hanya berjalan di aplikasi.

### Login masih satu untuk semua

Di VPS, seluruh situs bisa dijaga satu kata sandi bersama ([modul 14](14-deploy-vps.md#login)). Selama uji coba login itu dimatikan. Belum ada akun per konsultan, dan percobaan login tidak dibatasi. Di laptop, `backend/docker-compose.yml` tetap tanpa login dan terbuka untuk semua asal, jadi hanya untuk jaringan tepercaya.

## Kesalahan perhitungan

### Sudah diperbaiki pada 23 Desember 2026

| Masalah | Perbaikan |
|---|---|
| Skor accord memakai `tan`, sehingga nilainya melonjak lalu negatif untuk gugus berjumlah 5 ke atas | Memakai `tanh`, seperti yang tertulis di komentarnya |
| OV di grafik penguapan sekitar 1000 kali terlalu besar | Satuan disamakan. OV pada jam 0 sekarang sama dengan OV solver |
| Penguapan kalkulator jauh terlalu lambat: linalool 1,2 % dalam 7,25 jam, padahal terukur 68 % | Memakai model yang sama dengan backend ([modul 7](07-backend-engine.md#dry-down)) |
| Batas tekanan di model iklim ditulis untuk kPa, tetapi nilainya Pa | Nilai diubah ke kPa sebelum dibandingkan |
| Ambang bau untuk intensitas Stevens dalam g/m³, kadarnya dalam mg/m³ | Satuan disamakan. Hasilnya belum ditampilkan di layar |
| Ketahanan di model iklim memakai konstanta penguapan lama | Memakai konstanta yang sama dengan model penguapan |
| Saat satu bahan mentok di batas 50 % konsentrat, solver memilih langkah awal yang bahan lainnya belum seimbang | Keseimbangan bahan yang masih bisa diatur ikut dibandingkan. Berlaku di server dan kalkulator |

### Simpangan baku tanpa akar

Lokasi: `_std()` di [ml_data_layer.dart](../lib/ml_data_layer.dart). Fungsi mengembalikan varians. Belum berdampak karena `extractFeatures()` belum dipakai.

## Perilaku yang perlu diketahui

| Perilaku | Akibat |
|---|---|
| "Simpan formula" di kalkulator hanya menyimpan ke memori | Formula hilang saat aplikasi ditutup, dan riwayat belum bisa dibuka |
| Mengubah penilaian bahan menambah baris baru | Satu pelanggan bisa terhitung dua kali di statistik dan peringkat |
| `/suggest/materials` dan halaman Cium bahan hanya melihat famili utama | Bahan dengan famili itu sebagai sisi sekunder tidak muncul. Untuk X: 5 bahan, dibanding 9 di `/materials?family=X` |
| Volume dan konsentrasi bisa diubah di dialog order | Resep tersimpan tidak ikut dihitung ulang |
| Daftar API tanpa pembagian halaman | Bisa melambat saat data banyak |

## Data yang belum lengkap

- `b-caryophyllenol`: CAS, densitas, wujud, dan famili utama masih kosong.
- Profil ABC semua bahan masih perkiraan awal dan perlu dinilai konsultan.
- Hanya 7 dari 66 bahan yang ditandai `verified`.
- Pada 23 Desember 2026 ditambahkan 23 bahan dari literatur (Linalyl Acetate sampai Ethyl Hexanoate di `materials.json`). Bahan-bahan ini tidak memakai data PerfumersWorld.
  - Ambang bau dari Teixeira dkk. 2011 dan van Gemert 2011; tekanan uap dari PubChem dan Almeida dkk. 2021. Sumber tiap angka ada di `sources`.
  - 13 bahan berdata "cukup": hanya satu studi, atau hasil antarstudi berjauhan. Alasannya ada di `notes` tiap bahan.
  - Untuk 8 bahan, PubChem tidak menyebut suhu tekanan uapnya, jadi dianggap 25 °C. Tekanan uap Alpha-Terpineol diukur pada 24 °C.
  - Gugus UNIFAC Eucalyptol hanya pendekatan karena UNIFAC tidak punya gugus eter untuk strukturnya.
  - Trans-2-Hexenal dibatasi IFRA pada 0,0077 %, jauh di bawah takaran terkecil yang bisa dipilih solver. Pakai sebagai larutan encer.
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
- Diganti lewat migrasi 0013, dari pemeriksaan ulang terhadap literatur:

  | Bahan | Data | Lama | Baru | Sumber |
  |---|---|---|---|---|
  | CIS-6-NONEAL | Ambang (g/m³) | 2 × 10⁻¹¹ | 1,4 × 10⁻⁷ | van Gemert 2011, hlm. 139 |
  | Dodecanal | Ambang (g/m³) | 5 × 10⁻⁴ | 3,3 × 10⁻⁵ | van Gemert 2011, hlm. 59 |
  | Oenanthic Ether | Ambang (g/m³) | 2 × 10⁻³ | 2,4 × 10⁻⁴ | van Gemert 2011, hlm. 70 |
  | a- ionone | Ambang (g/m³) | 3 × 10⁻⁵ | 1,6 × 10⁻⁶ | van Gemert 2011, hlm. 175 |
  | Linalool | Psat (Pa) | 31 | 21,3 | Almeida dkk. 2021, Tabel 1 |
  | Citronellol | Psat (Pa) | 8,6 | 5,88 | Almeida dkk. 2021, Tabel 1 |
  | Geraniol | Psat (Pa) | 2,67 | 4,0 | Almeida dkk. 2021, Tabel 1 |
  | Eugenol | Psat (Pa) | 1,3 | 3,01 | Almeida dkk. 2021, Tabel 1 |
  | Coumarin | Psat (Pa) | 1,33 | 0,13 | PubChem CID 323 |
  | Alpha Hexyl Cinnamaldehyde | Psat (Pa) | 3,85 | 0,0712 | RIFM 2026 (perkiraan EPI Suite) |

  van Gemert: *Odour Thresholds*, edisi 2, 2011. Almeida dkk.: *Int. J. Cosmet. Sci.* 2021, 43, 225–234. RIFM: *Food Chem. Toxicol.* 2026, 210, 115920. Coumarin dan Alpha Hexyl Cinnamaldehyde ikut berpindah dari top ke heart, kecuali jika perannya diisi manual.
- Ambang bau Linalool diganti dari 3,72 × 10⁻⁴ menjadi 1,26 × 10⁻⁵ g/m³ (migrasi 0014), dari Teixeira dkk., *Ind. Eng. Chem. Res.* 2011, 50, 9390–9402, Tabel 1. Nilai di van Gemert 2011 tersebar dari 0,0004 sampai 6 mg/m³, kebanyakan di bawah 0,1. Linalool adalah acuan ROI (dulu RI), jadi ROI semua bahan lain turun sekitar 30 kali; urutannya tetap, kecuali posisi Linalool sendiri. Nilai lama dan baru tidak bisa dibandingkan langsung.
- **Dua ambang bau adalah ambang di air, bukan di udara:** Caryophyllene Oxide (410 µg/L) dan Heptyl Acetate (0,42 mg/kg). Nilainya belum diganti: untuk Caryophyllene Oxide ambang di udara tidak ditemukan, dan untuk Heptyl Acetate hanya ada angka lama 1,9–6,3 mg/m³ yang tampak terlalu tinggi. Hasil solver untuk keduanya jangan dijadikan acuan takaran; kalkulator dan mode konsultan menampilkan peringatan. Peringatan hilang setelah catatan sumber ambang bau diganti di halaman edit bahan (teks penandanya `NOT an air threshold`).
- **Hati-hati memakai kolom udara di tabel Yang dkk.** Judulnya ng/L, tetapi sebagian isinya memakai satuan lain. Contohnya Acrolein 0,21, yang di dokumen AIHA tercatat sebagai 0,21 ppm (Leonardos 1969). Karena itu nilai Dodecanal di sana (0,0151) tidak dipakai.
- **Enam ambang bau tidak punya rujukan sama sekali:** Iso E Super, Frukton, b-caryophyllenol, Bacdanol, Cedryl Acetate, dan Alpha Hexyl Cinnamaldehyde. Kalkulator dan mode konsultan menampilkan peringatan "belum terverifikasi" saat dipakai. Penandanya adalah awal teks sumber `ASKREATIF legacy dataset (source not recorded`, dan peringatan hilang setelah sumbernya diganti.
- γ UNIFAC di dalam etanol 2 sampai 4 kali terlalu rendah untuk limonene, linalool, dan geraniol dibanding data Teixeira dkk. 2011. Ini keterbatasan metodenya, bukan kesalahan kode: galat yang dilaporkan penulisnya sama.
- Amandemen IFRA ke-52 diperkirakan terbit Januari 2027. Batas kadar perlu diperiksa lagi saat itu.

## Perapian

- Hapus atau pakai kode di [daftar kode yang belum dipakai](05-model-analisis.md#kode-yang-belum-dipakai).
- Hapus `fl_chart` dan `dropdown_search` dari `pubspec.yaml` jika memang tidak diperlukan.
- `lib/` mencampur layar, model, dan data di satu folder. Kode kalkulator bisa dipindah ke foldernya sendiri, seperti `lib/consultant/`.
- Bagian "Next" di [backend/README.md](../backend/README.md) masih menyebut klien Flutter sebagai rencana, padahal sudah ada.
