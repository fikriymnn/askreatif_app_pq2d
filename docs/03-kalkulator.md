# 3. Kalkulator

[← Daftar modul](README.md) · Kode: [solver_page.dart](../lib/solver_page.dart)

Kalkulator menghitung formula langsung di perangkat, tanpa server. Pengguna membukanya dari [WelcomePage](../lib/welcome_page.dart).

## Input

| Input | Rentang | Bawaan |
|---|---|---|
| Bahan wangi | 2–12 | – |
| Pelarut | Air + etanol, air, etanol, DPG | Air + etanol |
| Porsi etanol (untuk air + etanol) | 0,1–0,9 dari fraksi mol pelarut | 0,4 |
| Mode `% massa` | 3–40 % bahan wangi | 18 % |
| Mode `Fraksi mol` (PTD) | Pelarut 0,1–0,5 | 0,3 |
| Bobot peran 2 : 1 : 1 | Aktif atau tidak | Aktif |
| Jumlah yang dibuat | Gram, bisa diubah setelah menghitung | 100 g |

Mode PTD dengan bobot peran nonaktif setara dengan metode klasik: semua bahan punya OV yang sama.

Peran di kalkulator selalu ditentukan dari Psat: top di atas 1 Pa, heart di atas 0,01 Pa, selebihnya base.

## Proses hitung

`solveEquations()` berjalan saat **Hitung takaran** ditekan:

1. Mengambil data senyawa dari `compounds`.
2. Menjalankan solver di isolate lewat `compute()`, supaya layar tidak macet.
3. Menghitung γ, OV, dan OV pelarut.
4. Memeriksa bahan yang mentok di batas takaran (`diagnoseFormula`).
5. Menghitung panel lanjutan: penguapan, accord, iklim, dan keamanan.
6. Menyiapkan catatan formula. Catatan masuk riwayat hanya jika **Simpan formula** ditekan.

## Tata letak

| Lebar layar | Tampilan |
|---|---|
| Di bawah 720 px (HP) | Tab **Parameter** dan **Hasil**. Tab Hasil terbuka sendiri setelah perhitungan selesai |
| 720 px ke atas (tablet, desktop) | Panel parameter 336 px di kiri, hasil di kanan |

Tabel yang lebih lebar dari layarnya bisa digeser ke samping. Di HP, diagram oktonari memakai nomor dan nama bahannya ada di daftar bawah diagram, sedangkan filter famili di dialog **Tambah bahan** menjadi satu baris yang bisa digeser. Batas 720 px ada di `_twoColumnMinWidth`.

## Panel hasil

Urutan dari atas ke bawah:

| Panel | Isi | Kode |
|---|---|---|
| Takaran | Gram atau ml (tombol **g / ml**), % massa, dan fraksi mol tiap bahan. Dalam ml, bahan padat atau tanpa densitas tetap ditulis dalam gram, dan totalnya perkiraan | `solver_page.dart`, `buildFormulation()` |
| Peringatan ambang bau | Muncul jika ambang bau suatu bahan ternyata ambang di air atau tidak punya rujukan | [threshold_note.dart](../lib/threshold_note.dart) |
| Diagnosis keseimbangan | Bahan terlalu lemah atau kuat, tombol **Cari pengganti** | [formula_advice.dart](../lib/engine/formula_advice.dart) |
| Keamanan bahan | Larangan, batas IFRA, alergen, bahan tanpa data | [ifra_safety.dart](../lib/ifra_safety.dart) |
| Profil aroma ABC | Porsi famili per waktu | [abc_headspace_card.dart](../lib/abc_headspace_card.dart) |
| Perubahan aroma | Kekuatan bau tiap bahan selama 24 jam | [advanced_visualization_widgets.dart](../lib/advanced_visualization_widgets.dart) |
| Odour value dan koefisien aktivitas | OV, bobot, γ, ln γᶜ, ln γᴿ | [unifac.dart](../lib/engine/unifac.dart) |
| Klasifikasi note | Porsi top, heart, base dan diagram ternary | [classify_note.dart](../lib/classify_note.dart), [ternary_painter.dart](../lib/ternary_painter.dart) |
| Diagram oktonari | OV semua bahan dan pelarut, skala log | [octonary_painter.dart](../lib/octonary_painter.dart) |
| Kekuatan dan ketahanan bahan | Dominasi, ROI, dan lama tercium | [pw_roi_integration.dart](../lib/pw_roi_integration.dart) |
| Kekuatan campuran | ROI campuran dan dominasi per bahan, note, dan famili | `classify_note.dart` |
| Profil, karakter, dan perubahan accord | Harmoni dan perubahan accord | [accord_intelligence.dart](../lib/accord_intelligence.dart) |
| Performa menurut iklim | Ketahanan di lima iklim | [climate_model.dart](../lib/climate_model.dart) |

Angka di **Perubahan aroma** dipakai untuk membandingkan bahan dan waktu. Skalanya berbeda dari OV di tabel hasil.

Rumus panel lanjutan dijelaskan di [modul 5](05-model-analisis.md).

Panel notes selalu berusaha mengisi ketiga kelompok. Jika satu kelompok kosong, `groupNoteIndices()` memindahkan bahan terdekat ke sana. Karena itu, kelompok di panel ini bisa berbeda dari peran yang dipakai solver.

Diagram octonary dirancang untuk 8 sumbu. Jika bahan kurang dari 8, sisanya diisi kosong; jika lebih, jumlah sumbunya bertambah.

## Mengganti bahan

**Cari pengganti** muncul jika formula belum seimbang. **Ganti** atau **Tambah** hanya mengubah daftar bahan. Hasil baru muncul setelah **Hitung takaran** ditekan lagi.

## Widget pendukung

| File | Fungsi |
|---|---|
| [abc_compound_picker.dart](../lib/abc_compound_picker.dart) | Dialog **Tambah bahan**: cari nama, saring per famili, pilih beberapa sekaligus |
| [responsive.dart](../lib/responsive.dart) | `ResponsiveGrid` (kartu yang turun baris) dan `MinWidthScroll` (tabel yang bisa digeser) |
| [sheet.dart](../lib/sheet.dart) | Komponen tampilan bersama. Lihat [Tampilan](13-tampilan.md) |
| [color_theme.dart](../lib/color_theme.dart) | Warna dan font `AppTheme`, dipakai kedua mode |

## Data bahan

Saat dibuka, kalkulator memakai salinan katalog di perangkat. Server hanya dihubungi saat tombol perbarui ditekan. Rinciannya ada di [sinkronisasi katalog](04-mesin-dart.md#sinkronisasi-katalog).

## Batasan

- Riwayat formula hanya ada di memori dan belum punya halaman untuk membukanya.
- Pelarut dicari berdasarkan nama persis: `Ethanol`, `Water`, `DPG`. Pelarut baru dari server belum bisa dipilih di sini dan akan muncul sebagai senyawa pewangi.
