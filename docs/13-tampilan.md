# 13. Tampilan

[← Daftar modul](README.md) · Kode: [color_theme.dart](../lib/color_theme.dart), [sheet.dart](../lib/sheet.dart)

Tampilannya meniru meja timbang yang terang. Hijau logo dipakai di bidang besar, lembar putih untuk hasil, dan strip pencium (blotter) sebagai penanda famili aroma.

## Aturan

- Warna lain hanya berasal dari famili ABC, peran bahan, dan peringatan.
- Tidak memakai gradien, bayangan, ikon di dalam kotak, atau label huruf besar semua.
- Teks memakai bahasa Indonesia dan huruf kapital hanya di awal kalimat. Istilah parfum seperti *odour value*, *accord*, dan *top note* tetap.
- Latar berwarna hanya untuk masalah yang perlu diperhatikan. Info biasa cukup teks.
- Satu animasi: kipas strip di halaman awal, terbuka sekali. Animasi ini mati jika perangkat meminta gerakan dikurangi.

## Warna

Semua warna ada di `AppTheme`. Tema Material dibuat oleh `appTheme()` dan dipakai kedua mode.

| Token | Nilai | Pemakaian |
|---|---|---|
| `bg` | `#E4ECE6` | Latar halaman |
| `bgSurface` | `#F5F9F6` | Panel samping dan dialog |
| `bgCard` | `#FFFFFF` | Lembar isi |
| `brand` | `#184A38` | Bidang besar, tombol utama |
| `roleTop`, `roleHeart`, `roleBase` | `#4B7519`, `#A23A60`, `#6B4A33` | Peran bahan |

## Font

| Font | Pemakaian | Lisensi |
|---|---|---|
| Gantari | Semua teks | SIL Open Font License, [OFL.txt](../assets/fonts/gantari/OFL.txt) |
| Roboto | Angka di tabel dan huruf Yunani, lewat `figures()` | Apache 2.0, [LICENSE.txt](../assets/fonts/roboto/LICENSE.txt) |

Roboto dipakai untuk angka karena lebar digitnya sama, sehingga kolom angka lurus. Digit Gantari tidak sama lebar dan font itu tidak punya huruf γ.

## Komponen

| Komponen | Fungsi |
|---|---|
| `Sheet` | Lembar putih dengan judul dan keterangan |
| `DataSheet` | Tabel angka, bisa digeser jika layar sempit |
| `Blotter`, `FamilyMark` | Strip pencium berwarna famili |
| `MeterBar`, `ColorKey` | Batang proporsi dan legenda |
| `Notice` | Peringatan |
| `AskLogo` | Logo dengan warna yang bisa diatur |

Kartu mode konsultan (`SectionCard`, `NoticeBox`) ada di [common.dart](../lib/consultant/widgets/common.dart) dan memakai warna yang sama.
