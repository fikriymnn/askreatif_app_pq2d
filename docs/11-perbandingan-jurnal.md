# 11. Perbandingan dengan jurnal

[← Daftar modul](README.md)

Kadarohman, Sardjono, Salsabila, dan Aditama, "Formulasi Parfum Aroma Woody-Floral melalui Pendekatan Relative Odor Impact dan Odor Value", *Chemica Isola* 5(1), 2025, hlm. 23–29.

Jurnal ini membuat dua formula dari enam bahan yang sama: **F1A3** dengan pendekatan *Relative Odor Impact* (ROI), dan **F2A3** dengan pendekatan odour value (OV) memakai POSapp. Halaman ini membandingkan keduanya dengan perhitungan project.

**Kesimpulan:** rumus OV dan hampir semua data bahan sama. Koefisien aktivitas (γ) berbeda jauh, sehingga F2A3 tidak seimbang menurut project.

## Yang sama

| Hal | Hasil |
|---|---|
| Rumus OV | Dengan γ dari jurnal, keenam OV di Tabel 3 keluar dengan selisih di bawah 0,2 % |
| Massa F2A3 | Sama dengan Tabel 4 |
| Psat dan ambang bau | Sama, kecuali ambang bau Romandolida dan Cashmeran (lihat [perbedaan lain](#perbedaan-lain)). Ambang bau benzil asetat di project dulu 1,66 × 10⁻³ g/m³, lalu diganti ke angka jurnal karena sumbernya ditemukan (*Perfumery Radar 2.0*, Tabel 3) |
| Ketahanan 15 jam | Dry-down backend memperkirakan OV lima bahan masih di atas 1 setelah 15 jam, kecuali benzil asetat |
| Batas IFRA | Geraniol dan cashmeran di kedua parfum jadi (konsentrat 15 %) berada di bawah batas |

## Koefisien aktivitas dan OV F2A3

Dihitung pada komposisi bibit F2A3 dengan data bahan dari jurnal:

| Bahan | x | γ jurnal | γ project | OV jurnal | OV project |
|---|---|---|---|---|---|
| Benzil asetat | 0,0936 | 0,171 | 1,626 | 64 | 607 |
| Romandolida | 0,3735 | 0,627 | 1,342 | 64 | 137 |
| Geraniol | 0,0665 | 0,132 | 1,246 | 59 | 555 |
| Cashmeran | 0,0437 | 0,120 | 1,653 | 54 | 746 |
| Vanillin | 0,1091 | 0,126 | 0,786 | 72 | 451 |
| Javanol | 0,0136 | 0,039 | 1,731 | 71 | 3.168 |

- OV terbesar dibagi terkecil adalah 1,3 di jurnal dan 23 di project. Javanol paling dominan.
- γ project sama dengan pustaka `thermo` (UNIFAC asli) untuk gugus kimia yang dipakai project.
- Penyebab bedanya belum pasti. Kode Agustus 2025 di git memakai suku residual yang disederhanakan, tetapi versi POSapp yang dipakai untuk jurnal tidak ditemukan di git.
- Hasil uji panelis tetap berlaku, karena yang diuji adalah campuran nyatanya. Yang terpengaruh adalah penjelasan bahwa OV-nya seimbang.

Tabel ini memakai ambang bau dari jurnal. Dengan ambang yang sekarang dipakai project, OV Romandolida menjadi sekitar 13.700 dan Cashmeran sekitar 8.400, sehingga keduanya melewati javanol.

## Perbedaan lain

| Hal | Jurnal | Project |
|---|---|---|
| Ambang bau Romandolida | 4 × 10⁻⁵ g/m³ | 4 × 10⁻⁷ g/m³ (0,4 ng/L), dari Liu dkk. 2016 |
| Ambang bau Cashmeran | 1 × 10⁻⁵ g/m³ | 8,9 × 10⁻⁷ g/m³ (0,89 ng/L), dari Felker dkk. 2015 |
| Porsi terbesar satu bahan | Romandolida 53 % mol bahan wangi | Batas solver 50 %, jadi F2A3 tidak bisa dihasilkan ulang |
| Kekuatan bahan | ROI, linalool acuan, makin **besar** makin kuat | [ROI](05-model-analisis.md) dari model, linalool = 100, arah sama |
| Formula dari ROI dan H% | Ada | Tidak ada |

ROI jurnal dan ROI project searah, tetapi nilainya tidak bisa saling menggantikan: project menghitungnya dari Psat, massa molar, dan ambang bau.

## Yang perlu dicek di naskah jurnal

1. Javanol F1A3 tertulis 2 % di abstrak dan kesimpulan, tetapi 5 % di Tabel 2 dan 4. Totalnya sekitar 100 % hanya dengan 5 %.
2. Di Tabel 2, rumus `H% × 100 / ROI` memberi cashmeran 18,8, vanillin 33,3, dan javanol 0,8. Yang tertulis 12, 12, dan 5.
3. ROI cashmeran dan vanillin adalah 80 dan 60 di Tabel 1 dan 2, tetapi 60 dan 80 di Tabel 3.
4. OV etanol dan air tertukar antara abstrak dan Tabel 3. Persentase keduanya di Tabel 4 juga tertukar dibanding massanya.
5. OV etanol dari angka jurnal sendiri sekitar 35, bukan 0,00344. Kesimpulan bahwa bau pelarut tertutup perlu ditinjau ulang.
6. Psat air tertulis 31,7 × 10⁻⁴ Pa, seharusnya sekitar 3.170 Pa.
7. Aroma F2A3 disebut melati di pembahasan, tetapi vanila di abstrak dan kesimpulan.

## Tes

Angka di atas dijaga oleh [test_journal_reference.py](../backend/tests/test_journal_reference.py) dan [journal_reference_test.dart](../test/journal_reference_test.dart): OV memakai γ jurnal, massa F2A3 (hanya backend), dan γ project. Dry-down, batas IFRA, dan F1A3 dihitung manual dan tidak dites terhadap jurnal.
