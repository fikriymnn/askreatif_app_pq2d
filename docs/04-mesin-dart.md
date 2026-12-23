# 4. Mesin perhitungan Dart

[← Daftar modul](README.md) · Kode: [lib/engine/](../lib/engine)

Modul ini adalah inti kalkulator. Semua file di `lib/engine/` murni Dart tanpa widget, jadi bisa berjalan di isolate dan mudah diuji.

```mermaid
flowchart LR
  C[compound.dart] --> U[unifac.dart]
  G[group_params + amn] --> U
  U -->|γ| O[odor_value.dart]
  O -->|OV| S[ov_solver.dart]
  S --> F[formula_advice.dart]
  P[abc_profiles.dart] --> F
```

## UNIFAC — [unifac.dart](../lib/engine/unifac.dart)

Menghitung koefisien aktivitas γ pada 298,15 K:

    ln γ = ln γᶜ (ukuran dan bentuk molekul) + ln γᴿ (interaksi antargugus)

| Fungsi | Hasil |
|---|---|
| `activityCoefficients(comps, x)` | γ tiap komponen |
| `unifacTerms(comps, x)` | Bagian kombinatorial dan residual |
| `unifacDecomposed(comps, x)` | Rincian untuk tabel di layar |

Data pendukung:

- [group_params.dart](../lib/group_params.dart): volume R dan luas permukaan Q tiap gugus.
- [amn_selected_groups.dart](../lib/amn_selected_groups.dart): parameter interaksi antargugus dalam Kelvin (Hansen dkk., 1991).

> **Hati-hati:** tabel `amn` disimpan terbalik (transpose). Nilai a_mn dibaca dari `amn[n][m]`. Selalu ambil lewat `_interaction()`, jangan langsung dari tabel.

Pasangan gugus yang tidak ada di tabel dianggap 0 di Dart. Backend menolaknya dengan galat.

## Odour value — [odor_value.dart](../lib/engine/odor_value.dart)

    OV = γ · x · Psat · M / (Thr · R · T)

| Fungsi | Kegunaan |
|---|---|
| `odorValues` | OV bahan wangi |
| `solventOdorValue` | OV satu pelarut |
| `ovBalance` | Selisih terbesar ln OV dari rata-ratanya; 0 berarti seimbang |

## Solver — [ov_solver.dart](../lib/engine/ov_solver.dart)

Solver mencari komposisi yang membuat OV tiap bahan sebanding dengan bobotnya, `OV ∝ w`.

**Cara kerja `solveOvBalance`:**

1. Tebakan awal: bahan yang lebih kuat diberi porsi lebih kecil.
2. Hitung γ dan OV.
3. Hitung tingkat target, yaitu rata-rata `ln(OV/w)`. Bahan yang mentok di batas atas dan masih di bawah target tidak ikut dirata-rata.
4. Turunkan bahan yang terlalu kuat, naikkan yang terlalu lemah.
5. Ulangi sampai selisih < 0,05 atau 800 iterasi. Komposisi terbaik yang ditemukan dikembalikan.

**Batas tiap bahan:**

| Batas | Nilai |
|---|---|
| Bawah | Terkecil dari 0,01 fraksi mol dan 2 % konsentrat |
| Atas | 50 % konsentrat, sehingga satu bahan tidak menguasai formula |

**Fungsi lain:**

| Fungsi | Kegunaan |
|---|---|
| `solveAtConcentration` | Mencari fraksi pelarut untuk target % massa: maksimal 8 langkah, toleransi 0,05 poin persen |
| `defaultWeightsFor` | Bobot dari peran: top 2, heart 1, base 1 |
| `gramComposition` | Mengubah fraksi mol menjadi gram |

`converged: false` artinya target belum tercapai. Hasilnya tetap bisa dipakai sebagai komposisi terbaik yang ditemukan.

## Saran pengganti — [formula_advice.dart](../lib/engine/formula_advice.dart)

Versi offline dari [rekomendasi backend](07-backend-engine.md#rekomendasi-bahan).

- `diagnoseFormula()`: menandai bahan **terlalu lemah** (mentok di batas atas) atau **terlalu kuat** (mentok di batas bawah). Ringan, dijalankan setiap kali menghitung.
- `recommendForFormula()`: mencari pengganti dan menguji dua calon teratas dengan menghitung ulang. Berat, jadi panggil lewat `compute()`.

Beda dengan backend: versi ini tidak memeriksa kesesuaian dengan brief dan tidak menghitung stok.

## Data senyawa — [compound.dart](../lib/compound.dart)

`Compound` berisi nama, `mw`, `psat`, `thr`, dan `groups`.

| Variabel | Isi |
|---|---|
| `builtinCompounds` | 43 bahan bawaan aplikasi, termasuk 3 pelarut |
| `compounds` | Daftar yang sedang dipakai; bisa diganti hasil sinkronisasi |

Isolate tidak berbagi variabel global. Kirim data katalog sebagai argumen `compute()`, seperti pada `FormulaAdviceInput`.

## Profil ABC — [abc_profiles.dart](../lib/abc_profiles.dart)

Berisi 26 famili (nama, deskripsi, warna) dan profil tiap bahan. Nilainya **perkiraan awal ASKREATIF**, bukan data PerfumersWorld.

`headspaceAbc()` menghitung karakter campuran dengan OV sebagai penimbang:

    ABC[k] = Σ OVᵢ · Cᵢ[k] / 100, lalu diskalakan ke 100 %

## Sinkronisasi katalog

[compound_sync.dart](../lib/compound_sync.dart) menyamakan data kalkulator dengan server. Urutan sumber: **server → salinan di perangkat → data bawaan**.

- Bahan dari server menggantikan bahan bawaan yang namanya sama. Bahan bawaan lain tetap ada.
- Bahan yang gugusnya tidak didukung kalkulator dilewati dan dicatat di `CatalogStatus.skipped`.
- Jika server tidak bisa dihubungi, data yang sedang dipakai tidak berubah.
- Salinan disimpan di `shared_preferences` dengan kunci `calculator.catalog.v1`.

## Mengubah mesin

- **Mengubah ambang bau:** ubah juga [materials.json](../backend/app/seed/materials.json) beserta sumbernya, lalu buat migrasi untuk database yang sudah terisi.
- **Mengubah solver:** ubah juga [solver.py](../backend/app/engine/solver.py), lalu buat ulang `test/fixtures/solver_parity.json` dari backend.
- **Menambah bahan bawaan:** isi `compound.dart` dan `abc_profiles.dart`, lalu samakan dengan `backend/app/seed/materials.json`. [database_test.dart](../test/database_test.dart) memeriksa massa molar terhadap gugusnya.
- **Menambah gugus UNIFAC:** isi `group_params.dart` dan `amn_selected_groups.dart` (ingat, tabelnya terbalik).
