# 7. Backend: engine dan services

[← Daftar modul](README.md) · Kode: [engine/](../backend/app/engine), [services/](../backend/app/services)

`engine/` berisi rumus murni tanpa database. `services/` menghubungkan rumus dengan data dan bentuk respons API. Versi engine saat ini **2.3.1** (`ENGINE_VERSION` di `formulate.py`) dan tersimpan di setiap formula.

## Engine

### [unifac.py](../backend/app/engine/unifac.py)

Koefisien aktivitas γ. R, Q, dan parameter interaksi diambil dari paket `thermo`, tidak diketik manual. Pasangan gugus tanpa parameter menghasilkan `UnknownGroupError`.

Nama `CHO` ambigu di `thermo`, jadi dipetakan khusus: `CHO` untuk aldehida dan `CH-O` untuk eter.

### [odor.py](../backend/app/engine/odor.py)

    OV = γ · x · Psat · M / (Thr · R · T)

Sumber: Mata, Gomes & Rodrigues, *Ind. Eng. Chem. Res.* 44 (2005) 4435.

### [notes.py](../backend/app/engine/notes.py)

| Peran | Psat | Bobot target |
|---|---|---|
| top | > 1 Pa | 2 |
| heart | > 0,01 Pa | 1 |
| base | ≤ 0,01 Pa | 1 |

Bobot ini titik awal untuk disetel konsultan, bukan nilai literatur.

### [solver.py](../backend/app/engine/solver.py)

Algoritmanya sama dengan [solver Dart](04-mesin-dart.md#solver--ov_solverdart). Targetnya `OV ∝ w`, dengan batas bawah 0,01 fraksi mol atau 2 % konsentrat (mana yang lebih kecil) dan batas atas 50 % konsentrat.

### Dry-down

Kode: [drydown.py](../backend/app/engine/drydown.py)

    dn/dt = −k · γ · x · Psat − a · n
    a = 1,32 · (M/100)^−2,7 per jam, untuk M ≥ 100

γ dihitung ulang selama komposisi berubah. Hasil dilaporkan pada 0, 15 menit, 1, 4, dan 8 jam. Konstanta k dikalibrasi supaya lapisan etanol murni (7870 Pa) habis dalam sekitar 10 menit. Suku a adalah penyerapan ke kulit (Kasting & Saiyasombati, *Int. J. Cosmet. Sci.* 2001, 23, 49). Pelarut ringan tidak memakainya karena di luar data penulisnya.

Dibandingkan dengan pelepasan aroma dari kulit yang diukur Vuilleumier dkk. (*Int. J. Cosmet. Sci.* 1995, 17, 61), selisihnya sekitar 14 poin persen (RMS) tanpa menyetel ulang k. Pembandingnya ada di `test_drydown_reference.py`. Yang paling bisa diandalkan tetap **urutan** bahan memudar, bukan waktu pastinya.

### [headspace.py](../backend/app/engine/headspace.py)

Porsi tiap famili ABC di udara, ditimbang dengan OV dan tanpa pelarut. Bahan tanpa profil dianggap 100 % famili utamanya.

### Saran famili dari brief

Kode: [brief.py](../backend/app/engine/brief.py)

1. **Kata kunci.** Frasa terpanjang dicocokkan lebih dulu, jadi "kayu manis" masuk Spice dan bukan Vanilla. Kata ulang dan akhiran seperti "bunga-bunga" atau "mawarnya" dikenali.
2. **Negasi.** "Tidak terlalu manis" membuat famili terkait masuk daftar hindari.
3. **Riwayat.** Jika sebuah kata muncul di minimal 2 sesi lama yang punya bahan disukai, famili yang disukai di sesi itu ikut menambah skor (bobot 0,8).

`MaterialStat.rank` mengurutkan bahan dengan tingkat suka yang dihaluskan, supaya bahan yang disukai 1 dari 1 tidak mengalahkan 8 dari 10:

    rank = (suka + 1) / (total + 2) + 0,05 · (rata-rata nilai − 3)

## Services

### [formulate.py](../backend/app/services/formulate.py)

`compute()` dipakai `/calc/solve`, `/calc/recommend`, dan `/formulations`:

1. Tentukan peran: dari permintaan, lalu `note_role` bahan, lalu Psat.
2. Jalankan solver. Untuk target konsentrasi, fraksi pelarut dicari dengan maksimal 8 iterasi.
3. Hitung γ, OV, gram, dan ml. Bahan padat tidak diberi ml. Untuk volume campuran, bahan padat dan bahan tanpa densitas dianggap 1 g/ml, sama seperti di kalkulator.
4. Susun peringatan dalam bahasa Indonesia.
5. Hitung profil ABC dan dry-down.

Peringatan muncul untuk: ambang bau yang ternyata [ambang di air](10-catatan-teknis.md#data-yang-belum-lengkap) atau tidak punya rujukan, densitas kosong, OV < 1, bahan di atas 45 % massa konsentrat, bahan padat, pelarut yang paling dominan, dan solver yang belum mencapai target.

### Rekomendasi bahan

Kode: [recommend.py](../backend/app/services/recommend.py)

**Status bahan**

| Status | Arti |
|---|---|
| `ok` | Sesuai target |
| `too_weak` | Di batas atas, tetapi OV masih kurang |
| `too_strong` | Di batas bawah, tetapi OV masih berlebih |
| `off_brief` | Profilnya tidak punya famili yang diminta |

**Mencari pengganti**, untuk maksimal 3 bahan bermasalah:

    skor = 0,55 · kemiripan profil + 0,30 · kecocokan kekuatan
         + 0,15 · peran sama (+ 0,05 jika ada stok)

- Jika calon teratas kemiripannya di bawah 0,7, dua bahan bisa diusulkan sebagai pasangan.
- Dua calon teratas diuji dengan menghitung ulang formula. `check.improves` bernilai `true` jika keseimbangan membaik.

**Usulan tambahan** muncul jika famili target kurang dari 5 % headspace, atau tidak ada bahan heart atau base.

## Mengubah engine

1. Naikkan `ENGINE_VERSION` jika hasil perhitungan berubah.
2. Samakan solver Dart dan `solver_parity.json`.
3. Jalankan tes di kedua sisi.
