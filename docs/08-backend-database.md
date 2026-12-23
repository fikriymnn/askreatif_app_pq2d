# 8. Backend: database

[← Daftar modul](README.md) · Kode: [models.py](../backend/app/models.py), [migrations/](../backend/migrations), [seed/](../backend/app/seed)

## Relasi tabel

```mermaid
erDiagram
  customers ||--o{ consultations : punya
  customers ||--o{ orders : memesan
  consultations ||--o{ material_ratings : mencatat
  consultations |o--o{ formulations : menghasilkan
  materials ||--o{ material_ratings : dinilai
  formulations ||--o{ orders : dibuat
  orders ||--o| feedback : menerima
  abc_families |o--o{ materials : mengelompokkan
  abc_families ||--o{ brief_keywords : dituju
```

## Tabel

Semua tabel punya `created_at` dan `updated_at`, kecuali `abc_families`.

| Tabel | Isi | Kolom penting |
|---|---|---|
| `abc_families` | 26 famili aroma | `code` (kunci utama), `name`, `description`, `source` |
| `materials` | Bahan wangi dan pelarut | Lihat di bawah |
| `brief_keywords` | Kata di brief → famili | `keyword`, `family`, `weight`; pasangan kata dan famili unik |
| `customers` | Pelanggan | `name`, `phone`, `email`, `notes` |
| `consultations` | Sesi | `brief`, `tags`, `suggested_families`, `consultant` |
| `material_ratings` | Hasil mencium | `liked`, `score` (1–5), `note` |
| `formulations` | Formula tersimpan | `components` (JSON), `score`, `engine_version` |
| `orders` | Pesanan | `volume_ml`, `concentration_pct`, `price`, `status`, `ready_date` |
| `feedback` | Penilaian setelah pakai | `rating`, `longevity_rating`, `matches_brief`, `would_reorder`; satu per order |

### Kolom `materials`

| Kolom | Wajib | Keterangan |
|---|---|---|
| `name` | Ya | Unik |
| `mw`, `psat_pa`, `odor_threshold_g_m3` | Ya | Dipakai solver |
| `unifac_groups` | Ya | JSON, misalnya `{"CH3": 1, "CH2": 1, "OH": 1}` |
| `density_g_ml` | Tidak | Untuk menghitung ml |
| `physical_state` | Tidak | `liquid` atau `solid` |
| `abc_family`, `abc_profile` | Tidak | Famili utama dan porsinya |
| `note_role` | Tidak | Jika kosong, ditentukan dari Psat |
| `relative_impact`, `odor_life_hours` | Tidak | Tidak dipakai perhitungan |
| `is_solvent`, `in_stock`, `verified` | Ya | Penanda; ada nilai bawaan |
| `sources` | Ya | Kutipan sumber per kolom; bawaan kosong |

`verified` dimaksudkan untuk bahan yang Psat dan ambang baunya berasal dari rujukan. Aplikasi tidak memeriksanya otomatis.

Data tetap sebagai JSON pada `formulations.components`, jadi formula lama tidak berubah saat data bahan diedit.

## Migrasi

| Revisi | Perubahan |
|---|---|
| 0001 | Skema awal |
| 0002 | Kolom `physical_state` |
| 0003 | Memperbaiki 7 nilai Psat, sebagian besar tersimpan dalam mmHg |
| 0004 | Tabel `brief_keywords` |
| 0005 | Kolom `abc_profile` |
| 0006 | Mengganti 6 ambang bau tanpa sumber. Nilai yang sudah diedit konsultan tidak diubah |
| 0007 | Mengganti ambang bau Romandolide, dengan aturan yang sama |
| 0008 | Mengganti ambang bau Cashmeran dan Helvetolida, dengan aturan yang sama |
| 0009 | Mengganti ambang bau enam bahan dan mencatat sumber untuk Javanol, Galaxolide, Ambroxan, dan Evernyl. Baris yang nilai atau catatan sumbernya sudah diubah konsultan dilewati |
| 0010 | Mengganti ambang bau Patchouli Alcohol, dengan aturan yang sama seperti 0009 |
| 0011 | Mengganti ambang bau Menthol, dengan aturan yang sama seperti 0009 |
| 0012 | Menandai tiga ambang bau yang sebenarnya ambang di air. Nilainya tidak berubah |
| 0013 | Mengganti empat ambang bau dan enam Psat, serta memperbarui dua catatan sumber. Aturannya sama seperti 0009 |
| 0014 | Mengganti ambang bau Linalool, dengan aturan yang sama. Mengubah ROI semua bahan |

[migrate.py](../backend/app/migrate.py) menjalankan migrasi saat server mulai. Database lama tanpa catatan Alembic ditandai sebagai revisi 0001, bukan dibuat ulang.

Setelah mengubah `models.py`, jalankan dari `backend/`:

```bash
alembic revision --autogenerate -m "jelaskan perubahannya"
```

Periksa file yang dihasilkan, lalu mulai ulang API. `test_migrations.py` gagal jika model dan migrasi tidak cocok.

## Data awal

| File | Isi |
|---|---|
| [abc_families.json](../backend/app/seed/abc_families.json) | 26 famili |
| [materials.json](../backend/app/seed/materials.json) | 66 bahan: 63 bahan wangi dan 3 pelarut |
| [brief_keywords.json](../backend/app/seed/brief_keywords.json) | 419 aturan kata |

[load.py](../backend/app/seed/load.py) hanya menambah baris baru dan mengisi kolom kosong. Hasil edit konsultan tidak ditimpa. Akibatnya, **mengubah nilai di file JSON tidak mengubah database yang sudah terisi**; pakai migrasi atau `PATCH /materials/{id}`.

Kolom yang sengaja dikosongkan lewat API akan terisi lagi saat server mulai ulang, jika file JSON punya nilainya.

Untuk memuat data awal secara manual:

```bash
python -m app.seed.load
```
