# 6. Backend: API

[← Daftar modul](README.md) · Kode: [routers/](../backend/app/routers), [schemas.py](../backend/app/schemas.py)

Alamat dasar: `http://localhost:8000/api/v1`. Skema lengkap dan interaktif ada di `/docs`.

Tanpa `SITE_PASSWORD`, API **tidak memakai login**: siapa pun yang bisa menjangkau server dapat membaca dan mengubah data. Di server, satu login bersama (HTTP Basic) menjaga semua alamat kecuali `/health`. Lihat [Deploy ke VPS](14-deploy-vps.md#login).

## Ringkasan endpoint

| Metode | Path | Fungsi |
|---|---|---|
| GET | `/health` (tanpa `/api/v1`) | Cek server |
| GET | `/abc-families` | Daftar famili ABC |
| GET | `/unifac/groups` | Gugus UNIFAC yang boleh dipakai |
| GET, POST | `/materials` | Daftar, tambah bahan |
| GET, PATCH | `/materials/{id}` | Detail, ubah bahan |
| POST | `/calc/solve` | Hitung formula tanpa menyimpan |
| POST | `/calc/recommend` | Diagnosis dan saran pengganti |
| GET, POST | `/customers` | Daftar, tambah pelanggan |
| GET, PATCH | `/customers/{id}` | Detail, ubah pelanggan |
| GET, POST | `/consultations` | Daftar, buat sesi |
| GET | `/consultations/{id}` | Detail sesi dan penilaiannya |
| POST | `/consultations/{id}/ratings` | Simpan penilaian bahan |
| GET, POST | `/formulations` | Daftar, hitung dan simpan formula |
| GET | `/formulations/{id}` | Detail formula |
| GET, POST | `/orders` | Daftar, buat order |
| GET | `/orders/{id}` | Detail order |
| POST | `/orders/{id}/status` | Ubah status |
| GET, POST | `/orders/{id}/feedback` | Lihat, simpan feedback |
| POST | `/suggest/families` | Brief menjadi saran famili |
| GET | `/suggest/materials` | Bahan menurut kesukaan pelanggan |
| GET | `/stats` | Angka dasbor |
| GET, POST | `/brief-keywords` | Daftar, tambah aturan kata |
| PATCH | `/brief-keywords/{id}` | Ubah bobot aturan |

Tidak ada endpoint DELETE.

## Bahan — [materials.py](../backend/app/routers/materials.py)

**Filter `GET /materials`:** `q` (nama), `family`, `solvent`, `in_stock`. Semua filter digabung dengan AND. `family=C` mengembalikan bahan yang profilnya mengandung C, porsi terbesar dulu.

**Wajib saat menambah:** `name`, `mw`, `psat_pa`, `odor_threshold_g_m3`, `unifac_groups`.

Aturan:

- Nama harus unik. Nama tidak bisa diubah lewat PATCH.
- Gugus UNIFAC dan famili harus dikenal.
- `abc_profile` dinormalkan ke total 100.
- PATCH menggabungkan `sources` per kolom. Teks kosong menghapus sumber kolom itu.
- Kolom wajib tidak bisa dikosongkan.

## Perhitungan — [calc.py](../backend/app/routers/calc.py)

### `POST /calc/solve`

| Kolom | Keterangan |
|---|---|
| `fragrance_ids` | Minimal 2, tidak boleh berulang |
| `solvents` | `[{material_id, ratio}]`, total `ratio` = 1 |
| `concentration_pct` **atau** `total_solvent_fraction` | Isi tepat satu |
| `batch_gram` | Bawaan 100 |
| `volume_ml` | Jika diisi, menggantikan `batch_gram` |
| `roles` | `{id: "top" \| "heart" \| "base"}` |
| `role_weights` | Bawaan top 2, heart 1, base 1 |
| `material_weights` | Faktor target per bahan, 0,05–20 |
| `dry_down` | Bawaan `true` |

Contoh dengan ID dari database baru (Limonene 18, Geraniol 1, Vanillin 6, Ethanol 42). ID di database lain bisa berbeda.

```json
{
  "fragrance_ids": [18, 1, 6],
  "solvents": [{"material_id": 42, "ratio": 1}],
  "concentration_pct": 18,
  "volume_ml": 50
}
```

Hasilnya, diringkas:

| Bahan | Peran | OV | Gram | ml |
|---|---|---|---|---|
| Limonene | top | 422 | 0,65 | 0,78 |
| Geraniol | top | 422 | 2,96 | 3,39 |
| Vanillin | heart | 125 | 3,65 | ditimbang |
| Ethanol | – | 2291 | 33,11 | 42,18 |

Di contoh ini `converged` bernilai `false`, karena Vanillin mendekati batas 50 % konsentrat. Respons menyertakan `warnings` yang menjelaskannya, ditambah `headspace_abc`, `dry_down`, `mixture_density_g_ml`, dan `suggested_solvent_fraction`.

### `POST /calc/recommend`

Isi sama dengan `/calc/solve`, ditambah `target_families` dan `max_candidates` (1–6, bawaan 3). Permintaan ini menghitung beberapa formula, jadi butuh lebih lama. Cara kerjanya ada di [modul 7](07-backend-engine.md#rekomendasi-bahan).

## Sesi dan formula — [consultations.py](../backend/app/routers/consultations.py)

- Satu panggilan `ratings` bisa memuat seluruh sesi. Penilaian selalu **ditambahkan**, tidak menimpa yang lama.
- `POST /formulations` menghitung ulang di server sebelum menyimpan. Isinya sama dengan `/calc/solve`, ditambah `name` dan `consultation_id` (opsional).

## Order dan feedback

Kode: [orders.py](../backend/app/routers/orders.py)

```mermaid
stateDiagram-v2
  [*] --> pending
  pending --> paid
  paid --> macerating
  macerating --> ready
  ready --> delivered
  pending --> cancelled
  paid --> cancelled
```

- Perpindahan lain ditolak dengan kode 409.
- Status `macerating` mengisi `maceration_start` (bawaan hari ini) dan `ready_date` (bawaan +7 hari).
- Feedback diterima saat order `ready` atau `delivered`, sekali per order.

## Saran dan statistik — [insights.py](../backend/app/routers/insights.py)

- `/suggest/families` mengembalikan famili yang disarankan, famili yang dihindari, dan alasannya.
- `/suggest/materials` mengurutkan bahan menurut tingkat kesukaan. Nilai 0,5 berarti belum ada data. Bahan terlarang tidak disertakan, begitu juga di `/calc/recommend`. `/calc/solve` tetap menerimanya.
- `/stats` menghitung pendapatan dari order berstatus `paid` ke atas, tidak termasuk yang dibatalkan.
- Aturan kata tidak bisa dihapus. Bobot 0 menonaktifkannya.

## Kode galat

| Kode | Arti |
|---|---|
| 404 | Data tidak ditemukan |
| 409 | Bentrok: nama sudah ada, status tidak boleh, atau feedback sudah ada |
| 422 | Input tidak valid |

## Menambah endpoint

1. Buat skema di `schemas.py`.
2. Tambah fungsi di router yang sesuai. Router baru didaftarkan di [main.py](../backend/app/main.py).
3. Jalankan perhitungan berat lewat `run_in_threadpool`.
4. Tambah tes di `backend/tests/`, lalu metode di `api_client.dart`.
