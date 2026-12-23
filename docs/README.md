# Dokumentasi ASKREATIF

ASKREATIF adalah aplikasi untuk menyusun formula parfum. Aplikasi menghitung takaran bahan supaya tiap bahan tercium sesuai porsinya, lalu membantu konsultan melayani pelanggan dari brief sampai order.

Project ini punya dua bagian:

- **Aplikasi Flutter** (`lib/`): dipakai konsultan di HP, tablet, desktop, atau web.
- **Backend FastAPI + PostgreSQL** (`backend/`): menyimpan data dan menghitung formula untuk mode konsultan.

## Dua mode aplikasi

| | Kalkulator | Mode konsultan |
|---|---|---|
| Tujuan | Eksperimen dan analisis formula | Melayani pelanggan dari awal sampai order |
| Perhitungan | Di perangkat (Dart) | Di server (Python) |
| Perlu server | Tidak | Ya |
| Penyimpanan | Hanya di memori, hilang saat aplikasi ditutup | Database |
| Kode | [solver_page.dart](../lib/solver_page.dart) | [lib/consultant/](../lib/consultant) |

Solver di kedua sisi memakai algoritma yang sama. Kesamaannya dijaga oleh [solver_parity_test.dart](../test/solver_parity_test.dart).

## Arsitektur

```mermaid
flowchart LR
  W[WelcomePage] --> K[Kalkulator]
  W --> C[Mode konsultan]
  K --> E[Mesin Dart<br/>lib/engine]
  K --> S[Sinkron katalog<br/>compound_sync]
  C --> A[ApiClient]
  S --> A
  A -->|HTTP /api/v1| R[Router FastAPI]
  R --> V[Services]
  V --> P[Engine Python]
  R --> D[(PostgreSQL)]
```

## Daftar modul

| No | Dokumen | Isi | Kode |
|---|---|---|---|
| 1 | [Instalasi](01-instalasi.md) | Menjalankan backend dan aplikasi, konfigurasi, rilis | `backend/`, folder platform |
| 2 | [Mode konsultan](02-mode-konsultan.md) | Alur kerja, halaman, state, klien API | `lib/consultant/` |
| 3 | [Kalkulator](03-kalkulator.md) | Input, proses hitung, panel hasil | `lib/solver_page.dart` dan widget-nya |
| 4 | [Mesin perhitungan Dart](04-mesin-dart.md) | UNIFAC, odour value, solver, saran pengganti, data bahan | `lib/engine/`, `lib/compound*.dart` |
| 5 | [Model analisis lanjutan](05-model-analisis.md) | Penguapan, accord, iklim, IFRA, riwayat | `lib/*.dart` lainnya |
| 6 | [Backend: API](06-backend-api.md) | Semua endpoint, aturan, contoh | `backend/app/routers/`, `schemas.py` |
| 7 | [Backend: engine dan services](07-backend-engine.md) | Solver, dry-down, brief, rekomendasi | `backend/app/engine/`, `services/` |
| 8 | [Backend: database](08-backend-database.md) | Tabel, migrasi, data awal | `models.py`, `migrations/`, `seed/` |
| 9 | [Pengujian](09-pengujian.md) | Cara menjalankan dan cakupan tes | `test/`, `backend/tests/` |
| 10 | [Catatan teknis](10-catatan-teknis.md) | Masalah yang ditemukan dan keterbatasan | – |
| 11 | [Perbandingan dengan jurnal](11-perbandingan-jurnal.md) | Kecocokan dengan jurnal Chemica Isola 2025 | `test_journal_reference.py`, `journal_reference_test.dart` |
| 12 | [Perbandingan dengan Perfumer's Workbook](12-perbandingan-perfumers-workbook.md) | Rumus formulasi Workbook (PerfumersWorld) dan bedanya dengan ASKREATIF | – |
| 13 | [Tampilan](13-tampilan.md) | Warna, font, komponen, dan aturan desain | `lib/color_theme.dart`, `lib/sheet.dart` |
| 14 | [Deploy ke VPS](14-deploy-vps.md) | Menyiapkan server, deploy otomatis, login, cadangan | `docker-compose.prod.yml`, `deploy.sh`, `.github/` |

Baru bergabung? Baca 1, lalu 2 atau 3, lalu 10.

## Istilah

| Istilah | Arti |
|---|---|
| **Psat** | Tekanan uap jenuh pada 25 °C, dalam Pa. Makin besar, makin cepat menguap. |
| **Ambang bau (Thr)** | Kadar terkecil di udara yang masih tercium, dalam g/m³. |
| **γ (gamma)** | Koefisien aktivitas: seberapa jauh perilaku bahan menyimpang dari campuran ideal. |
| **UNIFAC** | Metode menghitung γ dari gugus kimia penyusun molekul. |
| **OV (odour value)** | Kadar bahan di udara dibagi ambang baunya. OV di bawah 1 praktis tidak tercium. |
| **Headspace** | Udara tepat di atas parfum, yaitu yang tercium. |
| **Dry-down** | Perubahan aroma selama parfum menguap. |
| **Famili ABC** | 26 kelompok aroma berkode A–Z, misalnya C = Citrus, R = Rose, W = Wood. |
| **Profil ABC** | Porsi tiap famili dalam bau satu bahan, totalnya 100 %. Contoh: Limonene `C90 F10`. |
| **Peran (role)** | Top, heart, atau base note. |
| **Konsentrat** | Semua bahan wangi, tanpa pelarut. |
| **PTD / PTP** | *Perfumery Ternary Diagram / Point*. PTP adalah titik ketika semua bahan punya OV sama. |
| **ROI** | *Relative Odor Impact*: kekuatan bau bahan dibanding Linalool = 100. Makin besar, makin kuat. Bukan *return on investment*. |

## Satuan

| Besaran | Satuan |
|---|---|
| Massa molar | g/mol |
| Tekanan uap | Pa pada 25 °C |
| Ambang bau | g/m³ di udara |
| Densitas | g/mL pada 25 °C |
| Konsentrasi produk | % massa |
| Komposisi di dalam solver | fraksi mol |
