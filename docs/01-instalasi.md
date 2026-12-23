# 1. Instalasi dan konfigurasi

[← Daftar modul](README.md)

## Kebutuhan

| Untuk | Yang diperlukan |
|---|---|
| Aplikasi | Flutter dengan Dart 3.14.2 atau lebih baru (`pubspec.yaml`). Versi yang dipakai saat dokumen ini ditulis: Flutter 3.50.2. |
| Backend dengan Docker | Docker dan Docker Compose |
| Backend tanpa Docker | Python 3.12 (versi di `Dockerfile`) |

Kalkulator bisa dipakai tanpa backend. Mode konsultan wajib memakai backend.

## Menjalankan backend

### Dengan Docker

```bash
cd backend
```

```bash
cp .env.example .env
```

Ganti `POSTGRES_PASSWORD` di `.env`, lalu:

```bash
docker compose up --build
```

- Dokumentasi API interaktif: <http://localhost:8000/docs>
- Cek kesehatan: <http://localhost:8000/health>

Compose menjalankan dua service: `db` (PostgreSQL 16, port 5432, data di volume `pgdata`) dan `api` (port 8000).

### Tanpa Docker

Cara cepat untuk pengembangan, dengan SQLite. Jalankan dari folder `backend/`:

```bash
python3 -m venv .venv
```

```bash
.venv/bin/pip install -r requirements-dev.txt
```

```bash
DATABASE_URL=sqlite:///./dev.db .venv/bin/uvicorn app.main:app --reload
```

Untuk PostgreSQL sendiri, isi `DATABASE_URL` seperti contoh di `.env.example`.

### Yang terjadi saat server mulai

1. Migrasi Alembic yang belum dijalankan diterapkan.
2. Data awal dimuat: 26 famili ABC, 66 bahan, 419 aturan kata kunci. Data yang sudah ada tidak ditimpa.
3. API siap menerima permintaan.

### Variabel lingkungan

Dibaca oleh [config.py](../backend/app/config.py) dari environment atau file `.env`.

| Variabel | Bawaan | Fungsi |
|---|---|---|
| `DATABASE_URL` | PostgreSQL di `localhost:5432` | Alamat database |
| `CORS_ORIGINS` | `["*"]` | Asal web yang boleh mengakses, dalam format JSON |
| `SEED_ON_STARTUP` | `true` | Muat data awal saat mulai |
| `SITE_USER`, `SITE_PASSWORD` | `askreatif`, kosong | Login seluruh situs. Kosong berarti tanpa login |
| `WEB_DIR` | kosong | Folder build Flutter web yang ikut disajikan |
| `POSTGRES_USER`, `POSTGRES_PASSWORD`, `POSTGRES_DB` | `askreatif` | Dipakai oleh Docker Compose |

## Menjalankan aplikasi

Dari folder utama project:

```bash
flutter pub get
```

```bash
flutter run
```

Pilih perangkat dengan `-d`, misalnya `flutter run -d macos` atau `flutter run -d chrome`.

### Menghubungkan aplikasi ke server

Buka **Mode konsultan → Pengaturan**, isi alamat, tekan **Tes koneksi**, lalu **Simpan**.

| Aplikasi berjalan di | Alamat |
|---|---|
| Laptop yang sama dengan server | `http://localhost:8000` |
| Emulator Android | `http://10.0.2.2:8000` |
| HP atau tablet di Wi-Fi yang sama | `http://<IP laptop>:8000` |

Alamat ini juga dipakai kalkulator untuk memperbarui data bahan.

### Izin jaringan per platform

| Platform | Setelan |
|---|---|
| Android | Izin `INTERNET` dan `usesCleartextTraffic="true"`, jadi HTTP biasa diizinkan |
| iOS, macOS | `NSAllowsLocalNetworking`: HTTP biasa hanya untuk jaringan lokal. Server di internet perlu HTTPS |
| macOS | Entitlement `network.client` aktif untuk debug dan release |

## Paket yang dipakai

**Aplikasi:** `material_ui` (komponen UI), `http` (panggilan API), `shared_preferences` (pengaturan dan salinan katalog), `cupertino_icons`. Paket `fl_chart` dan `dropdown_search` terdaftar, tetapi tidak dipakai di `lib/`.

**Backend:** FastAPI, Uvicorn, SQLAlchemy 2, Psycopg 3, Pydantic Settings, Alembic, dan `thermo` (parameter UNIFAC).

## Sebelum rilis

- Ganti ID aplikasi Android. Saat ini masih `com.example.askreatif_app`.
- Buat kunci penandatanganan Android. Build release masih memakai kunci debug.
- Untuk server publik, ikuti [Deploy ke VPS](14-deploy-vps.md), jangan `backend/docker-compose.yml`.
- Baca [catatan teknis](10-catatan-teknis.md), terutama bagian keamanan bahan.
