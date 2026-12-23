# 9. Pengujian

[← Daftar modul](README.md)

Hasil pada 23 Desember 2026: 325 tes Flutter dan 100 tes backend lulus, dan `flutter analyze` tidak menemukan masalah. Tes backend dijalankan dengan SQLite.

## Aplikasi

```bash
flutter test
```

```bash
flutter analyze
```

| File | Yang diuji |
|---|---|
| `unifac_test.dart` | γ terhadap data eksperimen, misalnya benzena dalam air |
| `ptd_reference_test.dart` | Tabel 8 dari Mata dkk. (2006) |
| `journal_reference_test.dart` | Formula F2A3 dari [jurnal](11-perbandingan-jurnal.md) |
| `seed_parity_test.dart` | Ambang bau dan Psat bawaan aplikasi sama dengan data awal backend |
| `evaporation_test.dart` | Penguapan sama dengan backend, skor accord 0–1, satuan iklim |
| `ov_solver_test.dart` | Batas, total fraksi, dan keseimbangan solver |
| `solver_parity_test.dart` | Hasil Dart sama dengan backend |
| `formula_advice_test.dart` | Diagnosis dan saran pengganti |
| `database_test.dart` | Massa molar cocok dengan gugus UNIFAC |
| `abc_profiles_test.dart` | Profil berjumlah 100 % dan rumus headspace |
| `abc_compound_picker_test.dart` | Dialog **Tambah bahan** |
| `compound_sync_test.dart` | Sinkronisasi, salinan offline, data bawaan |
| `pw_roi_model_test.dart` | ROI dan umur bau |
| `note_role_test.dart` | Batas Psat top/heart/base sama di semua panel dan di backend |
| `threshold_note_test.dart` | Peringatan ambang di air dan tanpa rujukan: kalkulator, sinkronisasi, dan kecocokan dengan backend |
| `ifra_safety_test.dart` | Batas, larangan, alergen, dan cakupan katalog |
| `solver_page_layout_test.dart` | Kalkulator di lebar 360, 390, 768, 900, dan 1440 px: tidak ada yang meluap, tab di HP, grafik tidak kosong |
| `solver_page_safety_test.dart` | Panel keamanan di kalkulator |
| `consultant/safety_test.dart` | Peringatan di halaman formula dan dialog order |
| `consultant/api_client_test.dart` | Alamat, galat, dan pembacaan respons |
| `consultant/consultant_flow_test.dart` | Alur mode konsultan di layar HP dan tablet |
| `consultant/format_test.dart` | Format angka dan tanggal |

Tes mode konsultan memakai [fake_api.dart](../test/consultant/fake_api.dart), jadi tidak perlu server.

## Backend

Dari folder `backend/`, setelah lingkungan Python siap ([modul 1](01-instalasi.md#tanpa-docker)):

```bash
.venv/bin/python -m pytest
```

Tes memakai SQLite sementara. Untuk PostgreSQL, isi `TEST_DATABASE_URL` dengan database **kosong dan terpisah**.

| File | Yang diuji |
|---|---|
| `test_engine.py` | UNIFAC, titik rujukan Mata dkk., massa molar |
| `test_journal_reference.py` | OV, massa, dan γ F2A3 dari [jurnal](11-perbandingan-jurnal.md) |
| `test_solver_v2.py` | Bobot peran, batas, dry-down, validasi |
| `test_drydown_reference.py` | Dry-down terhadap data kulit Vuilleumier dkk. (1995) |
| `test_headspace.py` | Profil ABC, edit bahan, bobot per bahan, peringatan ambang di air |
| `test_recommend.py` | Rekomendasi bahan |
| `test_regulatory.py` | Bahan terlarang tidak disarankan |
| `test_insights.py` | Brief, negasi, riwayat, statistik |
| `test_api.py`, `test_flow.py` | Endpoint dan alur dari pelanggan sampai feedback |
| `test_migrations.py` | Migrasi naik, turun, dan database lama |
| `test_seed.py` | Data awal dan sumbernya |

## Yang belum diuji

- Panel lanjutan di [modul 5](05-model-analisis.md), selain ROI dan umur bau.
- Halaman kalkulator secara utuh.
- Aplikasi yang terhubung ke server sungguhan.
