# 2. Mode konsultan

[← Daftar modul](README.md) · Kode: [lib/consultant/](../lib/consultant)

Mode ini mendampingi konsultan melayani pelanggan. Semua data dan perhitungan ada di server.

## Alur kerja

```mermaid
flowchart LR
  A[Sesi baru<br/>pelanggan + brief] --> B[Cium bahan<br/>suka / tidak / nilai]
  B --> C[Susun formula]
  C --> D[Simpan]
  D --> E[Order]
  E --> F[Maserasi]
  F --> G[Serahkan]
  G --> H[Feedback]
  H -.data.-> A
```

## Navigasi

[consultant_shell.dart](../lib/consultant/pages/consultant_shell.dart) menampilkan lima tab: **Sesi, Katalog, Order, Data, Pengaturan**. Tata letak mengikuti lebar jendela:

| Ukuran | Lebar | Navigasi |
|---|---|---|
| Compact | < 600 | Bilah bawah |
| Medium | 600–839 | Rel samping |
| Expanded | ≥ 840 | Rel samping; label melebar mulai 1200. Halaman formula menjadi dua kolom |

## Halaman

### Sesi — [sessions_page.dart](../lib/consultant/pages/sessions_page.dart)

Daftar sesi, terbaru di atas. `SessionDetailPage` menampilkan brief, famili yang dipilih, hasil mencium, dan formula tersimpan. Dari sini konsultan bisa menambah penilaian atau menyusun formula dari bahan yang disukai.

### Sesi baru — [new_session_page.dart](../lib/consultant/pages/new_session_page.dart)

1. Pilih pelanggan baru atau cari yang sudah pernah datang (minimal 2 huruf).
2. Tulis brief dengan kata-kata pelanggan.
3. Aplikasi meminta saran famili 450 ms setelah konsultan berhenti mengetik.
4. Famili dengan keyakinan ≥ 0,5 dipilih otomatis, paling banyak 4. Begitu konsultan memilih sendiri, pilihan otomatis berhenti. Tombol **Pakai saran** mengembalikannya.

Jika saran gagal dimuat, famili tetap bisa dipilih manual.

### Cium bahan — [smelling_page.dart](../lib/consultant/pages/smelling_page.dart)

- Menampilkan bahan yang **famili utamanya** termasuk pilihan sesi, ditambah bahan yang dipilih manual atau pernah dinilai.
- Dalam tiap famili, bahan yang paling disukai pelanggan sebelumnya tampil lebih dulu.
- Memberi bintang tanpa memilih suka/tidak akan mengisinya otomatis: 3 ke atas berarti suka.
- Hanya penilaian baru atau yang berubah yang dikirim.
- Formula bisa disusun setelah ada minimal 2 bahan yang disukai.

File ini juga berisi `pickMaterials()`, pemilih bahan yang dipakai halaman formula.

### Susun formula — [formula_page.dart](../lib/consultant/pages/formula_page.dart)

**Input**

| Input | Pilihan |
|---|---|
| Bahan | Minimal 2; peran tiap bahan otomatis atau ditentukan sendiri |
| Konsentrasi | Extrait 25 %, EDP 18 %, EDT 10 %, EDC 4 %, atau slider 2–40 % |
| Jumlah yang dibuat | 30, 50, 100, atau angka lain sampai 5000, dalam **ml** (bawaan) atau **g**. Mengganti satuan tidak mengubah angkanya. Order selalu dalam ml |
| Pelarut | Satu pelarut; bawaannya etanol |
| Bobot peran | 0,5–4 untuk tiap peran; bawaan 2 : 1 : 1 |

**Hasil**

- Ringkasan konsentrasi, isi, densitas, dan keseimbangan.
- Peringatan dari server.
- Resep dalam gram dan ml. Bahan padat ditandai "timbang".
- Batang keseimbangan bau. Batang sama panjang berarti tepat target.
- Profil aroma ABC per waktu dan perkiraan dry-down.

**Sesuaikan karakter.** Satu ketukan mengubah target, lalu langsung menghitung ulang.

| Tombol | Efek |
|---|---|
| Lebih segar | Bobot top +0,5 |
| Lebih tahan lama | Bobot base +0,5 |
| Pembuka lebih lembut | Bobot top −0,5 |
| + / − per famili | Target tiap bahan dikali atau dibagi `1 + 0,25 × porsi famili`, dibatasi 0,2–5 |

**Rekomendasi bahan** berjalan hanya saat tombolnya ditekan. Setelah bahan diganti, konsultan perlu menekan **Hitung ulang**. Jika input berubah, hasil lama ditandai dan tidak bisa disimpan sampai dihitung ulang.

### Pemeriksaan keamanan

Kode: [safety.dart](../lib/consultant/safety.dart). Kartu **Keamanan bahan** muncul di atas resep setiap kali formula dihitung. Dialog **Buat order** mengulang peringatan kritis dan bahan yang belum ada datanya, mengikuti konsentrasi yang diketik di dialog. Batas dan sumbernya ada di [modul 5](05-model-analisis.md#keamanan--ifra_safetydart).

### Order — [orders_page.dart](../lib/consultant/pages/orders_page.dart), [order_actions.dart](../lib/consultant/pages/order_actions.dart)

Order dibuat dari formula yang sudah disimpan. Tab ini menampilkan order aktif (yang paling cepat siap di atas) atau semua order. Lama maserasi bawaan 7 hari, bisa 1–90. Order yang dibatalkan tidak bisa diaktifkan lagi. Aturan status ada di [API order](06-backend-api.md#order-dan-feedback).

### Katalog — [catalog_page.dart](../lib/consultant/pages/catalog_page.dart)

Cari berdasarkan nama atau CAS, saring per famili atau pelarut. Lembar detail menampilkan nilai beserta sumbernya.

### Edit dan tambah bahan — [material_edit_page.dart](../lib/consultant/pages/material_edit_page.dart)

- Nilai fisik baru **wajib diberi sumber**. Saat nilai diubah, sumber lama dikosongkan.
- Angka boleh ditulis `0,0947` atau `1.87e-7`.
- Pada bahan baru, massa molar dicocokkan dengan gugus UNIFAC, dengan toleransi 0,6 g/mol. Nama harus unik.
- Pada bahan lama, massa molar dan gugus UNIFAC hanya bisa diubah lewat API.
- Editor memberi tahu jika ada gugus yang tidak didukung kalkulator offline.
- Keluar dengan perubahan yang belum disimpan akan meminta konfirmasi.

### Data — [stats_page.dart](../lib/consultant/pages/stats_page.dart)

Jumlah konsultasi, pelanggan, order aktif, pendapatan, bahan dan famili favorit, status order, feedback, serta kata yang sering muncul di brief.

### Pengaturan — [settings_page.dart](../lib/consultant/pages/settings_page.dart)

Alamat server dan nama konsultan. Nama ini tercatat di tiap sesi.

## Kode pendukung

| File | Tanggung jawab |
|---|---|
| [controller.dart](../lib/consultant/controller.dart) | `ConsultantController` (`ChangeNotifier`): alamat server, nama konsultan, daftar famili dan bahan |
| [consultant_scope.dart](../lib/consultant/consultant_scope.dart) | Membagikan controller. `of()` ikut membangun ulang, `read()` untuk callback |
| [navigation.dart](../lib/consultant/navigation.dart) | `pushConsultant()` dan `replaceConsultant()`: membuka halaman sambil membawa scope dan tema |
| [api/api_client.dart](../lib/consultant/api/api_client.dart) | Satu metode per endpoint, batas waktu 30 detik, pesan galat bahasa Indonesia (`ApiException`) |
| [api/models.dart](../lib/consultant/api/models.dart) | Kelas data yang mengikuti `backend/app/schemas.py` |
| [format.dart](../lib/consultant/format.dart) | Format angka, rupiah, dan tanggal Indonesia |
| [theme.dart](../lib/consultant/theme.dart) | Tema (`appTheme()`), ukuran jendela, warna famili dan peran. Lihat [Tampilan](13-tampilan.md) |
| [widgets/common.dart](../lib/consultant/widgets/common.dart) | Komponen bersama: `SectionCard`, `FamilyBadge`, `RoleChip`, `StarRating`, `ErrorPanel`, dan lainnya |

Data yang tersimpan di perangkat (`shared_preferences`): `consultant.api_base_url` dan `consultant.name`.

## Menambah fitur

**Endpoint baru:** tambah model di `models.dart`, metode di `api_client.dart`, dan jawaban tiruan di [fake_api.dart](../test/consultant/fake_api.dart).

**Halaman baru:** selalu buka lewat `pushConsultant()`. `Navigator.push` biasa membuat halaman kehilangan `ConsultantScope`.
