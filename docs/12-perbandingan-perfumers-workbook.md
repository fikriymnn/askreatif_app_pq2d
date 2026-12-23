# 12. Perbandingan dengan The Perfumer's Workbook

[← Daftar modul](README.md)

The Perfumer's Workbook v26.6 (PerfumersWorld, Stephen V. Dowthwaite) adalah software formulasi berbasis sistem ABC. Halaman ini mencatat cara Workbook menghitung formula, lalu membandingkannya dengan ASKREATIF. Yang dibahas hanya perhitungan formulasi; harga dan biaya tidak dibahas.

**Kesimpulan:** Workbook memakai angka empiris hasil penciuman (ROI dan umur bau di blotter) dan rata-rata tertimbang yang sederhana. ASKREATIF memakai termodinamika (γ UNIFAC, Psat, ambang bau). Konsep alurnya mirip: brief → famili ABC → bahan → komposisi → headspace ABC → penyesuaian. Rumus di tiap langkahnya berbeda, jadi angka kedua aplikasi tidak bisa dibandingkan langsung.

## Cara analisis

- Workbook versi portable dijalankan di Windows, 12 Desember 2026.
- Rumus dibaca dari binary Mac `Workbook` di paket yang sama. Binary itu build debug dengan nama fungsi C++ yang masih utuh, dibongkar dengan LIEF dan Capstone.
- Rumus yang ditandai ✅ sudah dicocokkan dengan angka yang tampil di aplikasi, memakai formula contoh ROSE (23 bahan). Tanda 🔍 berarti dibaca dari kode tapi belum dicocokkan. Tanda ≈ berarti strukturnya jelas tapi ambangnya perkiraan.

> **Lisensi.** Pasal 11 `PWLicence.txt` melarang software dan database-nya dimasukkan, seluruhnya atau sebagian, ke produk lain tanpa izin tertulis. Rumus dan konsep boleh diimplementasikan ulang. **Data bahan Workbook (ROI, umur bau, profil ABC, bobot deskriptor di `godwizard.ini`) tidak boleh masuk ke repo ini.** Ini sejalan dengan [phase 5d](05-model-analisis.md#relative-impact-dan-umur-bau--pw_roi_databasedart), yang sudah menghapus tabel PerfumersWorld.

## Bagian A: cara Workbook menghitung

### Data per bahan

| Field | Arti |
|---|---|
| `Impact` (ROI) | Diukur dengan hidung, Linalool sintetis = 100. Bahan uji diteteskan ke blotter sampai impact-nya sama dengan sejumlah tetap linalool. **Makin besar, makin kuat.** Median 100, rentang 1–9999. |
| `ClassHr` | Umur bau: jam sampai bahan lemah atau tidak lagi berkarakter di blotter |
| `Class` | Profil ABC: 26 angka A–Z, totalnya sekitar 100 |
| `Perfume_1..20` | Skor kecocokan 0–9 untuk 20 jenis produk |

### Rumus

| Fitur | Rumus | Status |
|---|---|---|
| ROI formula | `Σ(qᵢ·ROIᵢ) / Σqᵢ` | ✅ ROSE: 79 |
| Umur bau formula | `Σ(qᵢ·Lifeᵢ) / Σqᵢ` | ✅ ROSE: 43 jam |
| Headspace ABC pada waktu t | lihat [di bawah](#headspace-abc-dan-penguapan) | ✅ ROSE t = 0 dan t = 20 jam |
| Top / heart / base | Life < 12 jam → top, < 48 jam → heart, lainnya base | 🔍 |
| Linear accord | `qᵢ = 100 / ROIᵢ`, lalu normalisasi ke 100. Kuantitas lama diabaikan, jadi tiap bahan menyumbang headspace yang sama | 🔍 |
| Inverse accord | `qᵢ = ROIᵢ / 100`, lalu normalisasi. Bahan berimpact tinggi makin menonjol | 🔍 |
| Ubah skala total | `qᵢ · totalBaru / totalLama` | 🔍 |
| Specific note A–Z | `qᵢ · (1 + a/100)` untuk bahan dengan porsi huruf tersebut > 0 | 🔍 |
| Performa produk | `Σ(qᵢ·skorᵢ[k]) / Σqᵢ` | 🔍 |
| Deskripsi → ABC | tiap kata deskriptor: `bobot = panjang_teks / (posisi_karakter + 1)`, lalu `ABC[k] += bobot · nilai[kata][k]` dan dinormalisasi ke 100. Kata yang lebih awal lebih berat | 🔍 |
| Pengenceran tetes | seri 10 % → 1 % → 0,1 % → 0,01 %, tiap tingkat 1 tetes + 9 tetes pelarut | dari teks bantuan |

### Headspace ABC dan penguapan

Dari `OdourPresenter::viewGraph`:

    T        = Σ (Lifeᵢ · qᵢ)                   (tidak dibagi Σq)
    adjLifeᵢ = 2·T·Lifeᵢ / (Lifeᵢ + T)
    sisaᵢ(t) = (adjLifeᵢ − t) / adjLifeᵢ        (berkurang linear)
    ABC[k]   = Σᵢ ROIᵢ · qᵢ · sisaᵢ(t) · Cᵢ[k]
    total    = jumlah ABC[k] yang positif
    %[k]     = max(ABC[k], 0) · 100 / total

- Waktu digeser dari 0 sampai umur bau formula, dengan langkah 0,1 jam.
- Karena T tidak dibagi Σq, hasilnya sedikit berubah kalau total formula diganti dari 100 ke 1000. Untuk bahan yang life-nya jauh di bawah T, `adjLife ≈ 2·Life`.
- Bahan yang sudah habis (sisa < 0) tetap mengurangi famili-nya. Famili yang totalnya negatif baru dinolkan di akhir.

### Modification Wizard

Bahan yang memenuhi syarat dikalikan `(1 + a/100)`; a bisa negatif. `avgLife` adalah umur bau formula.

| Mode | Syarat bahan | Status |
|---|---|---|
| Top note | Life ≤ avgLife/3, atau famili B/C/F/G dengan Life < avgLife | 🔍 |
| Middle note | Life antara avgLife/3 dan avgLife, atau famili H–O, R, S | ≈ |
| Bottom note | Life ≥ 0,66 · avgLife, atau famili U/V/W/X/Y | ≈ |
| Freshness | famili T, G, C | ≈ |
| Floweriness | famili utama I/J/L/M/N/O/R, atau Z dengan famili kedua floral | ≈ |
| Smoothness | ROI 10–120 dan famili D/L/M/V/X dinaikkan, ROI > 120 diturunkan | ≈ |
| Strength, Depth | berbasis ROI dan profil ABC | ≈ |

### Pembuat formula otomatis (G.O.D. Wizard)

1. Deskripsi diubah menjadi target ABC (rumus di tabel atas).
2. Bahan disaring: semua, stok, natural, kecocokan produk, pelarut, allergen-free, jumlah maksimal, IFRA, FEMA.
3. `FormulaSynthesis::solveForTarget` mencari komposisi dengan update multiplikatif `wᵢ ← wᵢ · exp(0,5 · gradᵢ / skala)`, maksimal 200 iterasi, mulai dari bobot seragam. Tujuannya headspace ABC (ROI × profil) mendekati target. ≈
4. Ada bias top/heart/base: faktor `1 + bias · (band − 1) · 0,5`, minimal 0,05. ≈
5. Hasilnya dinormalisasi ke 100 dan dibulatkan.

Ada juga mesin klasik (`RuleBasedSynthesis`) yang memilih bahan per famili dengan parameter `[GODVariables]` di `godwizard.ini`.

## Bagian B: perbandingan dengan ASKREATIF

| Aspek | Workbook | ASKREATIF | Catatan |
|---|---|---|---|
| Kekuatan bahan | ROI empiris, Linalool = 100, **makin besar makin kuat** | [ROI](05-model-analisis.md#relative-odor-impact-dan-umur-bau--pw_roi_databasedart) = `100 · S(bahan) / S(Linalool)`, `S = Psat·M/Thr` | Arahnya sama sejak 23 Desember 2026, nilainya tidak: Workbook empiris, ASKREATIF dari model |
| Umur bau bahan | Diukur di blotter | `600 · 7870 / (3600 · Psat)` jam, maksimal 2000 | ASKREATIF hanya dari Psat; tidak ada efek ambang bau |
| Kekuatan formula | Rata-rata ROI tertimbang q | Porsi OV ideal (γ = 1) | Workbook tidak memakai Psat atau ambang bau sama sekali |
| Headspace ABC | `ROI · q · sisa(t) · profil` | `OV · profil` ([headspace.py](../backend/app/engine/headspace.py)) | Konsepnya sama: profil ditimbang dengan "seberapa tercium". ASKREATIF lebih fisik |
| Penguapan | Linear terhadap umur bau | Raoult + UNIFAC + penyerapan kulit, sama di backend ([drydown.py](../backend/app/engine/drydown.py)) dan kalkulator ([evaporation.dart](../lib/evaporation.dart)) | Dibandingkan dengan data kulit di [modul 7](07-backend-engine.md#dry-down) |
| Top/heart/base | Dari umur bau: < 12 jam, < 48 jam | Dari Psat: > 1 Pa, > 0,01 Pa ([notes.py](../backend/app/engine/notes.py), `classify_note.dart`) | Lihat temuan di bawah |
| Keseimbangan bahan | Linear accord `100/ROI` | Solver OV dengan bobot peran (top 2, heart 1, base 1) | Linear accord ≈ titik PTP (semua OV sama) |
| Formula dari H% | Tidak ada fitur langsung | Tidak ada ([modul 11](11-perbandingan-jurnal.md#perbedaan-lain)) | Bisa ditambah: `qᵢ ∝ H%ᵢ · 100 / ROIᵢ` |
| Penyesuaian karakter | Kuantitas dikali `1 + a/100` per syarat life/famili | Bobot peran digeser, atau target tiap bahan dikali `1 + 0,25 · porsi famili`, lalu solver dijalankan ulang (phase 5e) | ASKREATIF menjaga keseimbangan OV; Workbook tidak |
| Brief → famili ABC | Jumlah bobot kata, kata awal lebih berat | Aturan kata kunci + frasa multi-kata + negasi + belajar dari riwayat ([brief.py](../backend/app/engine/brief.py)) | ASKREATIF lebih lengkap, tapi belum memberi bobot posisi kata |
| Formula otomatis dari target ABC | Ada (optimasi multiplikatif) | Belum; yang ada saran bahan dan pengganti ([recommend.py](../backend/app/services/recommend.py)) | Kandidat fitur berikutnya |
| Performa per jenis produk | 20 produk, skor 0–9 | Belum; keamanan hanya IFRA kategori 4 | Perlu data skor milik sendiri |
| Skala total, gram/ml | Ada | Ada ([formulation_engine.dart](../lib/formulation_engine.dart)) | Setara |
| Pengenceran tetes | Ada (seri 10×) | Belum | Mudah ditambah |

### Temuan di kode ASKREATIF

- **Batas Psat top/heart/base tidak seragam** (diperbaiki 23 Desember 2026). `classifyDynamicNote()` di [roi.dart](../lib/roi.dart) memakai ≥ 5 Pa dan ≥ 0,3 Pa, dan label penguapan di [evaporation.dart](../lib/evaporation.dart) memakai 5 / 0,5 / 0,05 Pa. Sementara itu `classify_note.dart` dan `notes.py` memakai > 1 Pa dan > 0,01 Pa, sehingga Geraniol, Eugenol, dan bahan lain dengan Psat 1–5 Pa tampil sebagai top di satu panel dan heart di panel lain. Sekarang semua kode Dart memakai `psatRole()` di [note_role.dart](../lib/note_role.dart), termasuk `NoteRole.fromPsat` di mode konsultan, pemilih bahan, dan model iklim. [note_role_test.dart](../test/note_role_test.dart) memastikan konstantanya sama dengan `notes.py` dan semua panel memberi peran yang sama. Label "Top-Mid" di grafik penguapan ikut hilang.
- **Istilah ROI dan RI dipakai untuk dua arah skala** (diperbaiki 23 Desember 2026). Workbook dan jurnal memakai ROI (besar = kuat), project dulu memakai RI (kecil = kuat). Sekarang project juga memakai ROI.

## Ide yang bisa diambil

Semua memakai data ASKREATIF sendiri, bukan data Workbook.

1. **Formula otomatis dari target ABC.** Sasarannya headspace ABC berbasis OV, bukan ROI, memakai optimasi multiplikatif seperti Workbook atau solver yang sudah ada.
2. **Bobot posisi kata di brief.** Kata yang disebut lebih awal oleh pelanggan biasanya lebih penting.
3. **Mode H%** untuk konsultasi cepat: konsultan mengisi porsi headspace yang diinginkan, aplikasi menghitung komposisi.
4. **Pengenceran tetes** di lembar formula untuk takaran sangat kecil.
5. **Skor kecocokan produk** (sabun, sampo, lilin, dan seterusnya) bila ASKREATIF melayani selain parfum alkohol.
