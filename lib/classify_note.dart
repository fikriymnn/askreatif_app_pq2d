import 'dart:math';

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/accord_intelligence.dart';
import 'package:askreatif_app/climate_model.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/note_role.dart';
import 'package:askreatif_app/octonary_painter.dart';
import 'package:askreatif_app/pw_roi_integration.dart';
import 'package:askreatif_app/sheet.dart';
import 'package:askreatif_app/ternary_painter.dart';
import 'package:material_ui/material_ui.dart';

import 'responsive.dart';

Map<String, List<int>> groupNoteIndices(List<Compound> comps) {
  // === TAHAP 1: Klasifikasi berdasarkan Psat standar industri ===
  Map<String, List<int>> groups = {"Top": [], "Middle": [], "Base": []};

  for (int i = 0; i < comps.length; i++) {
    final String key = switch (psatRole(comps[i].psat)) {
      PsatRole.top => "Top",
      PsatRole.heart => "Middle",
      PsatRole.base => "Base",
    };
    groups[key]!.add(i);
  }

  // === TAHAP 2: Fallback jika ada group yang kosong ===
  // Urutkan semua index berdasarkan Psat descending
  List<int> sortedByPsat = List.generate(comps.length, (i) => i);
  sortedByPsat.sort((a, b) => comps[b].psat.compareTo(comps[a].psat));

  // Jika Top kosong → ambil senyawa dengan Psat tertinggi
  if (groups["Top"]!.isEmpty) {
    int candidate = sortedByPsat.firstWhere(
      (i) => !groups["Top"]!.contains(i),
      orElse: () => sortedByPsat.first,
    );
    // Pindahkan dari group lain ke Top
    groups["Middle"]!.remove(candidate);
    groups["Base"]!.remove(candidate);
    groups["Top"]!.add(candidate);
  }

  // Jika Base kosong → ambil senyawa dengan Psat terendah
  if (groups["Base"]!.isEmpty) {
    int candidate = sortedByPsat.lastWhere(
      (i) => !groups["Base"]!.contains(i),
      orElse: () => sortedByPsat.last,
    );
    groups["Middle"]!.remove(candidate);
    groups["Top"]!.remove(candidate);
    groups["Base"]!.add(candidate);
  }

  // Jika Middle kosong → ambil dari group terbesar (yang punya > 1 senyawa)
  if (groups["Middle"]!.isEmpty) {
    // Cari group dengan senyawa terbanyak
    String donorGroup =
        groups["Top"]!.length >= groups["Base"]!.length ? "Top" : "Base";

    if (groups[donorGroup]!.length > 1) {
      // Ambil senyawa paling "tengah" dari donor group
      List<int> donorSorted = List.from(groups[donorGroup]!);
      donorSorted.sort((a, b) => comps[b].psat.compareTo(comps[a].psat));

      // Dari Top ambil yang Psat-nya paling rendah (paling mendekati Middle)
      // Dari Base ambil yang Psat-nya paling tinggi (paling mendekati Middle)
      int candidate =
          donorGroup == "Top" ? donorSorted.last : donorSorted.first;

      groups[donorGroup]!.remove(candidate);
      groups["Middle"]!.add(candidate);
    }
  }

  return groups;
}

/// Shares of top, heart and base, and where the blend sits in the triangle.
Widget buildNotesAndTernary(
  List<Compound> selectedList,
  List<double> optimizedFractions,
  List<double> ovValues,
) {
  final groups = groupNoteIndices(selectedList);
  double share(String g) => groups[g]!.fold(0.0, (a, i) => a + optimizedFractions[i]);
  final top = share('Top'), heart = share('Middle'), base = share('Base');
  final total = top + heart + base <= 0 ? 1.0 : top + heart + base;

  Widget group(String label, String key, Color color, double value) => Padding(
        padding: const EdgeInsets.only(bottom: 18),
        child: Column(
          crossAxisAlignment: CrossAxisAlignment.start,
          children: [
            Row(
              children: [
                Expanded(
                  child: Text(label, style: TextStyle(color: color, fontSize: 15, fontWeight: FontWeight.w600)),
                ),
                Text('${(value / total * 100).toStringAsFixed(1)} %', style: figures(size: 14)),
              ],
            ),
            const SizedBox(height: 6),
            MeterBar(value: value / total, color: color),
            const SizedBox(height: 6),
            Text(
              groups[key]!.isEmpty ? 'Tidak ada bahan' : groups[key]!.map((i) => selectedList[i].name).join(', '),
              style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13.5, height: 1.4),
            ),
          ],
        ),
      );

  return Sheet(
    title: 'Klasifikasi note',
    note: 'Dikelompokkan dari tekanan uap. Persentase dihitung dari fraksi mol antar bahan wangi.',
    child: ResponsiveGrid(
      minChildWidth: 280,
      gap: 32,
      children: [
        Column(
          children: [
            group('Top', 'Top', AppTheme.roleTop, top),
            group('Heart', 'Middle', AppTheme.roleHeart, heart),
            group('Base', 'Base', AppTheme.roleBase, base),
          ],
        ),
        Center(
          child: LayoutBuilder(
            builder: (context, box) {
              final w = min(340.0, box.maxWidth);
              return CustomPaint(
                size: Size(w, w * 0.88),
                painter: TernaryPainter(top: top / total, middle: heart / total, base: base / total),
              );
            },
          ),
        ),
      ],
    ),
  );
}

Widget buildOctonaryDiagram(
  List<Compound> selectedList,
  List<double> optimizedFractions,
  List<double> ovValues,
  List<Compound> solvents,
  List<double> solventRatios,
  List<double> solventOVs,
) {
  final groups = groupNoteIndices(selectedList);
  final labels = <String>[];
  final rawOVs = <double>[];
  final colors = <Color>[];
  for (final (key, color) in [
    ('Top', AppTheme.roleTop),
    ('Middle', AppTheme.roleHeart),
    ('Base', AppTheme.roleBase),
  ]) {
    for (final i in groups[key]!) {
      labels.add(selectedList[i].name);
      rawOVs.add(ovValues[i]);
      colors.add(color);
    }
  }
  for (var i = 0; i < solvents.length; i++) {
    labels.add(solvents[i].name);
    rawOVs.add(solventOVs[i]);
    colors.add(AppTheme.solvent);
  }
  while (labels.length < 8) {
    labels.add('-');
    rawOVs.add(0);
    colors.add(AppTheme.borderLight);
  }

  final logOVs = [for (final v in rawOVs) log((v <= 0 || v.isNaN || v.isInfinite) ? 1e-10 : v)];
  final logMin = logOVs.reduce(min);
  final logRange = logOVs.reduce(max) - logMin;
  final normalized = [for (final lv in logOVs) logRange <= 0 ? 0.5 : 0.05 + 0.95 * (lv - logMin) / logRange];

  return Sheet(
    title: 'Diagram oktonari',
    note: 'Odour value tiap bahan pada skala log. Semakin jauh dari pusat, semakin tercium.',
    child: Column(
      children: [
        LayoutBuilder(
          builder: (context, box) {
            // Names do not fit around the chart on a phone: numbers there,
            // names and values in a list below.
            final numbered = box.maxWidth < 440;
            final width = min(numbered ? 300.0 : 520.0, box.maxWidth);
            return Column(
              children: [
                CustomPaint(
                  size: Size(width, min(440.0, width)),
                  painter: OctonaryPainter(
                    labels: numbered
                        ? [for (final (i, l) in labels.indexed) l == '-' ? l : '${i + 1}']
                        : labels,
                    values: normalized,
                    colors: colors,
                    rawValues: rawOVs,
                    showValues: !numbered,
                  ),
                ),
                if (numbered)
                  for (final (i, l) in labels.indexed)
                    if (l != '-')
                      Padding(
                        padding: const EdgeInsets.symmetric(vertical: 4),
                        child: Row(
                          children: [
                            SizedBox(
                              width: 28,
                              child: Text(
                                '${i + 1}',
                                style: TextStyle(color: colors[i], fontSize: 14, fontWeight: FontWeight.w700),
                              ),
                            ),
                            Expanded(
                              child: Text(l, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14)),
                            ),
                            Text(rawOVs[i].toStringAsExponential(2), style: figures(size: 14)),
                          ],
                        ),
                      ),
              ],
            );
          },
        ),
        const SizedBox(height: 12),
        const Wrap(
          alignment: WrapAlignment.center,
          spacing: 18,
          runSpacing: 8,
          children: [
            ColorKey(color: AppTheme.roleTop, label: 'Top'),
            ColorKey(color: AppTheme.roleHeart, label: 'Heart'),
            ColorKey(color: AppTheme.roleBase, label: 'Base'),
            ColorKey(color: AppTheme.solvent, label: 'Pelarut'),
          ],
        ),
      ],
    ),
  );
}

// ── Accord ────────────────────────────────────────────────

Widget buildAccordIntelligence(
  List<Compound> selectedList,
  List<double> optimizedFractions,
  List<double> activityCoefficients,
) {
  final r = analyzeAccords(
    compounds: selectedList,
    moleFractions: optimizedFractions,
    activityCoefficients: activityCoefficients,
  );
  final visible = r.scores.where((s) => s.role != AccordRole.absent).toList();
  final harmony = r.harmonyScore >= 0.80
      ? 'harmonis'
      : r.harmonyScore >= 0.60
          ? 'cukup seimbang'
          : 'kontras';

  Widget pairs(String label, List<String> items, Color color) => Padding(
        padding: const EdgeInsets.only(top: 14),
        child: Text.rich(
          TextSpan(
            children: [
              TextSpan(text: '$label: ', style: TextStyle(color: color, fontWeight: FontWeight.w600)),
              TextSpan(text: items.join(', ')),
            ],
          ),
          style: const TextStyle(color: AppTheme.textSecondary, fontSize: 14, height: 1.45),
        ),
      );

  return Sheet(
    title: 'Karakter accord',
    note: r.blendCharacter,
    child: Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        for (final s in visible)
          Padding(
            padding: const EdgeInsets.only(bottom: 10),
            child: Row(
              children: [
                SizedBox(
                  width: 124,
                  child: Text(s.accord.name, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14)),
                ),
                Expanded(child: MeterBar(value: s.score)),
                SizedBox(
                  width: 52,
                  child: Text(
                    '${(s.score * 100).toStringAsFixed(0)} %',
                    textAlign: TextAlign.right,
                    style: figures(size: 14),
                  ),
                ),
              ],
            ),
          ),
        const SizedBox(height: 4),
        Text(
          'Keharmonisan ${(r.harmonyScore * 100).toStringAsFixed(0)} %, $harmony.',
          style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, fontWeight: FontWeight.w600),
        ),
        if (r.synergies.isNotEmpty) pairs('Saling menguatkan', r.synergies, AppTheme.brand),
        if (r.conflicts.isNotEmpty) pairs('Berpotensi bentrok', r.conflicts, AppTheme.warn),
      ],
    ),
  );
}

Widget buildAccordEvolution(
  List<Compound> selectedList,
  List<double> optimizedFractions,
  List<Compound> solvents,
  List<double> solventFractions,
) {
  final timeline = computeAccordEvolution(
    compounds: selectedList,
    x0: optimizedFractions,
    solvents: solvents,
    solventX: solventFractions,
    timePoints: [0, 0.25, 0.5, 1, 2, 4, 8],
  );
  double scoreAt(TemporalAccordSnapshot snap, AccordProfile a) =>
      snap.accordResult.scores.where((s) => s.accord.name == a.name).firstOrNull?.score ?? 0;
  final rows = [
    for (final a in accordArchetypes)
      if (timeline.any((t) => scoreAt(t, a) > 0.1)) a,
  ];

  return Sheet(
    title: 'Perubahan accord',
    note: 'Skor accord dari semprotan pertama sampai 8 jam. Semakin gelap, semakin menonjol.',
    child: MinWidthScroll(
      minWidth: 460,
      child: Column(
        children: [
          Row(
            children: [
              const SizedBox(width: 128),
              for (final snap in timeline)
                Expanded(
                  child: Text(
                    snap.time < 1 ? '${(snap.time * 60).round()} mnt' : '${snap.time.round()} jam',
                    textAlign: TextAlign.center,
                    style: const TextStyle(color: AppTheme.textMuted, fontSize: 12.5),
                  ),
                ),
            ],
          ),
          const SizedBox(height: 6),
          for (final a in rows)
            Padding(
              padding: const EdgeInsets.only(bottom: 2),
              child: Row(
                children: [
                  SizedBox(
                    width: 128,
                    child: Text(a.name, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14)),
                  ),
                  for (final snap in timeline) Expanded(child: _HeatCell(scoreAt(snap, a))),
                ],
              ),
            ),
        ],
      ),
    ),
  );
}

class _HeatCell extends StatelessWidget {
  const _HeatCell(this.score);

  final double score;

  @override
  Widget build(BuildContext context) {
    final t = score.clamp(0.0, 1.0);
    return Container(
      height: 32,
      margin: const EdgeInsets.only(right: 2),
      alignment: Alignment.center,
      color: Color.lerp(const Color(0xFFF1F5F2), AppTheme.brand, t),
      child: Text(
        (score * 100).toStringAsFixed(0),
        style: figures(size: 13, color: t > 0.45 ? Colors.white : AppTheme.textPrimary),
      ),
    );
  }
}

// ── Climate ───────────────────────────────────────────────

Widget buildClimatePerformance(List<ClimatePerformanceReport> reports) {
  if (reports.isEmpty) return const SizedBox.shrink();
  String hours(double h) => h > 24
      ? '> 24 jam'
      : h >= 1
          ? '${h.toStringAsFixed(1)} jam'
          : '${(h * 60).toStringAsFixed(0)} mnt';
  const columns = [
    DataColumnSpec('Iklim'),
    DataColumnSpec('Ketahanan', width: 92),
    DataColumnSpec('Proyeksi', width: 84),
    DataColumnSpec('Drydown', width: 104, tooltip: 'Seberapa rata bahan-bahan masih tercium setelah 2 jam'),
  ];
  return Sheet(
    title: 'Performa menurut iklim',
    note: 'Perkiraan ketahanan dan pancaran aroma di lima kondisi udara.',
    child: MinWidthScroll(
      minWidth: DataSheet.minWidthOf(columns),
      child: DataSheet(
        columns: columns,
        rows: [
          for (final r in reports)
            DataSheetRow([
              Column(
                crossAxisAlignment: CrossAxisAlignment.start,
                children: [
                  Text(r.climate.name, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14)),
                  Text(
                    '${r.climate.ambientTempC.toStringAsFixed(0)} °C, kelembapan '
                    '${(r.climate.relativeHumidity * 100).toStringAsFixed(0)} %',
                    style: const TextStyle(color: AppTheme.textMuted, fontSize: 12.5),
                  ),
                  if (r.performanceSummary.isNotEmpty)
                    Text(
                      r.performanceSummary,
                      style: const TextStyle(color: AppTheme.textSecondary, fontSize: 12.5, height: 1.35),
                    ),
                ],
              ),
              Text(hours(r.projectedLongevityHours), style: figures(size: 14, weight: FontWeight.w500)),
              Text('${(r.projectionStrength * 100).toStringAsFixed(0)} %', style: figures(size: 14)),
              Text(
                r.drydownBalance < 1.0
                    ? 'Rata'
                    : r.drydownBalance < 2.0
                        ? 'Cukup rata'
                        : 'Tidak rata',
                style: TextStyle(
                  color: r.drydownBalance < 2.0 ? AppTheme.textPrimary : AppTheme.warn,
                  fontSize: 14,
                ),
              ),
            ]),
        ],
      ),
    ),
  );
}

// ── Strength of the whole blend ───────────────────────────

Widget buildPwRoiPanel(
  List<Compound> selectedList,
  List<double> optimizedFractions,
  List<PwNoteState> noteStates,
) {
  if (selectedList.isEmpty || noteStates.isEmpty) return const SizedBox.shrink();
  final m = computeMixtureRoiSummary(
    compounds: selectedList,
    moleFractions: optimizedFractions,
    noteStates: noteStates,
  );
  final sum = noteStates.fold(0.0, (a, b) => a + b.pwRoiWeight);
  final order = List.generate(noteStates.length, (i) => i)
    ..sort((a, b) => noteStates[b].pwRoiWeight.compareTo(noteStates[a].pwRoiWeight));
  final abc = (m.abcShare.entries.toList()..sort((a, b) => b.value.compareTo(a.value))).take(6);

  return Sheet(
    title: 'Kekuatan campuran',
    note: 'Perkiraan model dari tekanan uap, massa molar, dan ambang bau. RI 100 setara linalool; '
        'RI lebih kecil berarti lebih kuat.',
    child: Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Wrap(
          spacing: 40,
          runSpacing: 16,
          children: [
            _Fact('RI campuran', fmtRi(m.effectiveRI), m.impactLevel),
            _Fact('Ketahanan', _duration(m.effectiveOdourLife), 'rata-rata terbobot OV'),
            _Fact('Note dominan', m.dominantNote, 'pangsa OV terbesar'),
            if (abc.isNotEmpty && m.dominantAbc != '?')
              _Fact('Famili dominan', abcFamily(m.dominantAbc).name, 'profil ABC'),
          ],
        ),
        const SizedBox(height: 24),
        if (sum > 0) ...[
          _ShareBar(
            label: 'Dominasi tiap bahan',
            parts: [
              for (final i in order)
                (noteStates[i].compoundName, noteStates[i].pwRoiWeight / sum, AppTheme.series[i % AppTheme.series.length]),
            ],
          ),
          const SizedBox(height: 20),
        ],
        _ShareBar(
          label: 'Dominasi tiap note',
          parts: [
            for (final (n, c) in [
              ('Top', AppTheme.roleTop),
              ('Heart', AppTheme.roleHeart),
              ('Base', AppTheme.roleBase),
            ])
              (n, m.noteShare[n] ?? 0, c),
          ],
        ),
        if (abc.isNotEmpty) ...[
          const SizedBox(height: 20),
          _ShareBar(
            label: 'Dominasi famili utama',
            parts: [for (final e in abc) (abcFamily(e.key).name, e.value, abcFamily(e.key).color)],
          ),
        ],
      ],
    ),
  );
}

String _duration(double h) {
  if (h < 1) return '${(h * 60).toStringAsFixed(0)} menit';
  if (h < 24) return '${h.toStringAsFixed(1)} jam';
  if (h < 168) return '${(h / 24).toStringAsFixed(1)} hari';
  return '${(h / 168).toStringAsFixed(1)} minggu';
}

class _Fact extends StatelessWidget {
  const _Fact(this.label, this.value, this.note);

  final String label;
  final String value;
  final String note;

  @override
  Widget build(BuildContext context) {
    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Text(label, style: const TextStyle(color: AppTheme.textMuted, fontSize: 13)),
        Text(value, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 20, fontWeight: FontWeight.w600)),
        Text(note, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13)),
      ],
    );
  }
}

/// One bar split into shares, with the legend under it.
class _ShareBar extends StatelessWidget {
  const _ShareBar({required this.label, required this.parts});

  final String label;
  final List<(String, double, Color)> parts;

  @override
  Widget build(BuildContext context) {
    final shown = [for (final p in parts) if (p.$2 >= 0.005) p];
    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Text(label, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, fontWeight: FontWeight.w600)),
        const SizedBox(height: 8),
        SizedBox(
          height: 18,
          child: Row(
            children: [
              for (final (i, p) in shown.indexed) ...[
                if (i > 0) const SizedBox(width: 2),
                Expanded(flex: max(1, (p.$2 * 1000).round()), child: ColoredBox(color: p.$3, child: const SizedBox.expand())),
              ],
            ],
          ),
        ),
        const SizedBox(height: 8),
        Wrap(
          spacing: 16,
          runSpacing: 6,
          children: [
            for (final p in shown) ColorKey(color: p.$3, label: '${p.$1} ${(p.$2 * 100).toStringAsFixed(0)} %'),
          ],
        ),
      ],
    );
  }
}

// ── Mixture ROI Summary ───────────────────────────────────
class MixtureRoiSummary {
  final double totalPwRoi; // raw sum ROI seluruh senyawa
  final double effectiveRI; // RI efektif campuran (weighted harmonic mean)
  final double effectiveOdourLife; // OL efektif (OV-weighted mean, jam)
  final String dominantAbc; // ABC class dengan PW-ROI tertinggi
  final String impactLevel; // Sangat kuat … Sangat lemah
  final String dominantNote; // Top / Heart / Base
  final Map<String, double> abcShare; // kontribusi per ABC class (0–1)
  final Map<String, double> noteShare; // kontribusi per note tier (0–1)

  const MixtureRoiSummary({
    required this.totalPwRoi,
    required this.effectiveRI,
    required this.effectiveOdourLife,
    required this.dominantAbc,
    required this.impactLevel,
    required this.dominantNote,
    required this.abcShare,
    required this.noteShare,
  });
}

MixtureRoiSummary computeMixtureRoiSummary({
  required List<Compound> compounds,
  required List<double> moleFractions,
  required List<PwNoteState> noteStates,
}) {
  final int n = [
    compounds.length,
    moleFractions.length,
    noteStates.length,
  ].reduce((a, b) => a < b ? a : b);

  if (n == 0) {
    return MixtureRoiSummary(
      totalPwRoi: 0,
      effectiveRI: 100,
      effectiveOdourLife: 0,
      dominantAbc: '?',
      impactLevel: 'Belum diketahui',
      dominantNote: '-',
      abcShare: {},
      noteShare: {},
    );
  }

  // Total PW-ROI (raw sum, unnormalized)
  final List<double> rawRoi = pwRoiVector(
    compounds: compounds.sublist(0, n),
    moleFractions: moleFractions.sublist(0, n),
  );
  final double totalRoi = rawRoi.fold(0.0, (a, b) => a + b);

  // Effective RI — harmonic mean weighted by mole fraction
  // Rationale: harmonic mean tepat untuk "impact per unit" karena
  // material RI rendah (sangat kuat) harus mendominasi campuran
  double riWeightedSum = 0.0;
  double weightSum = 0.0;
  for (int i = 0; i < n; i++) {
    final double ri = noteStates[i].relativeImpact.clamp(1.0, 10000.0);
    final double w = moleFractions[i];
    riWeightedSum += w / ri; // harmonic: sum of w/RI
    weightSum += w;
  }
  final double effectiveRI =
      weightSum > 0 ? (weightSum / riWeightedSum).clamp(1.0, 10000.0) : 100.0;

  // Effective odour life — ROI-weighted arithmetic mean
  // Senyawa dengan ROI tinggi lebih menentukan "karakter" campuran
  double olWeightedSum = 0.0;
  double roiSum = rawRoi.fold(0.0, (a, b) => a + b);
  for (int i = 0; i < n; i++) {
    final double w = roiSum > 0 ? rawRoi[i] / roiSum : 1.0 / n;
    olWeightedSum += w * noteStates[i].odourLifeHours;
  }
  final double effectiveOL = olWeightedSum;

  // Dominant ABC class (by summed PW-ROI)
  final Map<String, double> abcSum = {};
  for (int i = 0; i < n; i++) {
    final String abc = noteStates[i].abcClass;
    abcSum[abc] = (abcSum[abc] ?? 0) + (roiSum > 0 ? rawRoi[i] / roiSum : 0);
  }
  final String dominantAbc =
      abcSum.entries
          .fold<MapEntry<String, double>>(
            MapEntry('?', 0),
            (best, e) => e.value > best.value ? e : best,
          )
          .key;

  // Note share (Top / Heart / Base)
  final Map<String, double> noteSum = {'Top': 0, 'Heart': 0, 'Base': 0};
  for (int i = 0; i < n; i++) {
    final String note = noteStates[i].classicNote;
    noteSum[note] =
        (noteSum[note] ?? 0) + (roiSum > 0 ? rawRoi[i] / roiSum : 0);
  }
  final String dominantNote =
      noteSum.entries
          .fold<MapEntry<String, double>>(
            MapEntry('-', 0),
            (best, e) => e.value > best.value ? e : best,
          )
          .key;

  // Impact level from effective RI
  String impactLevel;
  if (effectiveRI <= 10) {
    impactLevel = 'Sangat kuat';
  } else if (effectiveRI <= 50) {
    impactLevel = 'Kuat';
  } else if (effectiveRI <= 150) {
    impactLevel = 'Sedang';
  } else if (effectiveRI <= 500) {
    impactLevel = 'Lemah';
  } else {
    impactLevel = 'Sangat lemah';
  }

  return MixtureRoiSummary(
    totalPwRoi: totalRoi,
    effectiveRI: effectiveRI,
    effectiveOdourLife: effectiveOL,
    dominantAbc: dominantAbc,
    impactLevel: impactLevel,
    dominantNote: dominantNote,
    abcShare: abcSum,
    noteShare: noteSum,
  );
}
