// ============================================================
// ASKREATIF Perfumery Engine
// ROI model + Compound Profile Widget
// ============================================================
// Relative Odor Impact (ROI) and Odour Life come from our own model
// (pw_roi_database.dart): Psat, molar mass, odour threshold.
// ============================================================

import 'package:askreatif_app/responsive.dart';
import 'package:askreatif_app/sheet.dart';
import 'package:material_ui/material_ui.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/note_role.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/consultant/format.dart' show fmtNum;
import 'pw_roi_database.dart';

// ════════════════════════════════════════════════════════════
// ENHANCED ROI CALCULATION (PW-calibrated)
// ════════════════════════════════════════════════════════════

/// ROI vector for all compounds in a mixture: ideal odour value
/// x · Psat · M / Thr (γ = 1), up to a constant.
List<double> pwRoiVector({
  required List<Compound> compounds,
  required List<double> moleFractions,
}) {
  // Guard: use the shorter length to prevent RangeError
  final int n =
      compounds.length < moleFractions.length
          ? compounds.length
          : moleFractions.length;

  return [
    for (int i = 0; i < n; i++)
      pwCorrectedRoi(
        name: compounds[i].name,
        moleFraction: moleFractions[i],
        psat: compounds[i].psat,
        mw: compounds[i].mw,
        threshold: compounds[i].thr,
      ),
  ];
}

/// Normalised PW-ROI (sums to 1.0) — perceptual dominance share.
List<double> normalisedPwRoi({
  required List<Compound> compounds,
  required List<double> moleFractions,
}) {
  if (compounds.isEmpty || moleFractions.isEmpty) {
    return List.filled(compounds.length, 0.0);
  }

  final int n =
      compounds.length < moleFractions.length
          ? compounds.length
          : moleFractions.length;

  final List<Compound> safeComps = compounds.sublist(0, n);
  final List<double> safeFracs = moleFractions.sublist(0, n);

  final List<double> roi = pwRoiVector(
    compounds: safeComps,
    moleFractions: safeFracs,
  );
  final double total = roi.fold(0.0, (a, b) => a + b);
  if (total <= 0) return List.filled(n, 0.0);
  return roi.map((v) => v / total).toList();
}

// ════════════════════════════════════════════════════════════
// DYNAMIC NOTE CLASSIFICATION — PW-calibrated
// ════════════════════════════════════════════════════════════

class PwNoteState {
  final String compoundName;
  final String abcClass; // main ABC family (abc_profiles.dart)
  final String abcLabel; // Full ABC description
  final double relativeOdorImpact; // model ROI, Linalool = 100
  final double odourLifeHours; // model odour life (pure film)
  final double pwRoiWeight; // 0–1 normalised PW-ROI
  final String classicNote; // Top / Heart / Base
  final String perceptualRole; // Dominant / Supporting / Trace
  final String colorHex;

  const PwNoteState({
    required this.compoundName,
    required this.abcClass,
    required this.abcLabel,
    required this.relativeOdorImpact,
    required this.odourLifeHours,
    required this.pwRoiWeight,
    required this.classicNote,
    required this.perceptualRole,
    required this.colorHex,
  });

  String get fullLabel => '$classicNote · $perceptualRole  [$abcClass]';
}

List<PwNoteState> classifyWithPwData({
  required List<Compound> compounds,
  required List<double> moleFractions,
  double t = 0.0,
}) {
  // Clamp to shorter list
  final int n =
      compounds.length < moleFractions.length
          ? compounds.length
          : moleFractions.length;

  final List<Compound> safeComps = compounds.sublist(0, n);
  final List<double> safeFracs = moleFractions.sublist(0, n);

  final List<double> nRoi = normalisedPwRoi(
    compounds: safeComps,
    moleFractions: safeFracs,
  );

  return [
    for (int i = 0; i < n; i++)
      _buildPwNoteState(c: safeComps[i], normRoi: nRoi[i], t: t),
  ];
}

PwNoteState _buildPwNoteState({
  required Compound c,
  required double normRoi,
  required double t,
}) {
  final PwRoiEntry? entry = pwRoiFor(c.name);
  final double roi = entry?.relativeOdorImpact ?? 100.0;
  final double ol = entry?.odourLifeHours ?? 12.0;
  final String abc = entry?.abcClass ?? '?';
  final String abcLbl = entry?.abcLabel ?? c.name;

  // Classic note — shared Psat thresholds (lib/note_role.dart), the same as
  // the solver and the backend, so every panel agrees on the role.
  final String classic = switch (psatRole(c.psat)) {
    PsatRole.top => 'Top',
    PsatRole.heart => 'Heart',
    PsatRole.base => 'Base',
  };

  // Perceptual role by PW-ROI dominance
  String role;
  if (normRoi >= 0.25) {
    role = 'Dominant';
  } else if (normRoi >= 0.08) {
    role = 'Supporting';
  } else if (normRoi >= 0.01) {
    role = 'Accent';
  } else {
    role = 'Subliminal';
  }

  // Colour by classic note
  String hex;
  switch (classic) {
    case 'Top':
      hex = '#4B7519';
      break;
    case 'Heart':
      hex = '#A23A60';
      break;
    default:
      hex = '#6B4A33';
      break;
  }

  return PwNoteState(
    compoundName: c.name,
    abcClass: abc,
    abcLabel: abcLbl,
    relativeOdorImpact: roi,
    odourLifeHours: ol,
    pwRoiWeight: normRoi,
    classicNote: classic,
    perceptualRole: role,
    colorHex: hex,
  );
}

/// ROI ranges over many orders of magnitude (0.0001 … 1 million), so three
/// figures are shown: "1.370.000", "374", "4,4", "< 0,01".
String fmtRoi(double roi) {
  if (roi.isInfinite || roi.isNaN || roi <= 0) return '-';
  if (roi < 0.01) return '< 0,01';
  if (roi < 1) return roi.toStringAsPrecision(2).replaceFirst('.', ',');
  if (roi < 10) return fmtNum(roi, digits: 1);
  return fmtNum(double.parse(roi.toStringAsPrecision(3)), digits: 0);
}

/// Strength in words. Linalool (100) is "Sedang".
String impactLabel(double roi) {
  if (roi.isNaN || roi <= 0) return 'Belum ada data';
  if (roi >= 1000) return 'Sangat kuat';
  if (roi >= 200) return 'Kuat';
  if (roi >= 200 / 3) return 'Sedang';
  if (roi >= 20) return 'Lemah';
  return 'Sangat lemah';
}

/// Strength (ROI), odour life and dominance of every material, strongest
/// contribution first.
class BlendProfilePanel extends StatelessWidget {
  final List<Compound> compounds;
  final List<double> moleFractions;

  const BlendProfilePanel({super.key, required this.compounds, required this.moleFractions});

  static String _life(double h) {
    if (h < 1) return '${(h * 60).toStringAsFixed(0)} mnt';
    if (h < 24) return '${h.toStringAsFixed(0)} jam';
    if (h < 168) return '${(h / 24).toStringAsFixed(0)} hari';
    return '${(h / 168).toStringAsFixed(0)} minggu';
  }

  /// Note by how long the pure film lasts (not by vapour pressure).
  static (String, Color) _noteByLife(double h) {
    if (h <= 8) return ('Top', AppTheme.roleTop);
    if (h <= 48) return ('Heart', AppTheme.roleHeart);
    return ('Base', AppTheme.roleBase);
  }

  @override
  Widget build(BuildContext context) {
    final nRoi = normalisedPwRoi(compounds: compounds, moleFractions: moleFractions);
    final order = List.generate(nRoi.length, (i) => i)..sort((a, b) => nRoi[b].compareTo(nRoi[a]));
    const columns = [
      DataColumnSpec('Bahan'),
      DataColumnSpec('Dominasi', width: 84, tooltip: 'Pangsa odour value dalam campuran'),
      DataColumnSpec('ROI', width: 88, tooltip: 'Relative Odor Impact, linalool = 100; makin besar makin kuat'),
      DataColumnSpec('Kekuatan', width: 104),
      DataColumnSpec('Lama tercium', width: 100, tooltip: 'Perkiraan lama menguap film murni'),
    ];
    return Sheet(
      title: 'Kekuatan dan ketahanan bahan',
      note: 'ROI (Relative Odor Impact) adalah kekuatan bau dibanding linalool = 100; makin besar makin kuat. '
          'Note di tabel ini dilihat dari lama tercium, jadi bisa berbeda dari kelompok menurut tekanan uap.',
      child: MinWidthScroll(
        minWidth: DataSheet.minWidthOf(columns),
        child: DataSheet(
          columns: columns,
          rows: [for (final i in order) _row(compounds[i], nRoi[i])],
        ),
      ),
    );
  }

  DataSheetRow _row(Compound c, double dominance) {
    final entry = pwRoiFor(c.name);
    final roi = entry?.relativeOdorImpact ?? 100.0;
    final life = entry?.odourLifeHours ?? 12.0;
    final (note, color) = _noteByLife(life);
    return DataSheetRow([
      MaterialName(name: c.name, sub: note, subColor: color),
      Text('${(dominance * 100).toStringAsFixed(1)} %', style: figures(size: 14, weight: FontWeight.w500)),
      Text(fmtRoi(roi), style: figures(size: 14)),
      Text(impactLabel(roi), style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14)),
      Text(_life(life), style: figures(size: 14)),
    ]);
  }
}
