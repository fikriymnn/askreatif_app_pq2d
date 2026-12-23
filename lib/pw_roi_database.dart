// ============================================================
// ASKREATIF Perfumery Engine
// Relative Odor Impact and odour life — derived from our own model
// ============================================================
//
// This file used to hold a table of PerfumersWorld Relative Impact and
// Odour Life values. That database may not be built into another product
// (PerfumersWorld licence, clause 11), so every value is now computed from
// the calculator's own data (Psat, molar mass, odour threshold, ABC profile).
// The type and function names are kept so the panels that use them did not
// have to change.
//
// RELATIVE ODOR IMPACT (ROI) — strength of a material, Linalool = 100
//   Intrinsic strength of a pure material in the headspace is its odour
//   value per unit mole fraction at γ = 1 (Mata et al., IECR 2005, eq. 7):
//       S = Psat · M / (R · T · Thr)
//   ROI = 100 · S_material / S_Linalool  → higher ROI = stronger material,
//   the same direction as in the journal (Chemica Isola 5(1), 2025).
//
// ODOUR LIFE — hours a pure film keeps evaporating
//   Same evaporation constant as the backend dry-down (pure ethanol gone in
//   ≈ 10 min):  t = 600 s · 7870 Pa / Psat. A screening estimate, capped at
//   2000 h; it ignores the threshold and any interaction with skin or paper.
//
// ABC class / label — main family of the ABC profile (abc_profiles.dart).
// ─────────────────────────────────────────────────────────────

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/evaporation.dart' show filmPaHours;

class PwRoiEntry {
  final String name;

  /// Relative Odor Impact, Linalool = 100 (higher = stronger); 0 without data.
  final double relativeOdorImpact;

  /// Estimated odour life of a pure film (hours).
  final double odourLifeHours;

  /// Main ABC family letter, or '?' without a profile.
  final String abcClass;

  /// "C-Citrus — segar, asam, kulit jeruk".
  final String abcLabel;

  /// Where the numbers come from; always 'MODEL' now.
  final String source;

  const PwRoiEntry({
    required this.name,
    required this.relativeOdorImpact,
    required this.odourLifeHours,
    required this.abcClass,
    required this.abcLabel,
    this.source = 'MODEL',
  });
}

/// Linalool, used when the catalogue has no Linalool (values as in compound.dart).
const double _linaloolPsat = 21.3, _linaloolMw = 154.25, _linaloolThr = 1.26e-5;

const double maxModelOdourLifeHours = 2000;

/// Psat · M / Thr (the R·T factor cancels in every ratio).
double intrinsicStrength(Compound c) =>
    (c.psat > 0 && c.thr > 0 && c.mw > 0) ? c.psat * c.mw / c.thr : 0;

double _linaloolStrength() {
  for (final c in compounds) {
    if (c.name.toLowerCase() == 'linalool') {
      final s = intrinsicStrength(c);
      if (s > 0) return s;
    }
  }
  return _linaloolPsat * _linaloolMw / _linaloolThr;
}

/// Model odour life of a pure film, hours.
double modelOdourLifeHours(double psatPa) =>
    psatPa <= 0 ? maxModelOdourLifeHours : (filmPaHours / psatPa).clamp(0.05, maxModelOdourLifeHours).toDouble();

// ── Lookup helpers ─────────────────────────────────────────

/// Entry for a compound of the current catalogue (null if unknown).
PwRoiEntry? pwRoiFor(String name) {
  Compound? c;
  for (final x in compounds) {
    if (x.name.toLowerCase() == name.toLowerCase()) {
      c = x;
      break;
    }
  }
  if (c == null) return null;
  final s = intrinsicStrength(c);
  final family = mainAbcFamily(c.name);
  final info = family == null ? null : abcFamily(family);
  return PwRoiEntry(
    name: c.name,
    relativeOdorImpact: 100 * s / _linaloolStrength(),
    odourLifeHours: modelOdourLifeHours(c.psat),
    abcClass: family ?? '?',
    abcLabel: info == null ? c.name : '${info.code}-${info.name} — ${info.description}',
  );
}

/// Relative Odor Impact; 100.0 (Linalool) if the compound is unknown.
double relativeOdorImpactOf(String name) => pwRoiFor(name)?.relativeOdorImpact ?? 100.0;

/// Odour life in hours; 12.0 if the compound is unknown.
double odourLifeOf(String name) => pwRoiFor(name)?.odourLifeHours ?? 12.0;

/// Main ABC family letter (A–Z), '?' if unknown.
String abcClassOf(String name) => pwRoiFor(name)?.abcClass ?? '?';

// ── Share of the smell in a mixture ─────────────────────────────────────
//
// Ideal odour value up to a constant: x · Psat · M / Thr (γ = 1).
// Normalised over the mixture it is each material's share of the smell.
// (The old version divided by M and by the PerfumersWorld Relative Impact.)

double pwCorrectedRoi({
  required String name,
  required double moleFraction,
  required double psat,
  required double mw,
  required double threshold,
}) {
  if (mw <= 0 || threshold <= 0) return 0.0;
  final double roi = moleFraction * psat * mw / threshold;
  return roi.isNaN || roi.isInfinite ? 0.0 : roi;
}
