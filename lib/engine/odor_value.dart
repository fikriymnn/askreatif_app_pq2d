// Odour values (OV) from modified Raoult's law.
//   OV_i = C_i / thr_i,  C_i = γ_i·x_i·psat_i·MW_i / (R·T)   [g/m³]
import 'dart:math';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/unifac.dart';

const double gasConstant = 8.314462618; // J/(mol·K)

double _validThreshold(double thr) =>
    (thr <= 0 || thr.isNaN || thr.isInfinite) ? 1.0 : thr;

/// OV for each fragrance component, given its activity coefficient.
List<double> odorValues(
  List<Compound> comps,
  List<double> x,
  List<double> gammas,
) {
  final List<double> partial = List.generate(comps.length, (i) {
    final double p = gammas[i] * x[i] * comps[i].psat;
    return (p.isNaN || p.isInfinite || p < 0) ? 1e-6 : p;
  });

  double pTotal = partial.fold(0.0, (a, b) => a + b);
  if (pTotal < 1e-10) pTotal = 1e-10;

  return List.generate(comps.length, (i) {
    final double yi = partial[i] / pTotal;
    final double ov =
        (yi * comps[i].mw * pTotal) /
        (gasConstant * unifacTemperature * _validThreshold(comps[i].thr));
    return (ov.isNaN || ov.isInfinite) ? 1.0 : ov;
  });
}

/// OV of a single solvent mixed with the fragrance components.
double solventOdorValue({
  required Compound solvent,
  required double fraction,
  required List<Compound> fragrances,
  required List<double> fragranceFractions,
}) {
  final List<Compound> all = [...fragrances, solvent];
  final List<double> fractions = [...fragranceFractions, fraction];
  final List<double> gammas = activityCoefficients(all, fractions);

  final List<double> partial = List.generate(all.length, (i) {
    final double p = gammas[i] * fractions[i] * all[i].psat;
    return (p.isNaN || p.isInfinite || p < 0) ? 1e-10 : p;
  });
  final double pTotal = max(partial.fold(0.0, (a, b) => a + b), 1e-10);

  final double yi = partial.last / pTotal;
  final double ov =
      (yi * solvent.mw * pTotal) /
      (gasConstant * unifacTemperature * _validThreshold(solvent.thr));
  return ov.isFinite ? ov : 0.0;
}

/// Replaces non-positive / non-finite OVs with a tiny positive value so
/// they can be log-transformed.
List<double> sanitizeOdorValues(List<double> ov) =>
    ov.map((v) => (v <= 0 || v.isNaN || v.isInfinite) ? 1e-30 : v).toList();

/// Largest |ln OV_i − mean(ln OV)|. 0 means perfectly balanced.
double ovBalance(List<double> ov) {
  if (ov.isEmpty) return 0.0;
  final List<double> logs = sanitizeOdorValues(ov).map(log).toList();
  final double mean = logs.reduce((a, b) => a + b) / logs.length;
  return logs.map((v) => (v - mean).abs()).reduce(max);
}
