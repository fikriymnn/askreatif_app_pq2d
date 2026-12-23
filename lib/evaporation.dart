/// Dry-down of the calculator: how the odour changes as the perfume dries.
///
/// The same model as `backend/app/engine/drydown.py`. Keep them in step;
/// `test/evaporation_test.dart` compares both. Every material leaves the film
/// at a Raoult-law rate and is also absorbed by the skin:
///
///     dn_i/dt = −k · γ_i · x_i · Psat_i − a_i · n_i
///
/// Checked against the release from skin measured by Vuilleumier et al.
/// (Int. J. Cosmet. Sci. 1995, 17, 61). A screening estimate: skin, dose and
/// air flow change the times.
library;

import 'dart:math';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/unifac.dart';

const double _gasConstant = 8.314462618; // J/(mol·K)

/// Pa · h: a film of pure ethanol (7870 Pa) is gone in about 10 minutes.
const double filmPaHours = 7870 * 600 / 3600;

/// Below this molar mass (g/mol) the absorption fit has no data (solvents).
const double _absorptionMinMw = 100;

/// First-order absorption into skin, 1/h: 1.32 · (M/100)^−2.7 — Kasting &
/// Saiyasombati, Int. J. Cosmet. Sci. 2001, 23, 49, Table II.
double skinAbsorptionRate(double mw) => mw < _absorptionMinMw ? 0 : 1.32 * pow(mw / 100, -2.7).toDouble();

/// First-order evaporation rate (1/h) at γ = 1 of a material in a dried film
/// that holds [filmMoles] mol per mol of the perfume applied, i.e. the
/// fragrance mole fraction once the solvent has gone.
double evaporationConstant(Compound c, {double filmMoles = 1}) =>
    c.psat <= 0 ? 0 : c.psat / (filmPaHours * max(filmMoles, 1e-3));

/// Mole fractions left in the film at each of [times] (hours, ascending).
/// [x0] covers all of [compounds], solvents included.
List<List<double>> dryDown({
  required List<Compound> compounds,
  required List<double> x0,
  required List<double> times,
  int maxSteps = 20000,
}) {
  var n = [for (final v in x0) max(v, 0.0)];
  final absorbed = [for (final c in compounds) skinAbsorptionRate(c.mw)];
  var t = 0.0;
  var steps = 0;
  final out = <List<double>>[];
  for (final target in times) {
    while (t < target && steps < maxSteps) {
      final total = n.fold(0.0, (a, b) => a + b);
      if (total <= 1e-12) {
        t = target;
        break;
      }
      final x = [for (final v in n) v / total];
      final g = activityCoefficients(compounds, x);
      final rate = [
        for (var i = 0; i < n.length; i++) g[i] * compounds[i].psat / filmPaHours / total + absorbed[i],
      ];
      var flux = 0.0;
      for (var i = 0; i < n.length; i++) {
        flux += rate[i] * x[i];
      }
      var dt = target - t;
      if (flux > 0) dt = min(dt, 0.15 / flux);
      dt = max(dt, 1e-3 / 3600);
      n = [for (var i = 0; i < n.length; i++) n[i] * exp(-rate[i] * dt)];
      t += dt;
      steps++;
    }
    final total = n.fold(0.0, (a, b) => a + b);
    out.add(total > 1e-12 ? [for (final v in n) v / total] : List.filled(n.length, 0.0));
  }
  return out;
}

/// Hours shown in the charts: fine steps for the first 2 h, then up to 24 h.
List<double> defaultTimePoints() => [
      for (var i = 0; i <= 20; i++) i / 10,
      for (var i = 5; i <= 12; i++) i / 2,
      for (var h = 7; h <= 24; h++) h.toDouble(),
    ];

/// Concentration above the film, mg/m³: γ·x·Psat·M / (R·T).
List<double> headspaceConcentration({
  required List<Compound> compounds,
  required List<double> xt,
  required List<double> gammas,
}) =>
    [
      for (var i = 0; i < compounds.length; i++)
        _finite(1000 * gammas[i] * xt[i] * compounds[i].psat * compounds[i].mw / (_gasConstant * unifacTemperature)),
    ];

double _finite(double v) => v.isFinite && v > 0 ? v : 0.0;

/// The fragrance materials (solvents left out) at one moment of the dry-down.
class EvaporationPoint {
  EvaporationPoint({
    required this.time,
    required this.moleFractions,
    required this.headspaceConc,
    required this.odorValues,
  });

  final double time; // hours
  final List<double> moleFractions; // of the whole film
  final List<double> headspaceConc; // mg/m³
  final List<double> odorValues; // same scale as the solver's OV
}

/// Dry-down of [fragrances] in [solvents]; the mole fractions [fragranceX] and
/// [solventX] are those of the finished perfume and add up to 1.
List<EvaporationPoint> computeEvaporationTrajectory({
  required List<Compound> fragrances,
  required List<double> fragranceX,
  required List<Compound> solvents,
  required List<double> solventX,
  List<double>? timePoints,
}) {
  final times = timePoints ?? defaultTimePoints();
  final all = [...fragrances, ...solvents];
  final n = fragrances.length;
  final films = dryDown(compounds: all, x0: [...fragranceX, ...solventX], times: times);
  return [
    for (var k = 0; k < times.length; k++)
      () {
        final x = films[k];
        final gone = x.every((v) => v == 0);
        final g = gone ? List.filled(all.length, 1.0) : activityCoefficients(all, x);
        final conc = headspaceConcentration(compounds: fragrances, xt: x.sublist(0, n), gammas: g.sublist(0, n));
        return EvaporationPoint(
          time: times[k],
          moleFractions: x.sublist(0, n),
          headspaceConc: conc,
          // Thresholds are in g/m³, the concentration in mg/m³.
          odorValues: [
            for (var i = 0; i < n; i++) conc[i] / (1000 * (fragrances[i].thr > 0 ? fragrances[i].thr : 1.0)),
          ],
        );
      }(),
  ];
}
