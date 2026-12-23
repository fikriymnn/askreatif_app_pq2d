// Iterative solver that finds fragrance mole fractions whose odour values
// match their targets (OV_i ∝ w_i). Same algorithm as the backend solver v2,
// checked by test/solver_parity_test.dart.
//
// Pure Dart, so it can run off the UI thread via `compute(solveOvBalance, …)`.
import 'dart:math';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:askreatif_app/engine/unifac.dart';

/// Lower bound for every fragrance mole fraction.
const double minFraction = 0.01;

class OvSolverInput {
  final List<Compound> fragrances;
  final List<Compound> solvents;

  /// Share of each solvent inside the solvent part (sums to 1).
  final List<double> solventRatios;

  /// Total mole fraction taken by solvents (0–1).
  final double totalSolventFraction;

  final int maxIterations;

  /// Stop when the weighted balance drops below this value.
  final double tolerance;

  /// Target OV ratio per fragrance (OV_i ∝ w_i); null = equal odour values.
  final List<double>? weights;

  const OvSolverInput({
    required this.fragrances,
    required this.solvents,
    required this.solventRatios,
    required this.totalSolventFraction,
    this.maxIterations = 800,
    this.tolerance = 0.05,
    this.weights,
  });

  List<double> get solventFractions =>
      solventRatios.map((r) => r * totalSolventFraction).toList();
}

class OvSolverResult {
  /// Optimised fragrance mole fractions (sum = 1 − totalSolventFraction).
  final List<double> fractions;

  /// [ovBalance] of [fractions]; lower is better.
  final double score;

  final int iterations;
  final bool converged;

  const OvSolverResult({
    required this.fractions,
    required this.score,
    required this.iterations,
    required this.converged,
  });
}

/// Rescales [x] so it sums to [targetSum] with every value ≥ [minFraction].
///
/// Values that would drop below the bound after rescaling are pinned to
/// [minFraction] and the rest is rescaled again, until no value violates the
/// bound.
List<double> renormalizeFractions(List<double> x, double targetSum) {
  final int n = x.length;
  if (n == 0) return [];
  if (targetSum <= minFraction * n) return List.filled(n, targetSum / n);

  final List<double> result = [
    for (final v in x) (v.isFinite && v > minFraction) ? v : minFraction,
  ];
  final List<bool> pinned = [for (final v in result) v <= minFraction];

  while (true) {
    final int pinnedCount = pinned.where((p) => p).length;
    if (pinnedCount == n) return List.filled(n, targetSum / n);

    final double remain = targetSum - pinnedCount * minFraction;
    double freeSum = 0;
    for (int i = 0; i < n; i++) {
      if (!pinned[i]) freeSum += result[i];
    }

    bool changed = false;
    for (int i = 0; i < n; i++) {
      if (pinned[i]) continue;
      result[i] = result[i] / freeSum * remain;
      if (result[i] < minFraction) {
        pinned[i] = true;
        changed = true;
      }
    }
    if (!changed) break;
  }

  for (int i = 0; i < n; i++) {
    if (pinned[i]) result[i] = minFraction;
  }
  return result;
}

// ── Solver v2: same algorithm as backend/app/engine/solver.py ─────────────
//
// Target OV_i ∝ w_i (role weights, default top 2 : heart 1 : base 1). Floor per
// material = min(0.01, 2 % of the concentrate); ceiling = 50 % of the
// concentrate. A material stuck at the ceiling and still below the target is
// left out of the mean it is steered towards. With every weight 1 and a
// non-dilute solvent fraction this is the classic equal-OV (PTP) solver.

/// Floor share of the concentrate, and ceiling share (backend parity).
const double minShareOfConcentrate = 0.02;
const double maxShareOfConcentrate = 0.5;

/// Role thresholds on Psat (Pa) and default role weights, as in the backend.
const double topMinPsatPa = 1.0;
const double heartMinPsatPa = 0.01;
const Map<String, double> defaultRoleWeights = {'top': 2.0, 'heart': 1.0, 'base': 1.0};

String roleForPsat(double psatPa) =>
    psatPa > topMinPsatPa ? 'top' : (psatPa > heartMinPsatPa ? 'heart' : 'base');

/// Role weights per fragrance from Psat (or [roleOverrides] by name).
List<double> defaultWeightsFor(List<Compound> fragrances, {Map<String, String> roleOverrides = const {}}) => [
      for (final c in fragrances) defaultRoleWeights[roleOverrides[c.name] ?? roleForPsat(c.psat)]!,
    ];

double minFractionFor(double fragrant) => min(minFraction, minShareOfConcentrate * fragrant);

/// Rescales to sum [target] with every value in [lo, hi]; out-of-range values
/// are pinned and the rest rescaled. Upper pins are decided before lower ones.
List<double> renormalizeBounded(List<double> x, double target, double lo, double hi) {
  final int n = x.length;
  if (n == 0) return [];
  if (target <= lo * n || target >= hi * n) return List.filled(n, target / n);
  final out = [for (final v in x) (v.isFinite && v > 0) ? v : lo];
  final pin = List<double?>.filled(n, null);
  for (var pass = 0; pass < 2 * n + 1; pass++) {
    final free = [for (var i = 0; i < n; i++) if (pin[i] == null) i];
    if (free.isEmpty) break;
    final remain = target - pin.whereType<double>().fold<double>(0, (a, b) => a + b);
    final total = free.fold<double>(0, (a, i) => a + out[i]);
    for (final i in free) {
      out[i] = out[i] / total * remain;
    }
    final over = [for (final i in free) if (out[i] > hi) i];
    final under = over.isNotEmpty ? <int>[] : [for (final i in free) if (out[i] < lo) i];
    if (over.isEmpty && under.isEmpty) break;
    for (final i in over) {
      pin[i] = hi;
    }
    for (final i in under) {
      pin[i] = lo;
    }
  }
  return [for (var i = 0; i < n; i++) pin[i] ?? out[i]];
}

/// The level the materials are steered towards, and those that can reach it.
(double, List<int>) _targetLevel(List<double> logOv, List<double> x, double ceiling) {
  var active = [for (var i = 0; i < logOv.length; i++) i];
  while (true) {
    final m = active.fold<double>(0, (a, i) => a + logOv[i]) / active.length;
    final stuck = [for (final i in active) if (x[i] >= ceiling * (1 - 1e-9) && logOv[i] < m) i];
    if (stuck.isEmpty || stuck.length == active.length) return (m, active);
    active = [for (final i in active) if (!stuck.contains(i)) i];
  }
}

OvSolverResult solveOvBalance(OvSolverInput input) {
  final List<Compound> fragrances = input.fragrances;
  final int n = fragrances.length;
  final List<double> w = input.weights ?? List.filled(n, 1.0);
  if (w.length != n || w.any((v) => !(v > 0))) {
    throw ArgumentError('weights must be positive, one per fragrance');
  }
  final logW = [for (final v in w) log(v)];
  final double fragrant = 1.0 - input.totalSolventFraction;
  final List<Compound> allComps = [...fragrances, ...input.solvents];
  final List<double> solventFractions = input.solventFractions;

  // Initial guess ∝ w · thr / psat.
  final logs = [
    for (var i = 0; i < n; i++)
      log(max(fragrances[i].psat / (fragrances[i].thr > 0 ? fragrances[i].thr : 1.0), 1e-10)) - logW[i],
  ];
  final mean = logs.reduce((a, b) => a + b) / n;
  var x = [for (final l in logs) exp((-(l - mean)).clamp(-10.0, 10.0))];
  final s0 = x.reduce((a, b) => a + b);
  final floor = minFractionFor(fragrant);
  final ceiling = max(maxShareOfConcentrate * fragrant, fragrant / n);
  x = renormalizeBounded([for (final v in x) v / s0 * fragrant], fragrant, floor, ceiling);

  List<double> bestX = List.of(x);
  double bestScore = double.infinity, bestReachable = double.infinity;
  double score = double.infinity, reachable = double.infinity;
  List<double> last = bestX;
  int iter = 0;
  for (; iter < input.maxIterations; iter++) {
    final gammas = activityCoefficients(allComps, [...x, ...solventFractions]);
    final ov = odorValues(fragrances, x, gammas.sublist(0, n));
    final logOv = [for (var i = 0; i < n; i++) log(max(ov[i], 1e-30)) - logW[i]];
    final (m, active) = _targetLevel(logOv, x, ceiling);
    score = logOv.map((v) => (v - m).abs()).reduce(max);
    reachable = active.map((i) => (logOv[i] - m).abs()).reduce(max);
    last = x;
    if (score < bestScore) {
      bestScore = score;
      bestX = x;
      bestReachable = reachable;
    }
    if (score < input.tolerance) break;
    final alpha = score > 5.0 ? 0.7 : (score > 2.0 ? 0.5 : 0.4);
    x = renormalizeBounded([
      for (var i = 0; i < n; i++) x[i] * exp((-alpha * (logOv[i] - m)).clamp(-3.0, 3.0)),
    ], fragrant, floor, ceiling);
  }
  // With a material stuck at the ceiling the score mostly measures that one, so
  // its minimum can be an early step where the others are still unbalanced.
  if (bestScore >= input.tolerance && reachable < bestReachable) {
    bestScore = score;
    bestX = last;
  }
  return OvSolverResult(fractions: bestX, score: bestScore, iterations: iter, converged: bestScore < input.tolerance);
}

/// Solvent mole fraction giving [concentrationPct] fragrance by mass, for a
/// fixed relative fragrance composition (backend `_solvent_fraction_for`).
double solventFractionFor(
  double concentrationPct,
  List<double> fragX,
  List<Compound> fragrances,
  List<double> solventRatios,
  List<Compound> solvents,
) {
  final s = fragX.fold<double>(0, (a, b) => a + b);
  final sum = s > 0 ? s : 1.0;
  var mf = 0.0;
  for (var i = 0; i < fragrances.length; i++) {
    mf += fragX[i] / sum * fragrances[i].mw;
  }
  var ms = 0.0;
  for (var i = 0; i < solvents.length; i++) {
    ms += solventRatios[i] * solvents[i].mw;
  }
  final w = concentrationPct / 100;
  return (1 - w) * mf / (w * ms + (1 - w) * mf);
}

/// Mass % of the fragrance materials for mole fractions [x] and solvent fraction [s].
double concentrationPctOf(List<double> x, double s, List<Compound> fragrances, List<double> solventRatios, List<Compound> solvents) {
  var frag = 0.0, solv = 0.0;
  for (var i = 0; i < fragrances.length; i++) {
    frag += x[i] * fragrances[i].mw;
  }
  for (var i = 0; i < solvents.length; i++) {
    solv += solventRatios[i] * s * solvents[i].mw;
  }
  return 100 * frag / (frag + solv);
}

class ConcentrationSolveInput {
  const ConcentrationSolveInput({
    required this.fragrances,
    required this.solvents,
    required this.solventRatios,
    required this.concentrationPct,
    this.weights,
  });
  final List<Compound> fragrances;
  final List<Compound> solvents;
  final List<double> solventRatios;
  final double concentrationPct;
  final List<double>? weights;
}

class ConcentrationSolveResult {
  const ConcentrationSolveResult(this.result, this.totalSolventFraction, this.concentrationPct);
  final OvSolverResult result;
  final double totalSolventFraction;
  final double concentrationPct;
}

/// Solve at a product concentration (mass %): fixed-point first, then secant
/// steps on the solvent fraction, as the backend does (8 steps, 0.05 % tolerance).
ConcentrationSolveResult solveAtConcentration(ConcentrationSolveInput input) {
  final n = input.fragrances.length;
  OvSolverResult solve(double s) => solveOvBalance(OvSolverInput(
        fragrances: input.fragrances,
        solvents: input.solvents,
        solventRatios: input.solventRatios,
        totalSolventFraction: s,
        weights: input.weights,
      ));
  double conc(OvSolverResult r, double s) =>
      concentrationPctOf(r.fractions, s, input.fragrances, input.solventRatios, input.solvents);

  final target = input.concentrationPct;
  var s = solventFractionFor(target, List.filled(n, 1.0), input.fragrances, input.solventRatios, input.solvents);
  var result = solve(s);
  (double, double)? prev;
  for (var k = 0; k < 8; k++) {
    final err = conc(result, s) - target;
    if (err.abs() < 0.05) break;
    double sNew;
    if (prev == null || prev.$2 == err) {
      sNew = solventFractionFor(target, result.fractions, input.fragrances, input.solventRatios, input.solvents);
    } else {
      sNew = s - err * (s - prev.$1) / (err - prev.$2);
    }
    prev = (s, err);
    s = sNew.clamp(0.01, 0.99).toDouble();
    result = solve(s);
  }
  return ConcentrationSolveResult(result, s, conc(result, s));
}

/// Converts mole fractions of fragrances + solvents to grams for a batch.
List<Map<String, dynamic>> gramComposition({
  required List<Compound> fragranceComps,
  required List<double> fragranceFractions,
  required List<Compound> solventComps,
  required List<double> solventRatios,
  required double totalSolventFraction,
  required double batchGram,
}) {
  final List<Compound> allComps = [...fragranceComps, ...solventComps];
  final List<double> allFractions = [
    ...fragranceFractions,
    ...solventRatios.map((r) => r * totalSolventFraction),
  ];
  if (allComps.isEmpty) return [];

  final List<double> weighted = [
    for (int i = 0; i < allComps.length; i++) allFractions[i] * allComps[i].mw,
  ];
  double total = weighted.reduce((a, b) => a + b);
  if (total <= 0) total = 1.0;

  return [
    for (int i = 0; i < allComps.length; i++)
      {
        'name': allComps[i].name,
        'moleFraction': allFractions[i],
        'MW': allComps[i].mw,
        'massFraction': weighted[i] / total,
        'massGram': weighted[i] / total * batchGram,
        'isSolvent': solventComps.contains(allComps[i]),
      },
  ];
}
