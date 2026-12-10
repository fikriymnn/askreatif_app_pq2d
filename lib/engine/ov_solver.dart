// Iterative solver that finds fragrance mole fractions whose odour values
// are as balanced as possible (all ln OV close to their mean).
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

  /// Stop when [ovBalance] drops below this value.
  final double tolerance;

  const OvSolverInput({
    required this.fragrances,
    required this.solvents,
    required this.solventRatios,
    required this.totalSolventFraction,
    this.maxIterations = 800,
    this.tolerance = 0.05,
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

OvSolverResult solveOvBalance(OvSolverInput input) {
  final List<Compound> fragrances = input.fragrances;
  final int n = fragrances.length;
  final double fragrantFraction = 1.0 - input.totalSolventFraction;
  final List<Compound> allComps = [...fragrances, ...input.solvents];
  final List<double> solventFractions = input.solventFractions;

  // Initial guess: inversely proportional to intrinsic OV (psat / thr).
  final List<double> logIntrinsic = fragrances.map((c) {
    final double v = c.psat / (c.thr > 0 ? c.thr : 1.0);
    return log(v > 0 ? v : 1e-10);
  }).toList();
  final double logMeanIntrinsic = logIntrinsic.reduce((a, b) => a + b) / n;

  List<double> x = [
    for (final l in logIntrinsic) exp((-(l - logMeanIntrinsic)).clamp(-10.0, 10.0)),
  ];
  final double sumInit = x.reduce((a, b) => a + b);
  x = renormalizeFractions(
    x.map((v) => v / sumInit * fragrantFraction).toList(),
    fragrantFraction,
  );

  List<double> bestX = List.of(x);
  double bestScore = double.infinity;
  int iter = 0;

  for (; iter < input.maxIterations; iter++) {
    final List<double> gammas = activityCoefficients(allComps, [
      ...x,
      ...solventFractions,
    ]);
    final List<double> logOV =
        sanitizeOdorValues(
          odorValues(fragrances, x, gammas.sublist(0, n)),
        ).map(log).toList();
    final double logMean = logOV.reduce((a, b) => a + b) / n;
    final double score = logOV.map((lv) => (lv - logMean).abs()).reduce(max);

    if (score < bestScore) {
      bestScore = score;
      bestX = List.of(x);
    }
    if (score < input.tolerance) break;

    final double alpha = score > 5.0 ? 0.7 : (score > 2.0 ? 0.5 : 0.4);
    x = renormalizeFractions([
      for (int i = 0; i < n; i++)
        x[i] * exp((-alpha * (logOV[i] - logMean)).clamp(-3.0, 3.0)),
    ], fragrantFraction);
  }

  return OvSolverResult(
    fractions: bestX,
    score: bestScore,
    iterations: iter,
    converged: bestScore < input.tolerance,
  );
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
