// The offline calculator and the backend must give the same formula for the
// same input. Reference values come from backend/app/engine/solver.py
// (test/fixtures/solver_parity.json); regenerate them when the solver changes.
import 'dart:convert';
import 'dart:io';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/ov_solver.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _c(String name) => builtinCompounds.firstWhere((c) => c.name == name);
List<double> _d(Object? v) => [for (final x in v as List) (x as num).toDouble()];

void main() {
  final data = jsonDecode(File('test/fixtures/solver_parity.json').readAsStringSync()) as Map<String, dynamic>;

  for (final raw in data['cases'] as List) {
    final c = raw as Map<String, dynamic>;
    final fragrances = [for (final n in c['fragrances'] as List) _c(n as String)];
    final solvents = [for (final n in c['solvents'] as List) _c(n as String)];
    final ratios = _d(c['solvent_ratios']);
    final weights = c['weights'] == null ? null : _d(c['weights']);
    final exp = c['expected'] as Map<String, dynamic>;
    final expX = _d(exp['fractions']);
    final expS = (exp['solvent_fraction'] as num).toDouble();

    group(c['name'] as String, () {
      test('UNIFAC γ matches the backend at the backend composition', () {
        final x = [...expX, ...ratios.map((r) => r * expS)];
        final g = activityCoefficients([...fragrances, ...solvents], x);
        final expG = _d(exp['gammas']);
        for (var i = 0; i < fragrances.length; i++) {
          expect(g[i], closeTo(expG[i], 0.02 * expG[i]), reason: fragrances[i].name);
        }
      });

      test('solver gives the backend formula', () {
        final OvSolverResult r;
        final double s;
        if (c['concentration_pct'] != null) {
          final res = solveAtConcentration(ConcentrationSolveInput(
            fragrances: fragrances,
            solvents: solvents,
            solventRatios: ratios,
            concentrationPct: (c['concentration_pct'] as num).toDouble(),
            weights: weights,
          ));
          r = res.result;
          s = res.totalSolventFraction;
        } else {
          s = (c['total_solvent_fraction'] as num).toDouble();
          r = solveOvBalance(OvSolverInput(
            fragrances: fragrances,
            solvents: solvents,
            solventRatios: ratios,
            totalSolventFraction: s,
            weights: weights,
          ));
        }
        expect(r.converged, exp['converged']);
        expect(s, closeTo(expS, 0.001));
        if (exp['converged'] == true) {
          for (var i = 0; i < expX.length; i++) {
            expect(r.fractions[i], closeTo(expX[i], 0.03 * expX[i]), reason: fragrances[i].name);
          }
        } else {
          // Not converged: the best point found may differ slightly; the
          // remaining imbalance must not.
          expect(r.score, closeTo((exp['score'] as num).toDouble(), 0.05));
        }
      });
    });
  }

  test('concentration helpers agree with each other', () {
    final f = [_c('Limonene'), _c('Galaxolide')];
    final sv = [_c('Ethanol')];
    final s = solventFractionFor(15, [0.5, 0.5], f, [1.0], sv);
    expect(concentrationPctOf([0.5 * (1 - s), 0.5 * (1 - s)], s, f, [1.0], sv), closeTo(15, 1e-9));
  });

  test('default role weights follow the Psat thresholds', () {
    expect(defaultWeightsFor([_c('Limonene'), _c('Hedione'), _c('Evernyl')]), [2.0, 1.0, 1.0]);
    expect(roleForPsat(_c('Evernyl').psat), 'base');
  });
}
