import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:askreatif_app/engine/ov_solver.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _db(String name) => compounds.firstWhere((c) => c.name == name);

void main() {
  group('renormalizeFractions', () {
    test('keeps the lower bound when one value dominates', () {
      // Old single-pass version returned ≈0.0014 for the small values.
      final x = renormalizeFractions([10, 0.02, 0.02, 0.02], 0.7);
      expect(x.reduce((a, b) => a + b), closeTo(0.7, 1e-12));
      expect(x.every((v) => v >= minFraction - 1e-12), isTrue);
    });

    test('sums to target and respects the lower bound', () {
      final x = renormalizeFractions([0.5, 0.0001, 2.0, 0.3], 0.7);
      expect(x.reduce((a, b) => a + b), closeTo(0.7, 1e-12));
      expect(x.every((v) => v >= minFraction - 1e-12), isTrue);
    });
  });

  group('ovBalance', () {
    test('is 0 for identical odour values', () {
      expect(ovBalance([3.0, 3.0, 3.0]), closeTo(0, 1e-12));
    });
    test('is scale invariant', () {
      expect(ovBalance([1, 10, 100]), closeTo(ovBalance([2, 20, 200]), 1e-12));
    });
  });

  group('solveOvBalance', () {
    final fragrances = [
      _db('Geraniol'),
      _db('Iso E Super'),
      _db('Ambroxan'),
      _db('Vanillin'),
    ];
    final solvents = [_db('Ethanol'), _db('Water')];
    const ratios = [0.4, 0.6];
    const tsf = 0.3;

    final result = solveOvBalance(
      OvSolverInput(
        fragrances: fragrances,
        solvents: solvents,
        solventRatios: ratios,
        totalSolventFraction: tsf,
      ),
    );

    test('fractions sum to 1 − solvent fraction and respect bounds', () {
      expect(result.fractions.length, fragrances.length);
      expect(result.fractions.reduce((a, b) => a + b), closeTo(1 - tsf, 1e-9));
      expect(result.fractions.every((v) => v >= minFraction - 1e-12), isTrue);
    });

    test('is better balanced than an equal split', () {
      final equal = List.filled(fragrances.length, (1 - tsf) / fragrances.length);
      final gammas = activityCoefficients(
        [...fragrances, ...solvents],
        [...equal, ...ratios.map((r) => r * tsf)],
      );
      final baseline = ovBalance(
        odorValues(fragrances, equal, gammas.sublist(0, fragrances.length)),
      );
      expect(result.score, lessThan(baseline));
    });
  });

  test('gramComposition adds up to the batch mass', () {
    final rows = gramComposition(
      fragranceComps: [_db('Linalool'), _db('Hedione')],
      fragranceFractions: [0.4, 0.3],
      solventComps: [_db('Ethanol')],
      solventRatios: [1.0],
      totalSolventFraction: 0.3,
      batchGram: 250,
    );
    final grams = rows.fold<double>(0, (s, r) => s + (r['massGram'] as double));
    final mass = rows.fold<double>(0, (s, r) => s + (r['massFraction'] as double));
    expect(grams, closeTo(250, 1e-9));
    expect(mass, closeTo(1, 1e-12));
    expect(rows.last['isSolvent'], isTrue);
  });
}
