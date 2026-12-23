import 'package:askreatif_app/abc_compound_picker.dart' show calculatorSolventNames;
import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/formula_advice.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:askreatif_app/engine/ov_solver.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:flutter_test/flutter_test.dart';

Compound byName(String n) => builtinCompounds.firstWhere((c) => c.name == n);

void main() {
  test('Lilial is never proposed, even where it is the natural match', () {
    // The catalogue offers only Lilial and one alternative.
    final r = recommendForFormula(FormulaAdviceInput(
      fragrances: [byName('Limonene'), byName('Menthol')],
      solvents: [byName('Ethanol')],
      solventRatios: const [1.0],
      useConcentration: true,
      concentrationPct: 18,
      totalSolventFraction: 0.3,
      useRoleWeights: true,
      catalogue: [byName('Lily Aldehyde'), byName('Vanillin')],
      profiles: {for (final c in builtinCompounds) c.name: abcProfileOf(c.name)},
    ));
    final proposed = {
      for (final m in r.materials) for (final c in m.candidates) ...c.names,
      for (final a in r.additions) for (final c in a.candidates) ...c.names,
    };
    expect(proposed, contains('Vanillin'));
    expect(proposed, isNot(contains('Lily Aldehyde')));
  });

  // The formula from the calculator screenshot: EDP 18 % in ethanol, role
  // weights on. Menthol hits the ceiling, Iso E Super the floor.
  final names = ['Menthol', 'Limonene', 'Vanillin', 'Iso E Super', 'Romandolide'];
  final frag = [for (final n in names) byName(n)];
  final solvents = [byName('Ethanol')];

  FormulaAdviceInput input() => FormulaAdviceInput(
        fragrances: frag,
        solvents: solvents,
        solventRatios: const [1.0],
        useConcentration: true,
        concentrationPct: 18,
        totalSolventFraction: 0.3,
        useRoleWeights: true,
        catalogue: [for (final c in builtinCompounds) if (!calculatorSolventNames.contains(c.name)) c],
        profiles: {for (final c in builtinCompounds) c.name: abcProfileOf(c.name)},
      );

  test('diagnosis flags materials stuck at a bound', () {
    final w = calculatorWeights(frag, true);
    final r = solveAtConcentration(ConcentrationSolveInput(
      fragrances: frag,
      solvents: solvents,
      solventRatios: const [1.0],
      concentrationPct: 18,
      weights: w,
    ));
    final tsf = r.totalSolventFraction;
    final g = activityCoefficients([...frag, ...solvents], [...r.result.fractions, tsf]);
    final ov = odorValues(frag, r.result.fractions, g.sublist(0, frag.length));
    final st = diagnoseFormula(
      fragrances: frag,
      fractions: r.result.fractions,
      odorValues: ov,
      weights: w,
      totalSolventFraction: tsf,
    );
    expect(r.result.converged, isFalse);
    final byMat = {for (final s in st) s.name: s};
    expect(byMat['Iso E Super']!.status, AdviceStatus.tooStrong);
    expect(byMat['Menthol']!.status, AdviceStatus.tooWeak);
    expect(byMat['Iso E Super']!.factor, greaterThan(1.1));
  });

  test('balanced formula has no flags', () {
    final st = diagnoseFormula(
      fragrances: frag.take(2).toList(),
      fractions: const [0.05, 0.05],
      odorValues: const [20, 10],
      weights: const [2, 1],
      totalSolventFraction: 0.9,
    );
    expect(st.every((s) => s.isOk), isTrue);
  });

  test('recommendations: replacements outside the formula, best swaps checked', () {
    final a = recommendForFormula(input());
    expect(a.materials, isNotEmpty);
    for (final m in a.materials.take(maxFlagged)) {
      expect(m.candidates, isNotEmpty, reason: m.status.name);
      for (final c in m.candidates) {
        expect(c.names.any(names.contains), isFalse);
        expect(c.reason, isNotEmpty);
      }
      expect(m.candidates.first.check, isNotNull);
    }
    // A too-strong material gets weaker candidates first in line.
    final iso = a.materials.firstWhere((m) => m.status.name == 'Iso E Super');
    expect(iso.candidates.where((c) => c.partner == null).any((c) => c.ratio < 1), isTrue);
  });

  test('cosine and strength helpers', () {
    expect(profileCosine({'W': 100}, {'W': 50}), closeTo(1, 1e-9));
    expect(profileCosine({'W': 100}, {'C': 100}), 0);
    final c = byName('Limonene');
    expect(compoundStrength(c), closeTo(c.psat * c.mw / c.thr, 1e-6));
  });
}
