import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _db(String name) => compounds.firstWhere((c) => c.name == name);

Compound _custom(String name, Map<String, int> groups) =>
    Compound(name: name, mw: 1, psat: 1, thr: 1, groups: groups);

final _hexane = _custom('n-hexane', {'CH3': 2, 'CH2': 4});
final _benzene = _custom('benzene', {'ACH': 6});

/// γ of the first component at (near) infinite dilution in the second.
double _gammaInf(Compound solute, Compound solvent) =>
    activityCoefficients([solute, solvent], [1e-5, 1 - 1e-5])[0];

void main() {
  test('pure component has γ = 1', () {
    final g = activityCoefficients([_db('Geraniol')], [1.0]);
    expect(g.single, closeTo(1.0, 1e-9));
  });

  test('mixture of isomers with identical groups is ideal', () {
    final g = activityCoefficients(
      [_db('Geraniol'), _db('Nerol')],
      [0.3, 0.7],
    );
    for (final v in g) {
      expect(v, closeTo(1.0, 1e-9));
    }
  });

  // Reference γ∞ at 25 °C (experimental / original UNIFAC).
  test('benzene in water γ∞ ≈ 2400', () {
    expect(_gammaInf(_benzene, _db('Water')), inInclusiveRange(1500, 4000));
  });

  test('ethanol in n-hexane γ∞ ≈ 30–50', () {
    expect(_gammaInf(_db('Ethanol'), _hexane), inInclusiveRange(15, 60));
  });

  test('n-hexane in ethanol γ∞ ≈ 9', () {
    expect(_gammaInf(_hexane, _db('Ethanol')), inInclusiveRange(5, 15));
  });

  test('ether CH-O group is usable (aliased to CH2O interactions)', () {
    final g = activityCoefficients(
      [_db('Helvetolida'), _db('Ethanol')],
      [0.2, 0.8],
    );
    expect(g.every((v) => v.isFinite && v > 0), isTrue);
  });

  test('decomposition: ln γ = ln γC + ln γR and γ = exp(ln γ)', () {
    final comps = [_db('Limonene'), _db('Linalool'), _db('Ethanol')];
    final x = [0.2, 0.3, 0.5];
    final d = unifacDecomposed(comps, x);
    final g = activityCoefficients(comps, x);
    for (int i = 0; i < comps.length; i++) {
      expect(d[i].lnGamma, closeTo(d[i].lnGammaC + d[i].lnGammaR, 1e-12));
      expect(d[i].gamma, closeTo(g[i], 1e-9));
    }
  });
}
