// The calculator's dry-down must equal the backend's
// (test/fixtures/dry_down_parity.json, from backend/app/engine/drydown.py).
import 'dart:convert';
import 'dart:io';

import 'package:askreatif_app/accord_intelligence.dart';
import 'package:askreatif_app/climate_model.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/evaporation.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _c(String name) => builtinCompounds.firstWhere((c) => c.name == name);
List<double> _d(Object? v) => [for (final x in v as List) (x as num).toDouble()];

void main() {
  test('dry-down and odour values match the backend', () {
    final f = jsonDecode(File('test/fixtures/dry_down_parity.json').readAsStringSync()) as Map<String, dynamic>;
    final fragrances = [for (final n in f['fragrances'] as List) _c(n as String)];
    final solvents = [for (final n in f['solvents'] as List) _c(n as String)];
    final x0 = _d(f['x0']);
    final n = fragrances.length;
    final points = computeEvaporationTrajectory(
      fragrances: fragrances,
      fragranceX: x0.sublist(0, n),
      solvents: solvents,
      solventX: x0.sublist(n),
      timePoints: _d(f['hours']),
    );
    for (var k = 0; k < points.length; k++) {
      final x = _d((f['mole_fractions'] as List)[k]);
      final ov = _d((f['odor_values'] as List)[k]);
      for (var i = 0; i < n; i++) {
        final why = '${fragrances[i].name}, ${points[k].time} h';
        expect(points[k].moleFractions[i], closeTo(x[i], 0.02 * x[i] + 1e-9), reason: why);
        expect(points[k].odorValues[i], closeTo(ov[i], 0.03 * ov[i] + 1e-6), reason: why);
      }
    }
  });

  test('time points run from 0 to 24 h in order', () {
    final t = defaultTimePoints();
    expect(t.first, 0);
    expect(t.last, 24);
    for (var i = 1; i < t.length; i++) {
      expect(t[i], greaterThan(t[i - 1]));
    }
  });

  test('accord scores stay between 0 and 1 for materials with many equal groups', () {
    // Dodecanal has ten CH2 groups; tan(10/3) was 0.19, tan(5/3) was −10.4.
    for (final name in ['Dodecanal', 'Citronellol', 'Alpha Hexyl Cinnamaldehyde']) {
      for (final s in scoreAccords(compounds: [_c(name)], moleFractions: [1.0])) {
        expect(s.score, inInclusiveRange(0, 1), reason: '$name, ${s.accord.name}');
      }
    }
  });

  test('climate: enthalpy class follows the pressure in Pa', () {
    // Citronellol, 5.88 Pa: 75 kJ/mol class (Almeida et al. 2021 measured 73).
    final c = _c('Citronellol');
    final ratio = psatAtTemperature(psatRef: c.psat, mw: c.mw, tC: 35) / c.psat;
    expect(ratio, closeTo(2.7, 0.15));
  });
}
