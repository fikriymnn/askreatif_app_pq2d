import 'dart:convert';
import 'dart:io';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/formulation_engine.dart';
import 'package:flutter_test/flutter_test.dart';

void main() {
  test('built-in catalogue has the same materials and UNIFAC groups as the backend seed', () {
    final seed = jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List;
    expect({for (final c in builtinCompounds) c.name}, {for (final m in seed) m['name']});
    final groups = {for (final m in seed) m['name'] as String: m['unifac_groups'] as Map};
    for (final c in builtinCompounds) {
      expect(c.groups, groups[c.name], reason: c.name);
    }
  });

  test('built-in densities equal the backend seed; solids have none', () {
    final seed = jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List;
    final density = {for (final m in seed) m['name'] as String: (m['density_g_ml'] as num?)?.toDouble()};
    for (final c in builtinCompounds) {
      expect(densityForCompound(c), density[c.name], reason: c.name);
    }
  });

  test('built-in vapour pressures equal the backend seed', () {
    final seed = jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List;
    final psat = {for (final m in seed) m['name'] as String: (m['psat_pa'] as num).toDouble()};
    for (final c in builtinCompounds) {
      final expected = psat[c.name];
      if (expected != null) expect(c.psat, closeTo(expected, expected * 1e-6), reason: c.name);
    }
  });

  test('built-in odour thresholds equal the backend seed', () {
    final seed = jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List;
    final thr = {for (final m in seed) m['name'] as String: (m['odor_threshold_g_m3'] as num).toDouble()};
    var checked = 0;
    for (final c in builtinCompounds) {
      final expected = thr[c.name];
      if (expected == null) continue;
      expect(c.thr, closeTo(expected, expected * 1e-6), reason: c.name);
      checked++;
    }
    expect(checked, greaterThan(35));
  });
}
