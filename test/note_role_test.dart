import 'dart:io';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/note_role.dart';
import 'package:askreatif_app/pw_roi_integration.dart';
import 'package:askreatif_app/roi.dart';
import 'package:flutter_test/flutter_test.dart';

String _label(PsatRole r) => switch (r) {
      PsatRole.top => 'Top',
      PsatRole.heart => 'Heart',
      PsatRole.base => 'Base',
    };

void main() {
  test('thresholds: top > 1 Pa, heart > 0.01 Pa', () {
    expect(psatRole(31), PsatRole.top);
    expect(psatRole(1.0), PsatRole.heart); // boundary is exclusive
    expect(psatRole(0.5), PsatRole.heart);
    expect(psatRole(0.01), PsatRole.base);
    expect(psatRole(0.001), PsatRole.base);
  });

  test('same thresholds as the backend (notes.py)', () {
    final src = File('backend/app/engine/notes.py').readAsStringSync();
    double constant(String name) =>
        double.parse(RegExp('$name = ([0-9.]+)').firstMatch(src)!.group(1)!);
    expect(constant('TOP_MIN_PSAT_PA'), topMinPsatPa);
    expect(constant('HEART_MIN_PSAT_PA'), heartMinPsatPa);
  });

  test('every panel gives a material the same role', () {
    final fracs = List<double>.filled(compounds.length, 1 / compounds.length);
    final dyn = classifyMixture(compounds: compounds, moleFractions: fracs, t: 0);
    final pw = classifyWithPwData(compounds: compounds, moleFractions: fracs, t: 0);
    for (var i = 0; i < compounds.length; i++) {
      final expected = _label(psatRole(compounds[i].psat));
      expect(dyn[i].classicNote, expected, reason: '${compounds[i].name} (roi.dart)');
      expect(pw[i].classicNote, expected, reason: '${compounds[i].name} (pw_roi_integration.dart)');
    }
  });

  test('a 1–5 Pa material is a top note everywhere (was heart in roi.dart)', () {
    final c = compounds.firstWhere((c) => c.psat > 1 && c.psat < 5,
        orElse: () => throw StateError('no 1–5 Pa material in the seed'));
    final s = classifyDynamicNote(c: c, moleFraction: 0.1, normRoi: 0.1, t: 0);
    expect(s.classicNote, 'Top');
  });
}
