import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/group_params.dart';
import 'package:flutter_test/flutter_test.dart';

/// Elemental composition (C, H, O) of each UNIFAC subgroup used in the DB.
const Map<String, List<int>> _groupAtoms = {
  'CH3': [1, 3, 0], 'CH2': [1, 2, 0], 'CH': [1, 1, 0], 'C': [1, 0, 0],
  'CH2=CH': [2, 3, 0], 'CH=CH': [2, 2, 0], 'CH2=C': [2, 2, 0],
  'CH=C': [2, 1, 0], 'C=C': [2, 0, 0],
  'ACH': [1, 1, 0], 'AC': [1, 0, 0], 'ACCH3': [2, 3, 0], 'ACCH2': [2, 2, 0],
  'ACCH': [2, 1, 0],
  'OH': [0, 1, 1], 'H2O': [0, 2, 1], 'ACOH': [1, 1, 1],
  'CH3CO': [2, 3, 1], 'CH2CO': [2, 2, 1], 'CHO': [1, 1, 1],
  'CH3COO': [2, 3, 2], 'CH2COO': [2, 2, 2], 'COO': [1, 0, 2],
  'CH3O': [1, 3, 1], 'CH2O': [1, 2, 1], 'CH-O': [1, 1, 1],
};

double _mwFromGroups(Map<String, int> groups) {
  int c = 0, h = 0, o = 0;
  groups.forEach((g, n) {
    final atoms = _groupAtoms[g]!;
    c += atoms[0] * n;
    h += atoms[1] * n;
    o += atoms[2] * n;
  });
  return c * 12.011 + h * 1.008 + o * 15.999;
}

void main() {
  test('compound names are unique', () {
    final names = compounds.map((c) => c.name).toList();
    expect(names.toSet().length, names.length);
  });

  for (final c in compounds) {
    group(c.name, () {
      test('every group has UNIFAC R/Q parameters', () {
        for (final g in c.groups.keys) {
          expect(groupParams.containsKey(g), isTrue, reason: 'unknown $g');
          expect(_groupAtoms.containsKey(g), isTrue, reason: 'no atoms $g');
        }
      });

      test('declared MW matches group decomposition', () {
        expect(c.mw, closeTo(_mwFromGroups(c.groups), 0.6));
      });

      test('psat and thr are positive', () {
        expect(c.psat, greaterThan(0));
        expect(c.thr, greaterThan(0));
      });
    });
  }
}
