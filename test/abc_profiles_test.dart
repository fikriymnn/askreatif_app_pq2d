import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/compound.dart';
import 'package:flutter_test/flutter_test.dart';

void main() {
  test('every compound has an ABC profile that totals 100 %', () {
    for (final c in compounds) {
      final p = abcProfileOf(c.name);
      expect(p, isNotEmpty, reason: c.name);
      expect(p.values.fold<double>(0, (a, b) => a + b), closeTo(100, 1e-9), reason: c.name);
      for (final letter in p.keys) {
        expect(abcFamilies.any((f) => f.code == letter), isTrue, reason: '${c.name}: $letter');
      }
    }
  });

  test('profiles only name known compounds', () {
    final names = builtinCompounds.map((c) => c.name).toSet();
    expect(abcProfiles.keys.where((k) => !names.contains(k)), isEmpty);
  });

  test('main family and label', () {
    expect(mainAbcFamily('Limonene'), 'C');
    expect(abcProfileLabel('Limonene'), 'C90 F10');
    expect(abcShare('Nerol', 'C'), 40);
    expect(mainAbcFamily('Unknown'), isNull);
  });

  test('headspace weights profiles by odour value', () {
    final hs = headspaceAbc([300, 100], [
      {'C': 100},
      {'R': 50, 'C': 50},
    ]);
    expect(hs['C'], closeTo(87.5, 1e-9));
    expect(hs['R'], closeTo(12.5, 1e-9));
    expect(hs.keys.first, 'C');
  });

  test('faded materials drop out of the headspace', () {
    expect(headspaceAbc([0, 50], [{'C': 100}, {'W': 100}]), {'W': 100.0});
    expect(headspaceAbc([0, 0], [{'C': 100}, {'W': 100}]), isEmpty);
  });
}
