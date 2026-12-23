import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/pw_roi_database.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _c(String n) => compounds.firstWhere((c) => c.name == n);

void main() {
  test('Linalool is the RI reference (100)', () {
    expect(relativeImpactOf('Linalool'), closeTo(100, 1e-9));
  });

  test('RI = 100, S_linalool / S, with S = Psat, M / Thr', () {
    final lin = intrinsicStrength(_c('Linalool'));
    final lim = intrinsicStrength(_c('Limonene'));
    expect(relativeImpactOf('Limonene'), closeTo(100 * lin / lim, 1e-9));
    expect(relativeImpactOf('Limonene'), closeTo(2287.6, 0.1));
    // A stronger material needs less: lower RI.
    expect(relativeImpactOf('Galaxolide'), lessThan(relativeImpactOf('Limonene')));
  });

  test('odour life follows the dry-down evaporation constant', () {
    expect(odourLifeOf('Linalool'), closeTo(600 * 7870 / 3600 / 21.3, 1e-9)); // ≈ 62 h
    expect(odourLifeOf('Limonene'), lessThan(odourLifeOf('Linalool')));
    expect(odourLifeOf('Vanillin'), maxModelOdourLifeHours); // capped
  });

  test('ABC class comes from our own profile', () {
    final e = pwRoiFor('limonene')!; // case-insensitive
    expect(e.abcClass, 'C');
    expect(e.abcLabel, startsWith('C-Citrus'));
    expect(e.source, 'MODEL');
    expect(pwRoiFor('Tidak Ada'), isNull);
    expect(relativeImpactOf('Tidak Ada'), 100);
  });

  test('mixture ROI is the ideal odour value share', () {
    final c = _c('Limonene');
    final roi = pwCorrectedRoi(name: c.name, moleFraction: 0.1, psat: c.psat, mw: c.mw, threshold: c.thr);
    expect(roi, closeTo(0.1 * c.psat * c.mw / c.thr, 1e-6));
  });
}
