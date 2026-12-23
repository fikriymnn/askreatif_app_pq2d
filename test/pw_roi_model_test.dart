import 'package:askreatif_app/classify_note.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/pw_roi_database.dart';
import 'package:askreatif_app/pw_roi_integration.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _c(String n) => compounds.firstWhere((c) => c.name == n);

void main() {
  test('Linalool is the ROI reference (100)', () {
    expect(relativeOdorImpactOf('Linalool'), closeTo(100, 1e-9));
  });

  test('ROI = 100, S / S_linalool, with S = Psat, M / Thr', () {
    final lin = intrinsicStrength(_c('Linalool'));
    final lim = intrinsicStrength(_c('Limonene'));
    expect(relativeOdorImpactOf('Limonene'), closeTo(100 * lim / lin, 1e-9));
    expect(relativeOdorImpactOf('Limonene'), closeTo(4.371, 0.001));
    // A stronger material has a higher ROI, as in the journal.
    expect(relativeOdorImpactOf('Galaxolide'), greaterThan(relativeOdorImpactOf('Limonene')));
  });

  test('ROI is shown with three figures and a level in words', () {
    expect(fmtRoi(1373000), '1.370.000');
    expect(fmtRoi(4425), '4.430');
    expect(fmtRoi(100), '100');
    expect(fmtRoi(4.371), '4,4');
    expect(fmtRoi(0.15), '0,15');
    expect(fmtRoi(0.0001), '< 0,01');
    expect(fmtRoi(0), '-');
    expect(impactLabel(relativeOdorImpactOf('Beta-Ionone')), 'Sangat kuat');
    expect(impactLabel(100), 'Sedang');
    expect(impactLabel(relativeOdorImpactOf('Limonene')), 'Sangat lemah');
    expect(impactLabel(0), 'Belum ada data');
  });

  test('ROI of a blend is the mean by mole fraction', () {
    final list = [_c('Linalool'), _c('Ethyl Butyrate')];
    const x = [0.99, 0.01];
    final m = computeMixtureRoiSummary(
      compounds: list,
      moleFractions: x,
      noteStates: classifyWithPwData(compounds: list, moleFractions: x),
    );
    expect(m.blendRoi, closeTo(0.99 * 100 + 0.01 * relativeOdorImpactOf('Ethyl Butyrate'), 1e-6));
    expect(m.impactLevel, 'Sangat kuat');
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
    expect(relativeOdorImpactOf('Tidak Ada'), 100);
  });

  test('mixture ROI is the ideal odour value share', () {
    final c = _c('Limonene');
    final roi = pwCorrectedRoi(name: c.name, moleFraction: 0.1, psat: c.psat, mw: c.mw, threshold: c.thr);
    expect(roi, closeTo(0.1 * c.psat * c.mw / c.thr, 1e-6));
  });
}
