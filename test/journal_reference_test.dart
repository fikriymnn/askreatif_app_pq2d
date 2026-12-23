import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:flutter_test/flutter_test.dart';

// Kadarohman et al., Chemica Isola 5(1) (2025) 23-29, formula F2A3.
// Same reference as backend/tests/test_journal_reference.py; the differences
// are explained in docs/11-perbandingan-jurnal.md.
void main() {
  Compound row(String name, double mw, double psat, double thr) => Compound(
    name: name,
    mw: mw,
    psat: psat,
    thr: thr,
    groups: compounds.firstWhere((c) => c.name == name).groups,
  );

  final comps = [
    row('Benzyl Acetate', 150.18, 21.86, 3.32e-4),
    row('Romandolide', 270.36, 0.100, 4.00e-5),
    row('Geraniol', 154.25, 2.67, 2.48e-5),
    row('Cashmeran', 206.32, 1.24, 1.00e-5),
    row('Vanillin', 152.20, 0.016, 1.87e-7),
    row('Javanol', 222.37, 0.030, 2.00e-8),
    row('Water', 18.015, 3169.9, 10),
    row('Ethanol', 46.04, 7270, 5.53e-2),
  ];
  const x = [0.0936, 0.3735, 0.0665, 0.0437, 0.1091, 0.0136, 0.18, 0.12];

  test('odour values reproduce Table 3 with the coefficients of the paper', () {
    const gamma = [0.1714, 0.6272, 0.1322, 0.1201, 0.1256, 0.0390, 0.1064, 0.1190];
    const table3 = [64.0081, 63.8657, 58.8428, 54.2073, 72.0114, 71.3836];
    final ov = odorValues(comps, x, gamma);
    for (var i = 0; i < table3.length; i++) {
      expect(ov[i], closeTo(table3[i], table3[i] * 2e-3), reason: comps[i].name);
    }
  });

  test('activity coefficients equal the backend, not the paper', () {
    const backend = [1.626, 1.342, 1.246, 1.653, 0.786, 1.731, 3.804, 1.372];
    final gamma = activityCoefficients(comps, x);
    for (var i = 0; i < backend.length; i++) {
      expect(gamma[i], closeTo(backend[i], 0.01), reason: comps[i].name);
    }
  });
}
