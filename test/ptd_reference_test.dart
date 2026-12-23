import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:flutter_test/flutter_test.dart';

Compound _db(String name) => compounds.firstWhere((c) => c.name == name);

/// Regression against Mata, Gomes & Rodrigues, AIChE J 52 (2006) 2938,
/// Table 8 (ideal solution, 30 % ethanol): the Perfumery Ternary Point of
/// limonene / geraniol / vanillin has OV ≈ 1258 for all three, ethanol 731.7.
void main() {
  test('ideal PTP of limonene–geraniol–vanillin–ethanol (Table 8)', () {
    final g = _db('Geraniol');
    final comps = [
      _db('Limonene'),
      // The paper's own Psat; the catalogue holds a newer measured value.
      Compound(name: g.name, mw: g.mw, psat: 2.67, thr: g.thr, groups: g.groups),
      _db('Vanillin'),
      _db('Ethanol'),
    ];
    final ov = odorValues(comps, [0.273, 0.188, 0.239, 0.300], [1, 1, 1, 1]);
    for (int i = 0; i < 3; i++) {
      expect(ov[i], closeTo(1258, 1258 * 0.02), reason: comps[i].name);
    }
    expect(ov[3], closeTo(731.7, 731.7 * 0.02));
  });
}
