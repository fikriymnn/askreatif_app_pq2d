import 'dart:convert';
import 'dart:io';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/compound_sync.dart';
import 'package:askreatif_app/ifra_safety.dart';
import 'package:flutter_test/flutter_test.dart';

List<SafetyAlert> _check(String name, double pct, {String? cas}) =>
    checkFormulaSafety([SafetyInput(name: name, cas: cas, pct: pct)]);

List<String> _critical(List<SafetyAlert> a) =>
    [for (final x in a) if (x.severity == AlertSeverity.critical) x.message];

void main() {
  test('Lilial is critical at any level, by catalogue name or by CAS', () {
    for (final a in [_check('Lily Aldehyde', 0.01), _check('Lilestralis', 0.01, cas: ' 80-54-6 ')]) {
      expect(_critical(a), hasLength(1));
      expect(_critical(a).single, contains('dilarang'));
    }
    // Above 1.4 % it also breaks the IFRA limit.
    expect(_critical(_check('Lily Aldehyde', 5)), hasLength(2));
  });

  // Category 4 maxima as printed in the IFRA standards.
  const limits = {
    'Lily Aldehyde': 1.4, 'Benzaldehyde': 0.25, 'Cinnamaldehyde': 0.25, 'Coumarin': 1.5,
    'Macrolide': 2.4, 'Eugenol': 2.5, 'Cashmeran': 3.8, 'Geraniol': 4.7,
    'Alpha Hexyl Cinnamaldehyde': 9.9, 'Citronellol': 12.0, 'Iso E Super': 20.0,
    'Trans-2-Hexenal': 0.0077, 'Phenylacetaldehyde': 0.25, 'Carvone': 0.59, 'Citral': 0.6, 'Anisaldehyde': 1.4,
  };

  test('limits match the standards; the limit itself is allowed', () {
    expect({for (final r in safetyRules) if (r.ifraMaxPct != null) r.name: r.ifraMaxPct}, limits);
    bool over(String n, double p) => _critical(_check(n, p)).any((m) => m.contains('melebihi'));
    limits.forEach((name, max) {
      expect(over(name, max), isFalse, reason: name);
      expect(over(name, max * 1.01), isTrue, reason: name);
    });
  });

  test('the same substance under two names is added up', () {
    final a = checkFormulaSafety(const [
      SafetyInput(name: 'Eugenol', cas: '97-53-0', pct: 1.5),
      SafetyInput(name: 'Eugenol B', cas: '97-53-0', pct: 1.5),
    ]);
    expect(_critical(a).single, contains('3 % melebihi'));
  });

  test('EU label threshold for leave-on products is 0.001 %', () {
    bool label(double p) => _check('Linalool', p).any((a) => a.message.contains('label'));
    expect(label(0.001), isFalse);
    expect(label(0.002), isTrue);
  });

  test('pine isolates need a lower peroxide value than limonene', () {
    final a = checkFormulaSafety(const [
      SafetyInput(name: 'Alpha-Pinene', cas: '80-56-8', pct: 1),
      SafetyInput(name: 'Limonene', cas: '5989-27-5', pct: 1),
    ]).map((x) => x.message);
    expect(a.where((m) => m.contains('Alpha-Pinene') && m.contains('10 mmol/L')), hasLength(1));
    expect(a.where((m) => m.contains('Limonene') && m.contains('20 mmol/L')), hasLength(1));
  });

  test('a material without data gives a warning; a wrong CAS is not cleared by its name', () {
    for (final a in [_check('Bahan X', 1), _check('Hedione', 1, cas: '1-1-1')]) {
      expect(a.single.severity, AlertSeverity.warning);
      expect(a.single.message, contains('Belum ada data'));
    }
  });

  test('every catalogue material is covered, by CAS and by name', () {
    final seed = (jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List)
        .cast<Map<String, dynamic>>()
        .where((m) => m['is_solvent'] != true);
    final builtin = {for (final c in builtinCompounds) c.name};
    final uncovered = <String>[];
    for (final m in seed) {
      final name = m['name'] as String, cas = m['cas'] as String?;
      expect(builtin, contains(name));
      final rule = safetyRuleFor(cas: cas, name: name);
      if (rule == null) {
        uncovered.add(name);
      } else {
        expect(rule, same(safetyRuleFor(name: name)), reason: name);
      }
    }
    expect(uncovered, ['b-caryophyllenol']); // no CAS in the catalogue yet
  });

  test('the CAS survives the offline catalogue copy', () {
    final e = CatalogEntry(
      Compound(name: 'Lilestralis', cas: '80-54-6', mw: 204.31, psat: 0.67, thr: 1e-4, groups: {'CH3': 1}),
      const {},
    );
    final copy = CatalogEntry.fromJson(jsonDecode(jsonEncode(e.toJson())) as Map<String, dynamic>);
    expect(copy.compound.cas, '80-54-6');
  });

  test('prohibited list is the same in the app and the backend', () {
    final py = File('backend/app/engine/regulatory.py').readAsStringSync();
    final backend = RegExp(r'"(\d+-\d+-\d)": "([^"]+)"').allMatches(py).map((m) => (m[1], m[2])).toSet();
    expect(backend, {for (final r in safetyRules) if (r.euProhibited) (r.cas, r.name)});
  });

  test('hexyl cinnamaldehyde above the RIFM 2026 limit but within IFRA is a warning', () {
    List<AlertSeverity> at(double pct) => [
          for (final a in checkFormulaSafety([SafetyInput(name: 'Alpha Hexyl Cinnamaldehyde', cas: '101-86-0', pct: pct)]))
            if (a.severity != AlertSeverity.info) a.severity,
        ];
    expect(at(8.8), isEmpty);
    expect(at(9.5), [AlertSeverity.warning]);
    expect(at(10), [AlertSeverity.critical]);
  });
}
