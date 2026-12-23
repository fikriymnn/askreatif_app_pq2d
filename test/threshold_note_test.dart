import 'dart:convert';
import 'dart:io';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/compound_sync.dart';
import 'package:askreatif_app/consultant/api/models.dart';
import 'package:askreatif_app/solver_page.dart';
import 'package:askreatif_app/threshold_note.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:material_ui/material_ui.dart';
import 'package:shared_preferences/shared_preferences.dart';

Compound _builtin(String name) => builtinCompounds.firstWhere((c) => c.name == name);

void main() {
  test('built-in flags equal the notes in the backend seed', () {
    final seed = jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List;
    final flagged = {
      for (final m in seed)
        if (isWaterThresholdNote((m['sources'] as Map)['odor_threshold_g_m3'] as String?)) m['name'] as String,
    };
    expect(flagged, {'Caryophyllene Oxide', 'Heptyl Acetate'});
    expect({for (final c in builtinCompounds) if (c.thrInWater) c.name}, flagged);
  });

  test('built-in "unverified" flags equal the notes in the backend seed', () {
    final seed = jsonDecode(File('backend/app/seed/materials.json').readAsStringSync()) as List;
    final flagged = {
      for (final m in seed)
        if (m['is_solvent'] != true && isUnverifiedThresholdNote((m['sources'] as Map)['odor_threshold_g_m3'] as String?))
          m['name'] as String,
    };
    expect(flagged, contains('Alpha Hexyl Cinnamaldehyde'));
    expect({for (final c in builtinCompounds) if (c.thrUnverified) c.name}, flagged);
    expect(thresholdWarning([_builtin('Geraniol')]), isNull);
    expect(thresholdWarning([_builtin('Bacdanol')]), contains('belum terverifikasi'));
  });

  test('the backend looks for the same text', () {
    final src = File('backend/app/services/formulate.py').readAsStringSync();
    expect(src, contains('WATER_THRESHOLD_MARK = "$waterThresholdMark"'));
    expect(src, contains('UNVERIFIED_THRESHOLD_MARK = "$unverifiedThresholdMark"'));
  });

  test('warning names only the affected materials', () {
    expect(waterThresholdWarning([_builtin('Limonene')]), isNull);
    final w = waterThresholdWarning([_builtin('Limonene'), _builtin('Heptyl Acetate')])!;
    expect(w, contains('Heptyl Acetate'));
    expect(w, isNot(contains('Limonene')));
  });

  test('flag follows the server note and survives the offline copy', () {
    CatalogEntry entry(String source) => entriesFromIngredients([
          Ingredient.fromJson({
            'id': 1,
            'name': 'Heptyl Acetate',
            'mw': 192.3,
            'psat_pa': 1.8,
            'odor_threshold_g_m3': 4.2e-4,
            'unifac_groups': {'CH3': 3},
            'is_solvent': false,
            'in_stock': true,
            'verified': false,
            'sources': {'odor_threshold_g_m3': source},
          }),
        ]).$1.single;
    Map<String, dynamic> saved(CatalogEntry e) => jsonDecode(jsonEncode(e.toJson())) as Map<String, dynamic>;

    final flagged = entry('legacy — $waterThresholdMark: ...');
    expect(flagged.compound.thrInWater, isTrue);
    expect(CatalogEntry.fromJson(saved(flagged)).compound.thrInWater, isTrue);

    final fixed = entry('Uji panel di udara');
    expect(fixed.compound.thrInWater, isFalse);
    expect(CatalogEntry.fromJson(saved(fixed)).compound.thrInWater, isFalse);

    // Copy saved by an older app version, without the field.
    final old = saved(flagged)..remove('thr_in_water');
    expect(CatalogEntry.fromJson(old).compound.thrInWater, isTrue);
    expect(CatalogEntry.fromJson({...old, 'odor_threshold_g_m3': 3e-6}).compound.thrInWater, isFalse);
  });

  for (final (name, shown) in [('Heptyl Acetate', true), ('Bacdanol', true), ('Geraniol', false)]) {
    testWidgets('calculator with $name: warning ${shown ? 'shown' : 'absent'}', (tester) async {
      SharedPreferences.setMockInitialValues({});
      tester.view.physicalSize = const Size(1600, 1600);
      tester.view.devicePixelRatio = 1;
      addTearDown(tester.view.reset);
      await tester.pumpWidget(const MaterialApp(home: SolverPage()));
      await tester.pumpAndSettle();
      final state = tester.state(find.byType(SolverPage)) as dynamic;
      (state.selectedCompounds as List<String>).addAll(['Limonene', name]);
      await tester.runAsync(() async {
        state.solveEquations();
        for (var i = 0; i < 200 && state.isLoading as bool; i++) {
          await Future<void>.delayed(const Duration(milliseconds: 50));
        }
      });
      // Same overflow filter as solver_page_safety_test.dart (wide test font).
      final onError = FlutterError.onError;
      FlutterError.onError = (d) => '${d.exception}'.contains('overflowed') ? null : onError?.call(d);
      await tester.pump(const Duration(seconds: 1));
      FlutterError.onError = onError;
      expect(find.byType(ThresholdNotice), shown ? findsOneWidget : findsNothing);
    });
  }
}
