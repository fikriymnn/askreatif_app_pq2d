import 'dart:io';

import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/responsive.dart';
import 'package:askreatif_app/solver_page.dart';
import 'package:askreatif_app/ternary_painter.dart';
import 'package:flutter/gestures.dart';
import 'package:flutter/services.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:material_ui/material_ui.dart';
import 'package:shared_preferences/shared_preferences.dart';

/// Real fonts: the default test font is far wider than what users see.
Future<void> _loadFonts() async {
  final dir = '${Platform.environment['FLUTTER_ROOT']}/bin/cache/artifacts/material_fonts';
  Future<ByteData> read(String f) async => ByteData.sublistView(await File('$dir/$f').readAsBytes());
  for (final family in ['Roboto']) {
    await (FontLoader(family)
          ..addFont(read('Roboto-Regular.ttf'))
          ..addFont(read('Roboto-Bold.ttf')))
        .load();
  }
  final gantari = File('assets/fonts/gantari/Gantari.ttf').readAsBytesSync();
  await (FontLoader(AppTheme.font)..addFont(Future.value(ByteData.sublistView(gantari)))).load();
  await (FontLoader('MaterialIcons')..addFont(read('MaterialIcons-Regular.otf'))).load();
}

/// Tall view, so every result panel is laid out and painted at once.
void _setWidth(WidgetTester tester, double width) {
  tester.view.physicalSize = Size(width, 12000);
  tester.view.devicePixelRatio = 1;
}

Future<void> _solve(WidgetTester tester, List<String> names) async {
  final state = tester.state(find.byType(SolverPage)) as dynamic;
  (state.selectedCompounds as List<String>)
    ..clear()
    ..addAll(names);
  await tester.runAsync(() async {
    state.solveEquations();
    for (var i = 0; i < 200 && state.isLoading as bool; i++) {
      await Future<void>.delayed(const Duration(milliseconds: 50));
    }
  });
  await tester.pump(const Duration(seconds: 1));
}

void main() {
  setUpAll(_loadFonts);
  setUp(() => SharedPreferences.setMockInitialValues({}));

  const names = [
    'Limonene',
    'a- ionone',
    'Cis-3-Hexenyl Acetate',
    'Caryophyllene Oxide',
    'Alpha Hexyl Cinnamaldehyde',
    'Vanillin',
    'Galaxolide',
  ];

  for (final width in [360.0, 390.0, 768.0, 900.0, 1440.0]) {
    testWidgets('calculator at ${width.toInt()} px: nothing overflows or throws', (tester) async {
      final errors = <String>[];
      final onError = FlutterError.onError;
      FlutterError.onError = (d) {
        final where = RegExp(r'(\w+\.dart:\d+)').firstMatch(d.toString())?.group(1);
        errors.add('${d.exceptionAsString().split('\n').first} @ $where');
      };
      _setWidth(tester, width);
      addTearDown(tester.view.reset);
      await tester.pumpWidget(MaterialApp(theme: appTheme(), home: const SolverPage()));
      await tester.pumpAndSettle();
      await _solve(tester, names);
      FlutterError.onError = onError;
      expect(errors, isEmpty);
      expect(find.text('Hasil hitungan'), findsOneWidget);
      // A zero-width canvas draws nothing and raises no error.
      for (final e in find.byType(CustomPaint).evaluate()) {
        final paint = e.widget as CustomPaint;
        if (paint.painter == null || paint.child != null) continue;
        expect(e.size!.width, greaterThan(0), reason: '${paint.painter.runtimeType}');
      }
    });
  }

  testWidgets('narrow: Parameter and Hasil are tabs, solving opens Hasil', (tester) async {
    _setWidth(tester, 390);
    addTearDown(tester.view.reset);
    await tester.pumpWidget(MaterialApp(theme: appTheme(), home: const SolverPage()));
    await tester.pumpAndSettle();
    expect(find.text('Bahan wangi').hitTestable(), findsOneWidget);

    await tester.tap(find.text('Hasil'));
    await tester.pumpAndSettle();
    expect(find.text('Belum ada takaran').hitTestable(), findsOneWidget);
    await tester.tap(find.text('Parameter'));
    await tester.pumpAndSettle();

    await _solve(tester, names);
    expect(find.text('Hasil hitungan').hitTestable(), findsOneWidget);
  });

  testWidgets('narrow: a wide table can be dragged by its scrollbar', (tester) async {
    _setWidth(tester, 390);
    addTearDown(tester.view.reset);
    await tester.pumpWidget(MaterialApp(theme: appTheme(), home: const SolverPage()));
    await tester.pumpAndSettle();
    await _solve(tester, names);
    await tester.pumpAndSettle();
    final table = find.byType(MinWidthScroll).last;
    final position = tester
        .state<ScrollableState>(find.descendant(of: table, matching: find.byType(Scrollable)).first)
        .position;
    expect(position.maxScrollExtent, greaterThan(0));
    await tester.dragFrom(
      tester.getBottomLeft(table) + const Offset(40, -3),
      const Offset(400, 0),
      kind: PointerDeviceKind.mouse,
    );
    await tester.pumpAndSettle();
    expect(position.pixels, position.maxScrollExtent);
  });

  testWidgets('wide: parameters and results side by side, no tabs', (tester) async {
    _setWidth(tester, 1440);
    addTearDown(tester.view.reset);
    await tester.pumpWidget(MaterialApp(theme: appTheme(), home: const SolverPage()));
    await tester.pumpAndSettle();
    expect(find.text('Hasil'), findsNothing);
    expect(find.text('Bahan wangi').hitTestable(), findsOneWidget);
    expect(find.text('Belum ada takaran').hitTestable(), findsOneWidget);
  });

  testWidgets('ternary diagram narrower than its label still paints', (tester) async {
    await tester.pumpWidget(
      Center(
        child: CustomPaint(size: const Size(40, 10), painter: TernaryPainter(top: 0.2, middle: 0.3, base: 0.5)),
      ),
    );
    expect(tester.takeException(), isNull);
  });
}
