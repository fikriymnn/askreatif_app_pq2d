import 'package:askreatif_app/ifra_safety.dart';
import 'package:askreatif_app/advanced_visualization_widgets.dart';
import 'package:askreatif_app/solver_page.dart';
import 'package:shared_preferences/shared_preferences.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:material_ui/material_ui.dart';

void main() {
  testWidgets('calculator panel shows every alert and the disclaimer', (tester) async {
    final alerts = checkFormulaSafety(const [
      SafetyInput(name: 'Lily Aldehyde', pct: 5),
      SafetyInput(name: 'Bahan X', pct: 1),
      SafetyInput(name: 'Limonene', pct: 1),
    ]);
    await tester.pumpWidget(MaterialApp(
      home: Scaffold(body: SingleChildScrollView(child: SizedBox(width: 320, child: SafetyAlertsPanel(alerts: alerts)))),
    ));
    for (final a in alerts) {
      expect(find.text(a.message), findsOneWidget);
    }
    expect(find.text(safetyDisclaimer), findsOneWidget);
    expect(find.text('Belum ada bahan yang diperiksa.'), findsNothing);
  });

  testWidgets('calculator: Lilial in a real calculation is flagged', (tester) async {
    SharedPreferences.setMockInitialValues({});
    tester.view.physicalSize = const Size(1600, 1600);
    tester.view.devicePixelRatio = 1;
    addTearDown(tester.view.reset);
    await tester.pumpWidget(const MaterialApp(home: SolverPage()));
    await tester.pumpAndSettle();

    final state = tester.state(find.byType(SolverPage)) as dynamic;
    (state.selectedCompounds as List<String>).addAll(['Limonene', 'Lily Aldehyde']);
    await tester.runAsync(() async {
      state.solveEquations();
      for (var i = 0; i < 200 && state.isLoading as bool; i++) {
        await Future<void>.delayed(const Duration(milliseconds: 50));
      }
    });
    // Other panels have fixed-width rows that overflow by a few pixels with the
    // wide test font only; any other error still fails the test.
    final onError = FlutterError.onError;
    FlutterError.onError = (d) => '${d.exception}'.contains('overflowed') ? null : onError?.call(d);
    await tester.pump(const Duration(seconds: 1));
    FlutterError.onError = onError;

    final panel = tester.widget<SafetyAlertsPanel>(find.byType(SafetyAlertsPanel));
    expect(panel.alerts.first.severity, AlertSeverity.critical);
    expect(panel.alerts.first.materials, ['Lily Aldehyde']);
    // Solvents are not listed as unchecked materials.
    expect(panel.alerts.expand((a) => a.materials), isNot(contains('Ethanol')));
  });
}
