import 'package:askreatif_app/consultant/api/api_client.dart';
import 'package:askreatif_app/consultant/api/models.dart';
import 'package:askreatif_app/consultant/consultant_scope.dart';
import 'package:askreatif_app/consultant/controller.dart';
import 'package:askreatif_app/consultant/pages/formula_page.dart';
import 'package:askreatif_app/consultant/pages/order_actions.dart';
import 'package:askreatif_app/consultant/pages/catalog_page.dart';
import 'package:askreatif_app/consultant/pages/smelling_page.dart';
import 'package:askreatif_app/consultant/theme.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:material_ui/material_ui.dart';

import 'fake_api.dart';

Future<void> _pump(WidgetTester tester, FakeBackend backend, Widget child, Size size) async {
  tester.view.physicalSize = size;
  tester.view.devicePixelRatio = 1;
  addTearDown(tester.view.reset);
  final controller = ConsultantController(clientFactory: (url) => ApiClient(url, httpClient: backend.client));
  addTearDown(controller.dispose);
  controller.loadReferenceData();
  await tester.pumpWidget(MaterialApp(
    home: ConsultantScope(controller: controller, child: Theme(data: consultantTheme(), child: child)),
  ));
  await tester.pumpAndSettle();
}

void main() {
  testWidgets('formula page flags Lilial under another name', (tester) async {
    final backend = FakeBackend();
    backend.materials.add(FakeBackend.material(9, 'Lilestralis', 'W', 0.67, cas: '80-54-6'));
    await _pump(tester, backend, const FormulaPage(initialMaterialIds: [1, 9]), const Size(1280, 1600));
    await tester.tap(find.text('Hitung komposisi'));
    await tester.pumpAndSettle();
    expect(find.text('Keamanan bahan'), findsOneWidget);
    expect(find.textContaining('dilarang dalam kosmetik'), findsOneWidget);
    expect(find.textContaining('9 % melebihi batas IFRA'), findsOneWidget);
  });

  testWidgets('order dialog follows the concentration that is typed', (tester) async {
    final backend = FakeBackend();
    final f = Formulation(
      id: 1,
      name: 'F',
      totalSolventFraction: 0.9,
      engineVersion: '2.1.0',
      createdAt: DateTime(2026),
      // 18 % fragrance, 1.2 % coumarin: inside the 1.5 % limit.
      components: [
        for (final (id, name, mass) in [(1, 'Limonene', 0.168), (5, 'Coumarin', 0.012)])
          ComponentResult.fromJson({
            'material_id': id, 'name': name, 'is_solvent': false, 'role': 'top', 'target_weight': 1.0,
            'physical_state': 'liquid', 'mole_fraction': 0.05, 'gamma': 1.0, 'odor_value': 10.0,
            'mass_fraction': mass, 'mass_gram': 1.0, 'volume_ml': 1.0,
          }),
      ],
    );
    final customer = Customer.fromJson({'id': 1, 'name': 'Sari', 'created_at': '2026-12-01T00:00:00'});
    await _pump(
      tester,
      backend,
      Scaffold(
        body: Builder(
          builder: (context) => TextButton(
            onPressed: () => showCreateOrderDialog(context, customer: customer, formulation: f),
            child: const Text('buka'),
          ),
        ),
      ),
      const Size(390, 700),
    );
    await tester.tap(find.text('buka'));
    await tester.pumpAndSettle();
    expect(find.textContaining('melebihi batas IFRA'), findsNothing);

    await tester.enterText(find.widgetWithText(TextFormField, 'Konsentrasi'), '25');
    await tester.pumpAndSettle();
    expect(find.textContaining('Coumarin 1,67 % melebihi batas IFRA'), findsOneWidget);
  });

  testWidgets('Lilial: not in the picker or smelling list, old likes do not reach the formula', (tester) async {
    final backend = FakeBackend();
    backend.materials.add(FakeBackend.material(9, 'Lilestralis', 'V', 0.67, cas: '80-54-6'));
    final session = Consultation.fromJson({
      'id': 1, 'customer_id': 1, 'brief': 'manis', 'tags': <String>[], 'suggested_families': ['V'],
      'consultant': null, 'created_at': '2026-12-01T00:00:00',
      'ratings': [
        for (final id in [1, 9]) {'material_id': id, 'liked': true, 'score': 5, 'note': null},
      ],
    });
    await _pump(tester, backend, SmellingPage(session: session), const Size(1280, 900));
    expect(find.text('Vanillin'), findsOneWidget);
    expect(find.text('Lilestralis'), findsNothing);
    expect(find.text('1 bahan disukai'), findsOneWidget); // Limonene only
    await tester.tap(find.text('Bahan lain'));
    await tester.pumpAndSettle();
    expect(find.text('Iso E Super'), findsOneWidget);
    expect(find.text('Lilestralis'), findsNothing);
  });

  testWidgets('Lilial stays in the catalogue, marked as prohibited', (tester) async {
    final backend = FakeBackend();
    backend.materials.add(FakeBackend.material(9, 'Lilestralis', 'V', 0.67, cas: '80-54-6'));
    await _pump(tester, backend, const CatalogPage(), const Size(1280, 900));
    expect(find.text('Lilestralis'), findsOneWidget);
    expect(find.text('Dilarang'), findsOneWidget);
  });
}
