import 'package:askreatif_app/consultant/api/api_client.dart';
import 'package:askreatif_app/consultant/api/models.dart';
import 'package:askreatif_app/consultant/controller.dart';
import 'package:askreatif_app/consultant/consultant_scope.dart';
import 'package:askreatif_app/consultant/pages/consultant_shell.dart';
import 'package:askreatif_app/consultant/pages/formula_page.dart';
import 'package:askreatif_app/consultant/pages/material_edit_page.dart';
import 'package:askreatif_app/consultant/pages/new_session_page.dart';
import 'package:askreatif_app/consultant/theme.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:material_ui/material_ui.dart';

import 'fake_api.dart';

Future<(FakeBackend, ConsultantController)> _pumpShell(WidgetTester tester, Size size) async {
  tester.view.physicalSize = size;
  tester.view.devicePixelRatio = 1;
  addTearDown(tester.view.reset);
  final backend = FakeBackend();
  final controller = ConsultantController(
    clientFactory: (url) => ApiClient(url, httpClient: backend.client),
  );
  addTearDown(controller.dispose);
  await tester.pumpWidget(MaterialApp(home: ConsultantShell(controller: controller)));
  await tester.pumpAndSettle();
  return (backend, controller);
}

void main() {
  testWidgets('phone: empty sessions, then catalogue lists materials', (tester) async {
    await _pumpShell(tester, const Size(390, 844));
    expect(find.text('Belum ada sesi'), findsOneWidget);
    expect(find.byType(NavigationBar), findsOneWidget);

    await tester.tap(find.text('Katalog'));
    await tester.pumpAndSettle();
    expect(find.text('Limonene'), findsOneWidget);
    expect(find.text('Ethanol'), findsNothing); // solvents behind the chip

    await tester.ensureVisible(find.text('V Vanilla'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('V Vanilla'));
    await tester.pumpAndSettle();
    expect(find.text('Vanillin'), findsOneWidget);
    expect(find.text('Limonene'), findsNothing);

    // A family chip also finds materials where it is only a secondary facet.
    await tester.ensureVisible(find.text('W Woody'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('W Woody'));
    await tester.pumpAndSettle();
    expect(find.text('Iso E Super'), findsOneWidget);
    expect(find.text('Coumarin'), findsOneWidget); // W 30 %
    expect(find.text('Vanillin'), findsNothing);
  });

  testWidgets('tablet uses a navigation rail', (tester) async {
    await _pumpShell(tester, const Size(1280, 800));
    expect(find.byType(NavigationRail), findsOneWidget);
    expect(find.byType(NavigationBar), findsNothing);
  });

  testWidgets('material detail shows the cited source', (tester) async {
    await _pumpShell(tester, const Size(1280, 800));
    await tester.tap(find.text('Katalog').last);
    await tester.pumpAndSettle();
    await tester.tap(find.text('Limonene'));
    await tester.pumpAndSettle();
    expect(find.text('Mata et al. 2006'), findsOneWidget);
    expect(find.text('Parchem'), findsOneWidget);
  });

  testWidgets('edit material: new value needs a source, profile saved normalised', (tester) async {
    final (backend, controller) = await _pumpShell(tester, const Size(1280, 1500));
    await tester.tap(find.text('Katalog').last);
    await tester.pumpAndSettle();
    await tester.tap(find.text('Limonene'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('Edit data'));
    await tester.pumpAndSettle();
    expect(find.text('Edit Limonene'), findsOneWidget);

    // A new Psat clears the old citation and needs a new one.
    await tester.enterText(find.byKey(const Key('edit-psat_pa')), '210');
    await tester.pump();
    expect(find.text('Sumber nilai baru (wajib)'), findsOneWidget);
    await _revealInEditor(tester, find.text('Simpan perubahan'));
    await tester.tap(find.text('Simpan perubahan'));
    await tester.pumpAndSettle();
    expect(find.text('Nilai baru harus diberi sumber'), findsOneWidget);
    expect(backend.materialPatches, isEmpty);
    await tester.enterText(find.byKey(const Key('edit-src-psat_pa')), 'Uji lab ASKREATIF 2026');

    // Add a woody facet to the profile; its source is filled in.
    await _revealInEditor(tester, find.byKey(const Key('edit-add-family')));
    await tester.tap(find.byKey(const Key('edit-add-family')));
    await tester.pumpAndSettle();
    await tester.tap(find.text('W Woody').last);
    await tester.pumpAndSettle();
    expect(find.byKey(const Key('profile-row-W')), findsOneWidget);
    expect(find.textContaining('dinormalisasi ke 100'), findsOneWidget); // 90 + 10 + 10

    await _revealInEditor(tester, find.text('Simpan perubahan'));
    await tester.tap(find.text('Simpan perubahan'));
    await tester.pumpAndSettle();
    expect(backend.materialPatches, hasLength(1));
    final patch = backend.materialPatches.single;
    expect(patch['psat_pa'], 210);
    expect(patch['abc_profile'], {'C': 90, 'F': 10, 'W': 10});
    expect(patch.containsKey('odor_threshold_g_m3'), isFalse); // unchanged fields are not sent
    final sources = patch['sources'] as Map;
    expect(sources['psat_pa'], 'Uji lab ASKREATIF 2026');
    expect(sources['abc_profile'], startsWith('Penilaian ulang oleh'));
    expect(sources.containsKey('density_g_ml'), isFalse);

    expect(find.text('Data Limonene disimpan'), findsOneWidget);
    expect(controller.materials.firstWhere((m) => m.name == 'Limonene').psatPa, 210);
  });

  testWidgets('new material: groups give the molar mass, sources required, name unique', (tester) async {
    final (backend, controller) = await _pumpShell(tester, const Size(1280, 1800));
    await tester.tap(find.text('Katalog').last);
    await tester.pumpAndSettle();
    await tester.tap(find.byKey(const Key('catalog-add')));
    await tester.pumpAndSettle();
    expect(find.text('Bahan baru'), findsOneWidget);

    await tester.enterText(find.byKey(const Key('new-name')), 'limonene'); // already in the catalogue
    for (final g in ['CH3', 'OH']) {
      await _revealInEditor(tester, find.byKey(const Key('group-add')));
      await tester.tap(find.byKey(const Key('group-add')));
      await tester.pumpAndSettle();
      await tester.tap(find.text(g).last);
      await tester.pumpAndSettle();
    }
    expect(find.byKey(const Key('group-row-CH3')), findsOneWidget);
    expect(find.textContaining('Dari gugus: '), findsOneWidget);
    await tester.tap(find.byKey(const Key('mw-from-groups')));
    await tester.pump();

    await tester.enterText(find.byKey(const Key('edit-psat_pa')), '100');
    await tester.enterText(find.byKey(const Key('edit-src-psat_pa')), 'Uji lab');
    await tester.enterText(find.byKey(const Key('edit-odor_threshold_g_m3')), '0,001');
    await tester.pump();

    await _revealInEditor(tester, find.byKey(const Key('edit-add-family')));
    await tester.tap(find.byKey(const Key('edit-add-family')));
    await tester.pumpAndSettle();
    await tester.tap(find.text('W Woody').last);
    await tester.pumpAndSettle();

    await _revealInEditor(tester, find.text('Tambahkan bahan'));
    await tester.tap(find.text('Tambahkan bahan'));
    await tester.pumpAndSettle();
    expect(backend.createdMaterials, isEmpty);
    // The page is a lazy list: bring each field back before reading its error.
    await _revealInEditor(tester, find.byKey(const Key('new-name')));
    expect(find.text('Nama sudah ada di katalog'), findsOneWidget);
    await tester.enterText(find.byKey(const Key('new-name')), 'Alkohol Uji');
    await _revealInEditor(tester, find.byKey(const Key('edit-src-odor_threshold_g_m3')));
    expect(find.text('Nilai baru harus diberi sumber'), findsOneWidget); // threshold without source
    await tester.enterText(find.byKey(const Key('edit-src-odor_threshold_g_m3')), 'Uji panel');
    await _revealInEditor(tester, find.text('Tambahkan bahan'));
    await tester.tap(find.text('Tambahkan bahan'));
    await tester.pumpAndSettle();

    expect(backend.createdMaterials, hasLength(1));
    final body = backend.createdMaterials.single;
    expect(body['name'], 'Alkohol Uji');
    expect(body['unifac_groups'], {'CH3': 1, 'OH': 1});
    expect(body['mw'], closeTo(32.042, 1e-9));
    expect(body['psat_pa'], 100);
    expect(body['odor_threshold_g_m3'], 0.001);
    expect(body['abc_profile'], {'W': 10});
    expect(body['is_solvent'], isFalse);
    final sources = body['sources'] as Map;
    expect(sources['mw'], 'Dihitung dari gugus UNIFAC');
    expect(sources['psat_pa'], 'Uji lab');
    expect(sources['odor_threshold_g_m3'], 'Uji panel');
    expect(sources['abc_profile'], startsWith('Penilaian awal oleh'));

    expect(find.text('Bahan Alkohol Uji ditambahkan'), findsOneWidget);
    expect(controller.materials.any((m) => m.name == 'Alkohol Uji'), isTrue);
  });

  testWidgets('edit material: leaving with unsaved changes asks first', (tester) async {
    final (backend, _) = await _pumpShell(tester, const Size(1280, 1500));
    await tester.tap(find.text('Katalog').last);
    await tester.pumpAndSettle();
    await tester.tap(find.text('Vanillin'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('Edit data'));
    await tester.pumpAndSettle();

    await _revealInEditor(tester, find.text('Stok tersedia'));
    await tester.tap(find.text('Stok tersedia'));
    await tester.pumpAndSettle();
    await tester.pageBack();
    await tester.pumpAndSettle();
    expect(find.text('Buang perubahan?'), findsOneWidget);
    await tester.tap(find.text('Buang'));
    await tester.pumpAndSettle();
    expect(find.text('Edit Vanillin'), findsNothing);
    expect(backend.materialPatches, isEmpty);
  });

  testWidgets('new session creates customer and consultation', (tester) async {
    final (backend, _) = await _pumpShell(tester, const Size(1280, 900));
    await tester.tap(find.text('Sesi baru'));
    await tester.pumpAndSettle();
    expect(find.byType(NewSessionPage), findsOneWidget);

    // Fill the fields through their controllers (no test keyboard needed).
    final name = find.byKey(const Key('session-name'));
    final brief = find.byKey(const Key('session-brief'));
    expect(name, findsOneWidget);
    expect(brief, findsOneWidget);
    tester.widget<TextFormField>(name).controller!.text = 'Rina';
    tester.widget<TextFormField>(brief).controller!.text = 'manis dan elegan';
    await tester.pump();
    await tester.ensureVisible(find.text('V Vanilla'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('V Vanilla'));
    await tester.pump();
    await tester.tap(find.text('Mulai mencium bahan'));
    await tester.pumpAndSettle();

    expect(backend.customers.single['name'], 'Rina');
    expect(backend.consultations.single['brief'], 'manis dan elegan');
    expect(backend.consultations.single['suggested_families'], ['V']);
    expect(find.text('Cium bahan'), findsOneWidget);
    expect(find.text('Vanillin'), findsOneWidget);
  });

  testWidgets('settings: connection test reports success', (tester) async {
    await _pumpShell(tester, const Size(1280, 800));
    await tester.tap(find.text('Pengaturan').last);
    await tester.pumpAndSettle();
    expect(find.text('http://localhost:8000'), findsOneWidget);
    await tester.tap(find.text('Tes koneksi'));
    await tester.pumpAndSettle();
    expect(find.text('Terhubung ke http://localhost:8000'), findsOneWidget);
  });

  // Phone width with a tall viewport so the whole one-column page is built
  // (the ABC headspace, recommendation and safety cards made the results longer).
  for (final size in const [Size(390, 4200), Size(1280, 900)]) {
    testWidgets('formula: compute, recipe and save (${size.width.toInt()} px)', (tester) async {
      final backend = await _pumpFormula(tester, size);
      await tester.scrollUntilVisible(find.text('Belum dihitung'), 300, scrollable: find.byType(Scrollable).first);
      expect(find.text('Belum dihitung'), findsOneWidget);

      await tester.ensureVisible(find.text('Hitung komposisi'));
      await tester.pumpAndSettle();
      await tester.tap(find.text('Hitung komposisi'));
      await tester.pumpAndSettle();

      final sent = backend.requests.lastWhere((r) => r.url.path.endsWith('/calc/solve')).body;
      expect(sent, contains('"concentration_pct":18'));
      expect(sent, contains('"volume_ml":50'));
      expect(find.text('Resep'), findsOneWidget);
      expect(find.text('timbang'), findsOneWidget); // Vanillin is solid
      expect(find.textContaining('Bahan padat ditimbang'), findsOneWidget);
      expect(find.text('Perkiraan dry-down'), findsOneWidget);
      expect(find.text('Seimbang'), findsOneWidget);

      // Changing an input marks the result stale.
      // Results auto-scrolled into view; the inputs are above, maybe unbuilt.
      await _reveal(tester, find.text('EDT 10%'));
      await tester.tap(find.text('EDT 10%'));
      await tester.pump();
      expect(find.textContaining('Input berubah'), findsOneWidget);
      await _reveal(tester, find.text('Hitung ulang'));
      await tester.tap(find.text('Hitung ulang'));
      await tester.pumpAndSettle();
      expect(find.textContaining('Input berubah'), findsNothing);

      await _reveal(tester, find.text('Simpan formula'));
      await tester.tap(find.text('Simpan formula'));
      await tester.pumpAndSettle();
      await tester.tap(find.widgetWithText(FilledButton, 'Simpan'));
      await tester.pumpAndSettle();
      expect(backend.formulations, hasLength(1));
      expect(backend.formulations.single['components'], hasLength(4));
      expect(find.textContaining('Tersimpan'), findsOneWidget);

      // ABC headspace profile, now and after 15 minutes.
      await _reveal(tester, find.text('Profil aroma ABC'));
      expect(find.text('55 %'), findsOneWidget);
      final later = find.widgetWithText(ChoiceChip, '15 min');
      await _reveal(tester, later);
      await tester.tap(later);
      await tester.pumpAndSettle();
      expect(find.text('80 %'), findsOneWidget);
    });
  }

  testWidgets('formula: batch size in grams is sent as grams, the order stays in ml', (tester) async {
    final backend = await _pumpFormula(
      tester,
      const Size(1280, 2400),
      customer: Customer(id: 1, name: 'Rina', createdAt: DateTime(2026)),
    );
    await tester.tap(find.text('g'));
    await tester.pumpAndSettle();
    expect(find.text('100 g'), findsOneWidget);
    expect(find.text('100 ml'), findsNothing);
    await tester.tap(find.text('100 g'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('Hitung komposisi'));
    await tester.pumpAndSettle();

    final sent = backend.requests.lastWhere((r) => r.url.path.endsWith('/calc/solve')).body;
    expect(sent, contains('"batch_gram":100'));
    expect(sent, isNot(contains('volume_ml')));
    expect(find.text('sekitar 50,0 ml'), findsOneWidget);

    // 100 g is about 50 ml here: the order gets the volume, not "100".
    await _reveal(tester, find.text('Simpan formula'));
    await tester.tap(find.text('Simpan formula'));
    await tester.pumpAndSettle();
    await tester.tap(find.widgetWithText(FilledButton, 'Simpan'));
    await tester.pumpAndSettle();
    await tester.pump(const Duration(seconds: 10)); // the "disimpan" message covers the button
    await tester.pumpAndSettle();
    await _reveal(tester, find.text('Buat order'));
    await tester.tap(find.text('Buat order'));
    await tester.pumpAndSettle();
    expect(tester.widget<TextField>(find.widgetWithText(TextField, 'Volume')).controller!.text, '50');
    await tester.tap(find.text('Batal'));
    await tester.pumpAndSettle();

    // Same number, other unit: a different batch, so the result is stale.
    await tester.tap(find.text('ml').first);
    await tester.pumpAndSettle();
    expect(find.textContaining('Input berubah'), findsOneWidget);
    expect(find.text('sekitar 50,0 ml'), findsOneWidget);
  });

  testWidgets('formula: quick adjustments recompute with new targets', (tester) async {
    final backend = await _pumpFormula(tester, const Size(1280, 1600));
    await tester.tap(find.text('Hitung komposisi'));
    await tester.pumpAndSettle();
    String lastSolve() => backend.requests.lastWhere((r) => r.url.path.endsWith('/calc/solve')).body;
    final before = backend.requests.length;

    await tester.ensureVisible(find.text('Lebih segar'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('Lebih segar'));
    await tester.pumpAndSettle();
    expect(backend.requests.length, greaterThan(before)); // recomputed by itself
    expect(lastSolve(), contains('"role_weights":{"top":2.5'));

    // Iso E Super is 80 % woody: its target goes up by 1 + 0.25 · 0.8.
    await tester.ensureVisible(find.byKey(const Key('adjust-more-W')));
    await tester.pumpAndSettle();
    await tester.tap(find.byKey(const Key('adjust-more-W')));
    await tester.pumpAndSettle();
    expect(lastSolve(), contains('"material_weights":{"3":1.2}'));

    await tester.ensureVisible(find.text('Reset'));
    await tester.pumpAndSettle();
    await tester.tap(find.text('Reset'));
    await tester.pumpAndSettle();
    expect(lastSolve(), isNot(contains('material_weights')));
    expect(lastSolve(), contains('"role_weights":{"top":2.0'));
  });

  testWidgets('formula: recommendations only on request; swap waits for recompute', (tester) async {
    final backend = await _pumpFormula(tester, const Size(1280, 2400));
    await tester.tap(find.text('Hitung komposisi'));
    await tester.pumpAndSettle();
    bool asked() => backend.requests.any((r) => r.url.path.endsWith('/calc/recommend'));
    expect(asked(), isFalse); // never automatic
    final solves = backend.requests.where((r) => r.url.path.endsWith('/calc/solve')).length;

    await _reveal(tester, find.text('Cari rekomendasi'));
    await tester.tap(find.text('Cari rekomendasi'));
    await tester.pumpAndSettle();
    expect(asked(), isTrue);
    expect(find.text('Terlalu kuat'), findsOneWidget);
    expect(find.textContaining('Setelah ditukar: S 0,91'), findsOneWidget);

    await _reveal(tester, find.text('Ganti'));
    await tester.tap(find.text('Ganti'));
    await tester.pumpAndSettle();
    // Not recomputed, not saved; old advice cleared.
    expect(backend.requests.where((r) => r.url.path.endsWith('/calc/solve')).length, solves);
    expect(backend.formulations, isEmpty);
    expect(find.text('Terlalu kuat'), findsNothing);

    await _reveal(tester, find.text('Hitung ulang'));
    await tester.tap(find.text('Hitung ulang'));
    await tester.pumpAndSettle();
    final sent = backend.requests.lastWhere((r) => r.url.path.endsWith('/calc/solve')).body;
    expect(sent, contains('"fragrance_ids":[1,2,5]'));
  });

  testWidgets('formula: role override is sent to the solver', (tester) async {
    final backend = await _pumpFormula(tester, const Size(1280, 900));
    await tester.tap(find.text('Top (auto)').first); // Limonene
    await tester.pumpAndSettle();
    await tester.tap(find.text('Base').last);
    await tester.pumpAndSettle();
    await tester.tap(find.text('Hitung komposisi'));
    await tester.pumpAndSettle();
    final sent = backend.requests.lastWhere((r) => r.url.path.endsWith('/calc/solve')).body;
    expect(sent, contains('"roles":{"1":"base"}'));
  });

  testWidgets('brief suggestions pre-select families until the consultant picks', (tester) async {
    await _pumpShell(tester, const Size(1280, 900));
    await tester.tap(find.text('Sesi baru'));
    await tester.pumpAndSettle();

    await tester.enterText(find.byKey(const Key('session-brief')), 'manis dan elegan');
    await tester.pump(const Duration(milliseconds: 500)); // debounce
    await tester.pumpAndSettle();

    expect(find.text('Saran dari brief'), findsOneWidget);
    expect(find.text('belajar dari 2 sesi'), findsOneWidget);
    expect(find.textContaining('Dihindari: C Citrus'), findsOneWidget);
    FilterChip chip(String label) => tester.widget<FilterChip>(find.widgetWithText(FilterChip, label));
    expect(chip('V Vanilla').selected, isTrue); // confidence 1.0
    expect(chip('W Woody').selected, isFalse); // confidence 0.3 < 0.5
    expect(find.textContaining('dipilih otomatis dari brief'), findsOneWidget);

    // A manual pick wins over later suggestions.
    await tester.tap(find.widgetWithText(FilterChip, 'W Woody'));
    await tester.pump();
    await tester.enterText(find.byKey(const Key('session-brief')), 'manis sekali');
    await tester.pump(const Duration(milliseconds: 500));
    await tester.pumpAndSettle();
    expect(chip('W Woody').selected, isTrue);
    expect(find.text('Pakai saran'), findsOneWidget);

    await tester.tap(find.text('Pakai saran'));
    await tester.pump();
    expect(chip('W Woody').selected, isFalse);
    expect(chip('V Vanilla').selected, isTrue);
  });

  testWidgets('smelling page lists liked materials first with history', (tester) async {
    await _pumpShell(tester, const Size(1280, 900));
    await tester.tap(find.text('Sesi baru'));
    await tester.pumpAndSettle();
    tester.widget<TextFormField>(find.byKey(const Key('session-name'))).controller!.text = 'Ani';
    tester.widget<TextFormField>(find.byKey(const Key('session-brief'))).controller!.text = 'lembut';
    await tester.tap(find.widgetWithText(FilterChip, 'V Vanilla'));
    await tester.pump();
    await tester.tap(find.text('Mulai mencium bahan'));
    await tester.pumpAndSettle();

    expect(find.text('disukai 3 dari 4 sesi'), findsOneWidget);
    final coumarin = tester.getTopLeft(find.text('Coumarin'));
    final vanillin = tester.getTopLeft(find.text('Vanillin'));
    expect(coumarin.dy < vanillin.dy || coumarin.dx < vanillin.dx, isTrue);
  });

  testWidgets('data tab shows the dashboard', (tester) async {
    await _pumpShell(tester, const Size(1280, 900));
    await tester.tap(find.text('Data').last);
    await tester.pumpAndSettle();
    expect(find.text('Bahan paling disukai'), findsOneWidget);
    expect(find.text('Coumarin'), findsOneWidget);
    expect(find.text('Rp 350.000'), findsOneWidget);
    expect(find.text('manis 3'), findsOneWidget);
  });
}

Future<FakeBackend> _pumpFormula(WidgetTester tester, Size size, {Customer? customer}) async {
  tester.view.physicalSize = size;
  tester.view.devicePixelRatio = 1;
  addTearDown(tester.view.reset);
  final backend = FakeBackend();
  final controller = ConsultantController(
    clientFactory: (url) => ApiClient(url, httpClient: backend.client),
  );
  addTearDown(controller.dispose);
  controller.loadReferenceData();
  await tester.pumpWidget(MaterialApp(
    home: ConsultantScope(
      controller: controller,
      child: Theme(
        data: consultantTheme(),
        child: FormulaPage(customer: customer, initialMaterialIds: const [1, 2, 3]),
      ),
    ),
  ));
  await tester.pumpAndSettle();
  return backend;
}

/// Brings [f] on screen in the page's main list, scrolling up or down as
/// needed (ListView only builds children near the viewport).
Future<void> _reveal(WidgetTester tester, Finder f) async {
  final list = find.byType(Scrollable).first;
  for (final delta in const [-300.0, 300.0]) {
    if (f.evaluate().isNotEmpty) break;
    try {
      await tester.scrollUntilVisible(f, delta, scrollable: list, maxScrolls: 40);
    } on StateError {
      // not in this direction
    }
  }
  await tester.ensureVisible(f);
  await tester.pumpAndSettle();
}

/// The editor is a lazy ListView: scroll until [f] is built, then show it.
Future<void> _revealInEditor(WidgetTester tester, Finder f) async {
  final list = find
      .descendant(of: find.byType(MaterialEditPage), matching: find.byType(Scrollable))
      .first;
  for (final delta in const [300.0, -300.0]) {
    if (f.evaluate().isNotEmpty) break;
    try {
      await tester.scrollUntilVisible(f, delta, scrollable: list, maxScrolls: 30);
    } on StateError {
      // not in this direction
    }
  }
  await tester.ensureVisible(f);
  await tester.pumpAndSettle();
}
