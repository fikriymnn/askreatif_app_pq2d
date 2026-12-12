import 'package:askreatif_app/abc_compound_picker.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:material_ui/material_ui.dart';

/// Opens the picker in a tall window and returns a getter for its result.
Future<List<String>? Function()> _open(
  WidgetTester tester, {
  Set<String> already = const {},
  int maxNew = 12,
}) async {
  tester.view.physicalSize = const Size(1200, 2000);
  tester.view.devicePixelRatio = 1;
  addTearDown(tester.view.reset);
  List<String>? result;
  await tester.pumpWidget(MaterialApp(
    home: Builder(
      builder: (context) => Scaffold(
        body: Center(
          child: TextButton(
            onPressed: () async =>
                result = await showAbcCompoundPicker(context, alreadySelected: already, maxNew: maxNew),
            child: const Text('buka'),
          ),
        ),
      ),
    ),
  ));
  await tester.tap(find.text('buka'));
  await tester.pumpAndSettle();
  return () => result;
}

Future<void> _search(WidgetTester tester, String text) async {
  await tester.enterText(find.byType(TextField), text);
  await tester.pumpAndSettle();
}

void main() {
  testWidgets('family chip filters and sorts by that family', (tester) async {
    await _open(tester);
    expect(find.text('Tambah senyawa'), findsOneWidget);

    await tester.tap(find.text('C · Citrus'));
    await tester.pumpAndSettle();
    expect(find.text('Limonene'), findsOneWidget);
    expect(find.text('C 90%'), findsOneWidget);

    // Secondary citrus facets are listed too, largest share first.
    await _search(tester, 'ol');
    expect(find.text('Nerol'), findsOneWidget); // C 40
    expect(find.text('Geraniol'), findsOneWidget); // C 20
    expect(
      tester.getTopLeft(find.text('Nerol')).dy,
      lessThan(tester.getTopLeft(find.text('Geraniol')).dy),
    );

    // No citrus facet → not in the C list; solvents are never offered.
    await _search(tester, 'galax');
    expect(find.text('Tidak ada senyawa yang cocok.'), findsOneWidget);
    await _search(tester, 'ethanol');
    expect(find.text('Tidak ada senyawa yang cocok.'), findsOneWidget);
  });

  testWidgets('picks several, skips ones already in the formula, respects the limit', (tester) async {
    final result = await _open(tester, already: {'Limonene'}, maxNew: 2);

    await _search(tester, 'limonene');
    expect(find.text('Sudah ada di formula'), findsOneWidget);
    await tester.tap(find.text('Limonene'), warnIfMissed: false); // disabled
    await tester.pumpAndSettle();
    expect(find.textContaining('0 dipilih'), findsOneWidget);

    for (final name in ['Nerol', 'Hedione', 'Geraniol']) {
      await _search(tester, name.toLowerCase());
      await tester.tap(find.text(name), warnIfMissed: false); // Geraniol: over the limit of 2
      await tester.pumpAndSettle();
    }
    expect(find.textContaining('batas tercapai'), findsOneWidget);

    await tester.tap(find.text('Tambahkan (2)'));
    await tester.pumpAndSettle();
    expect(result(), ['Nerol', 'Hedione']);
  });
}
