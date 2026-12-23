import 'dart:convert';

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/compound_sync.dart';
import 'package:askreatif_app/consultant/api/api_client.dart';
import 'package:askreatif_app/consultant/api/models.dart';
import 'package:askreatif_app/formulation_engine.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:http/http.dart' as http;
import 'package:http/testing.dart';
import 'package:shared_preferences/shared_preferences.dart';

Map<String, dynamic> _material(int id, String name, double psat, Map<String, int> groups,
        {Map<String, double>? profile, bool solvent = false}) =>
    {
      'id': id,
      'name': name,
      'mw': 136.23,
      'psat_pa': psat,
      'odor_threshold_g_m3': 2.45e-3,
      'unifac_groups': groups,
      'abc_family': 'C',
      'abc_profile': profile,
      'is_solvent': solvent,
      'in_stock': true,
      'verified': true,
      'sources': <String, String>{},
    };

final _server = [
  _material(1, 'Limonene', 300, {'CH3': 2, 'CH2': 3, 'CH': 1, 'CH2=C': 1, 'CH=C': 1}, profile: {'C': 70, 'W': 30}),
  _material(2, 'Musk Baru', 0.01, {'CH2': 14, 'CH2COO': 1}, profile: {'X': 100}),
  _material(3, 'Aneh', 1, {'XYZ': 1}),
];

ApiClient _client({bool offline = false}) => ApiClient(
      'http://server.test',
      httpClient: MockClient((req) async {
        if (offline) throw http.ClientException('no route');
        expect(req.url.path, '/api/v1/materials');
        return http.Response(jsonEncode(_server), 200, headers: {'content-type': 'application/json'});
      }),
    );

void main() {
  setUp(() {
    SharedPreferences.setMockInitialValues({});
    CompoundCatalog.instance.reset();
  });
  tearDown(() => CompoundCatalog.instance.reset());

  Compound byName(String n) => compounds.firstWhere((c) => c.name == n);

  test('server catalogue replaces built-in data by name and keeps the rest', () async {
    expect(byName('Limonene').psat, 205);
    final ok = await CompoundCatalog.instance.refresh(client: _client());
    expect(ok, isTrue);

    final st = CompoundCatalog.instance.status.value;
    expect(st.source, CatalogSource.server);
    expect(st.skipped, ['Aneh']); // unknown UNIFAC group: never half-used
    expect(byName('Limonene').psat, 300);
    expect(byName('Musk Baru').groups, {'CH2': 14, 'CH2COO': 1});
    expect(compounds.any((c) => c.name == 'Aneh'), isFalse);
    expect(byName('Vanillin').psat, 0.016); // built-in compound the server lacks stays
    expect(compounds.length, builtinCompounds.length + 1);

    expect(abcProfileOf('Limonene'), {'C': 70, 'W': 30}); // consultant edit wins
    expect(abcProfileOf('Vanillin'), abcProfiles['Vanillin']);
  });

  test('a saved copy is used when the app starts offline', () async {
    await CompoundCatalog.instance.refresh(client: _client());
    CompoundCatalog.instance.reset();
    expect(byName('Limonene').psat, 205);

    await CompoundCatalog.instance.loadCache();
    expect(CompoundCatalog.instance.status.value.source, CatalogSource.cache);
    expect(byName('Limonene').psat, 300);
    expect(abcProfileOf('Musk Baru'), {'X': 100});

    final ok = await CompoundCatalog.instance.refresh(client: _client(offline: true));
    expect(ok, isFalse);
    final st = CompoundCatalog.instance.status.value;
    expect(st.source, CatalogSource.cache); // data kept
    expect(st.error, isNotNull);
    expect(st.syncing, isFalse);
    expect(byName('Limonene').psat, 300);
  });

  test('offline with no saved copy keeps the built-in list', () async {
    final ok = await CompoundCatalog.instance.refresh(client: _client(offline: true));
    expect(ok, isFalse);
    expect(CompoundCatalog.instance.status.value.source, CatalogSource.builtin);
    expect(compounds, hasLength(builtinCompounds.length));
    expect(byName('Limonene').psat, 205);
  });

  test('density from the server is used and survives the saved copy', () {
    final m = {..._material(9, 'Limonene', 300, {'CH3': 1}), 'density_g_ml': 0.777};
    final (ok, _) = entriesFromIngredients([Ingredient.fromJson(m)]);
    expect(densityForCompound(ok.single.compound), 0.777);
    final copy = CatalogEntry.fromJson(jsonDecode(jsonEncode(ok.single.toJson())) as Map<String, dynamic>);
    expect(densityForCompound(copy.compound), 0.777);
    final (solid, _) = entriesFromIngredients([
      Ingredient.fromJson({...m, 'name': 'Padat', 'physical_state': 'solid'}),
    ]);
    expect(densityForCompound(solid.single.compound), isNull);
  });
}
