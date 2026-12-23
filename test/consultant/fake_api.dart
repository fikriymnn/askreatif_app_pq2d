import 'dart:convert';

import 'package:http/http.dart' as http;
import 'package:http/testing.dart';

/// In-memory stand-in for the FastAPI backend, enough for widget tests.
class FakeBackend {
  final requests = <http.Request>[];
  final customers = <Map<String, dynamic>>[];
  final consultations = <Map<String, dynamic>>[];
  final orders = <Map<String, dynamic>>[];
  final formulations = <Map<String, dynamic>>[];
  final materialPatches = <Map<String, dynamic>>[];
  final createdMaterials = <Map<String, dynamic>>[];

  static const families = [
    {'code': 'C', 'name': 'Citrus', 'description': 'Segar jeruk', 'source': 'PerfumersWorld ABC'},
    {'code': 'V', 'name': 'Vanilla', 'description': 'Manis vanila', 'source': 'PerfumersWorld ABC'},
    {'code': 'W', 'name': 'Woody', 'description': 'Kayu', 'source': 'PerfumersWorld ABC'},
  ];

  static Map<String, dynamic> material(int id, String name, String? family, double psat,
          {String? cas, bool solvent = false, String state = 'liquid', double? density = 0.9, Map<String, double>? profile}) =>
      {
        'id': id,
        'name': name,
        'cas': cas ?? '0-0-$id',
        'mw': 150.0,
        'psat_pa': psat,
        'odor_threshold_g_m3': 1e-5,
        'density_g_ml': state == 'solid' ? null : density,
        'physical_state': state,
        'unifac_groups': {'CH3': 1},
        'abc_family': family,
        'abc_profile': profile,
        'relative_impact': null,
        'odor_life_hours': null,
        'note_role': null,
        'is_solvent': solvent,
        'in_stock': true,
        'verified': true,
        'sources': {'psat_pa': 'Mata et al. 2006', 'density_g_ml': 'Parchem'},
        'notes': null,
      };

  final materials = [
    material(1, 'Limonene', 'C', 205, cas: '5989-27-5', profile: {'C': 90, 'F': 10}),
    material(2, 'Vanillin', 'V', 0.016, cas: '121-33-5', state: 'solid', profile: {'V': 90, 'D': 10}),
    material(5, 'Coumarin', 'V', 0.13, cas: '91-64-5', state: 'solid', profile: {'V': 70, 'W': 30}),
    material(3, 'Iso E Super', 'W', 0.07, cas: '54464-57-2', profile: {'W': 80, 'X': 20}),
    material(4, 'Ethanol', null, 7270, solvent: true, density: 0.785),
  ];

  /// Iso E Super stuck at its floor, Coumarin offered (checked) instead; no
  /// base note, Coumarin offered as an addition.
  Map<String, dynamic> recommendResult(Map<String, dynamic> body) {
    final ids = (body['fragrance_ids'] as List).cast<int>();
    final byId = {for (final m in materials) m['id'] as int: m};
    Map<String, dynamic> cand(int id, String reason, {Map<String, dynamic>? check}) => {
          'material_id': id,
          'name': byId[id]!['name'],
          'role': 'base',
          'reason': reason,
          'abc_profile': byId[id]!['abc_profile'],
          'similarity': 0.8,
          'in_stock': true,
          'partner_id': null,
          'partner_name': null,
          'check': check,
        };
    return {
      'ov_balance': 0.42,
      'converged': false,
      'materials': [
        for (final id in ids)
          {
            'material_id': id,
            'name': byId[id]!['name'],
            'status': id == 3 ? 'too_strong' : 'ok',
            'message': id == 3 ? 'Sudah di batas bawah tapi baunya masih di atas target.' : 'Sesuai target.',
            'candidates': id == 3
                ? [
                    cand(5, 'Profil mirip (W), 10× lebih lemah.',
                        check: {'ov_balance': 0.91, 'converged': true, 'warnings': [], 'stuck': [], 'improves': true}),
                  ]
                : [],
          },
      ],
      'additions': [
        {'kind': 'role', 'family': null, 'role': 'base', 'message': 'Belum ada base note.', 'candidates': [cand(5, 'Base, profil V/W.')]},
      ],
    };
  }

  Map<String, dynamic> solveResult(Map<String, dynamic> body) {
    final ids = (body['fragrance_ids'] as List).cast<int>();
    final byId = {for (final m in materials) m['id'] as int: m};
    final comps = [
      for (final id in ids)
        {
          'material_id': id,
          'name': byId[id]!['name'],
          'is_solvent': false,
          'role': 'top',
          'target_weight': 2.0,
          'physical_state': byId[id]!['physical_state'],
          'mole_fraction': 0.02,
          'gamma': 1.5,
          'odor_value': 120.0,
          'mass_fraction': 0.09,
          'mass_gram': 3.5,
          'volume_ml': byId[id]!['physical_state'] == 'solid' ? null : 3.9,
        },
      {
        'material_id': 4,
        'name': 'Ethanol',
        'is_solvent': true,
        'role': null,
        'target_weight': null,
        'physical_state': 'liquid',
        'mole_fraction': 0.96,
        'gamma': 1.0,
        'odor_value': 2300.0,
        'mass_fraction': 0.82,
        'mass_gram': 33.0,
        'volume_ml': 42.0,
      },
    ];
    return {
      'components': comps,
      'ov_balance': 0.04,
      'converged': true,
      'iterations': 12,
      'total_solvent_fraction': 0.96,
      'concentration_pct': body['concentration_pct'] ?? 18.0,
      'batch_gram': 40.0,
      'volume_ml': body['volume_ml'] ?? 50.0,
      'mixture_density_g_ml': 0.81,
      'solvent_dominates': true,
      'suggested_solvent_fraction': 0.3,
      'headspace_abc': {'C': 55.0, 'W': 40.0, 'F': 5.0},
      'dry_down': [
        {
          't_seconds': 0,
          'label': '0 min',
          'remaining_mass_pct': 100.0,
          'odor_values': {'Limonene': 120.0, 'Iso E Super': 100.0, 'Ethanol': 2300.0},
          'dominant': 'Ethanol',
          'ov_balance': 0.1,
          'headspace_abc': {'C': 55.0, 'W': 40.0, 'F': 5.0},
        },
        {
          't_seconds': 900,
          'label': '15 min',
          'remaining_mass_pct': 18.0,
          'odor_values': {'Limonene': 80.0, 'Iso E Super': 400.0, 'Ethanol': 0.1},
          'dominant': 'Iso E Super',
          'ov_balance': 0.9,
          'headspace_abc': {'W': 80.0, 'C': 15.0, 'F': 5.0},
        },
      ],
      'warnings': ['Bahan padat ditimbang (gram), bukan diukur ml: Vanillin.'],
      'engine_version': '2.0.0',
    };
  }

  late final client = MockClient((req) async {
    requests.add(req);
    final path = req.url.path.replaceFirst('/api/v1', '');
    final body = req.body.isEmpty ? null : jsonDecode(req.body);
    http.Response ok(Object data, [int code = 200]) => http.Response(
          jsonEncode(data),
          code,
          headers: {'content-type': 'application/json; charset=utf-8'},
        );
    final now = DateTime(2026, 12, 11).toIso8601String();
    if (req.method == 'GET' && path == '/unifac/groups') {
      return ok([
        {'name': 'CH3', 'main_group': 'CH2', 'r': 0.9011, 'q': 0.848, 'mw': 15.035},
        {'name': 'CH2', 'main_group': 'CH2', 'r': 0.6744, 'q': 0.54, 'mw': 14.027},
        {'name': 'OH', 'main_group': 'OH', 'r': 1.0, 'q': 1.2, 'mw': 17.007},
        {'name': 'CH2COO', 'main_group': 'CCOO', 'r': 1.6764, 'q': 1.42, 'mw': 58.036},
      ]);
    }
    if (req.method == 'POST' && path == '/materials') {
      final m = Map<String, dynamic>.from(body as Map);
      createdMaterials.add(Map<String, dynamic>.from(m));
      m['id'] = 100 + createdMaterials.length;
      m.putIfAbsent('sources', () => <String, dynamic>{});
      materials.add(m);
      return ok(m, 201);
    }
    if (req.method == 'PATCH' && path.startsWith('/materials/')) {
      final id = int.parse(path.split('/').last);
      final m = materials.firstWhere((x) => x['id'] == id);
      final changes = Map<String, dynamic>.from(body as Map);
      materialPatches.add(Map<String, dynamic>.from(changes)); // copy: 'sources' is removed below
      final sources = Map<String, dynamic>.from(m['sources'] as Map);
      (changes.remove('sources') as Map? ?? const {}).forEach((k, v) {
        if ((v as String).isEmpty) {
          sources.remove(k);
        } else {
          sources[k as String] = v;
        }
      });
      m
        ..addAll(changes)
        ..['sources'] = sources;
      return ok(m);
    }
    switch ((req.method, path)) {
      case ('GET', '/health'):
        return ok({'status': 'ok'});
      case ('GET', '/abc-families'):
        return ok(families);
      case ('GET', '/materials'):
        return ok(materials);
      case ('GET', '/customers'):
        return ok(customers);
      case ('POST', '/customers'):
        final c = {...(body as Map<String, dynamic>), 'id': customers.length + 1, 'created_at': now};
        customers.add(c);
        return ok(c, 201);
      case ('GET', '/consultations'):
        return ok(consultations);
      case ('POST', '/consultations'):
        final c = {...(body as Map<String, dynamic>), 'id': consultations.length + 1, 'created_at': now, 'ratings': []};
        consultations.add(c);
        return ok(c, 201);
      case ('POST', '/calc/solve'):
        return ok(solveResult(body as Map<String, dynamic>));
      case ('POST', '/calc/recommend'):
        return ok(recommendResult(body as Map<String, dynamic>));
      case ('POST', '/formulations'):
        final r = solveResult(body as Map<String, dynamic>);
        final f = {
          'id': formulations.length + 1,
          'consultation_id': body['consultation_id'],
          'name': body['name'],
          'total_solvent_fraction': r['total_solvent_fraction'],
          'components': r['components'],
          'score': r['ov_balance'],
          'engine_version': '2.0.0',
          'created_at': now,
        };
        formulations.add(f);
        return ok(f, 201);
      case ('GET', '/formulations'):
        return ok(formulations);
      case ('GET', '/orders'):
        return ok(orders);
      case ('POST', '/suggest/families'):
        final brief = ((body as Map)['brief'] as String).toLowerCase();
        if (!brief.contains('manis')) {
          return ok({'families': [], 'avoid': [], 'matched': [], 'negated': [], 'history_sessions': 0});
        }
        return ok({
          'families': [
            {'code': 'V', 'name': 'Vanilla', 'score': 1.0, 'confidence': 1.0, 'reasons': ['“manis” → V Vanilla']},
            {'code': 'W', 'name': 'Woody', 'score': 0.3, 'confidence': 0.3, 'reasons': ['riwayat: 2 sesi']},
          ],
          'avoid': [
            {'code': 'C', 'name': 'Citrus', 'score': -0.6, 'confidence': 0.0, 'reasons': ['“asam” dihindari → C']},
          ],
          'matched': ['manis'],
          'negated': [],
          'history_sessions': 2,
        });
      case ('GET', '/suggest/materials'):
        return ok([
          {'material_id': 5, 'name': 'Coumarin', 'abc_family': 'V', 'in_stock': true, 'liked': 3, 'disliked': 1, 'avg_score': 4.5, 'rank': 0.67},
          {'material_id': 2, 'name': 'Vanillin', 'abc_family': 'V', 'in_stock': true, 'liked': 1, 'disliked': 2, 'avg_score': 2.5, 'rank': 0.4},
        ]);
      case ('GET', '/stats'):
        return ok({
          'customers': 3,
          'consultations': 4,
          'formulations': 2,
          'orders_total': 2,
          'orders_by_status': {'pending': 1, 'paid': 0, 'macerating': 1, 'ready': 0, 'delivered': 0, 'cancelled': 0},
          'revenue': 350000.0,
          'consultations_30d': 4,
          'orders_30d': 2,
          'feedback': {'count': 0, 'avg_rating': null, 'avg_longevity': null, 'avg_matches_brief': null, 'would_reorder_pct': null},
          'top_materials': [
            {'material_id': 5, 'name': 'Coumarin', 'abc_family': 'V', 'in_stock': true, 'liked': 3, 'disliked': 1, 'avg_score': 4.5, 'rank': 0.67},
          ],
          'families_liked': [{'key': 'V', 'label': 'Vanilla', 'count': 4}],
          'brief_terms': [{'key': 'manis', 'label': 'manis', 'count': 3}],
        });
    }
    final m = RegExp(r'^/customers/(\d+)$').firstMatch(path);
    if (req.method == 'GET' && m != null) {
      return ok(customers.firstWhere((c) => c['id'] == int.parse(m.group(1)!)));
    }
    return http.Response(jsonEncode({'detail': 'not found: ${req.method} $path'}), 404);
  });
}
