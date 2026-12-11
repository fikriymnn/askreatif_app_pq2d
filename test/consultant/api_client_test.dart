import 'dart:convert';

import 'package:askreatif_app/consultant/api/api_client.dart';
import 'package:askreatif_app/consultant/api/models.dart';
import 'package:flutter_test/flutter_test.dart';
import 'package:http/http.dart' as http;
import 'package:http/testing.dart';

import 'fake_api.dart';

void main() {
  group('normalizeBaseUrl', () {
    test('adds scheme and strips slashes and /api/v1', () {
      expect(ApiClient.normalizeBaseUrl('localhost:8000/'), 'http://localhost:8000');
      expect(ApiClient.normalizeBaseUrl(' https://x.id/api/v1/ '), 'https://x.id');
      expect(ApiClient.normalizeBaseUrl('http://10.0.2.2:8000'), 'http://10.0.2.2:8000');
    });
  });

  group('describeError', () {
    test('uses FastAPI string detail', () {
      expect(
        ApiClient.describeError(409, {'detail': 'cannot change status from ready to paid'}),
        'Tidak bisa diproses: cannot change status from ready to paid',
      );
    });

    test('joins validation errors without the body prefix', () {
      final msg = ApiClient.describeError(422, {
        'detail': [
          {'loc': ['body', 'concentration_pct'], 'msg': 'Input should be less than 100'},
        ],
      });
      expect(msg, 'Input belum valid: concentration_pct: Input should be less than 100');
    });
  });

  test('parses materials and families from the API', () async {
    final api = ApiClient('localhost:8000', httpClient: FakeBackend().client);
    final mats = await api.materials();
    expect(mats.map((m) => m.name), contains('Vanillin'));
    final vanillin = mats.firstWhere((m) => m.name == 'Vanillin');
    expect(vanillin.isSolid, isTrue);
    expect(vanillin.densityGMl, isNull);
    expect(vanillin.effectiveRole, NoteRole.heart); // 0.016 Pa
    expect((await api.families()).first.code, 'C');
  });

  test('solve sends the v2 request and parses the result', () async {
    final backend = FakeBackend();
    final api = ApiClient('http://localhost:8000', httpClient: backend.client);
    final res = await api.solve(const SolveRequest(
      fragranceIds: [1, 3],
      solvents: [SolventPart(4)],
      concentrationPct: 18,
      volumeMl: 50,
      roles: {3: NoteRole.base},
      roleWeights: {NoteRole.top: 2, NoteRole.heart: 1, NoteRole.base: 1},
    ));
    final sent = jsonDecode(backend.requests.last.body) as Map<String, dynamic>;
    expect(backend.requests.last.url.toString(), 'http://localhost:8000/api/v1/calc/solve');
    expect(sent['roles'], {'3': 'base'});
    expect(sent['role_weights'], {'top': 2.0, 'heart': 1.0, 'base': 1.0});
    expect(sent.containsKey('total_solvent_fraction'), isFalse);
    expect(res.fragrances, hasLength(2));
    expect(res.solvents.single.name, 'Ethanol');
    expect(res.dryDown[1].dominant, 'Iso E Super');
    expect(res.warnings.single, contains('Vanillin'));
  });

  test('network failure becomes a readable ApiException', () async {
    final api = ApiClient('http://nowhere:1', httpClient: MockClient((_) async => throw http.ClientException('refused')));
    expect(
      () => api.families(),
      throwsA(isA<ApiException>().having((e) => e.message, 'message', contains('Tidak bisa terhubung'))),
    );
  });

  test('missing feedback returns null instead of throwing', () async {
    final api = ApiClient(
      'http://x',
      httpClient: MockClient((_) async => http.Response('{"detail":"no feedback yet"}', 404)),
    );
    expect(await api.feedback(1), isNull);
  });

  test('order status transitions mirror the backend', () {
    expect(OrderStatus.pending.next, [OrderStatus.paid, OrderStatus.cancelled]);
    expect(OrderStatus.macerating.next, [OrderStatus.ready]);
    expect(OrderStatus.delivered.isOpen, isFalse);
  });
}
