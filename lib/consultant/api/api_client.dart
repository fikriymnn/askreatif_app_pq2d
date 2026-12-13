import 'dart:async';
import 'dart:convert';

import 'package:http/http.dart' as http;

import 'models.dart';

/// Error shown to the consultant. [message] is already in Indonesian.
class ApiException implements Exception {
  const ApiException(this.message, {this.statusCode});

  final String message;
  final int? statusCode;

  bool get isNotFound => statusCode == 404;

  @override
  String toString() => message;
}

/// Thin typed wrapper over the ASKREATIF FastAPI backend (`/api/v1`).
class ApiClient {
  ApiClient(String baseUrl, {http.Client? httpClient, this.timeout = const Duration(seconds: 30)})
      : baseUrl = normalizeBaseUrl(baseUrl),
        _http = httpClient ?? http.Client();

  final String baseUrl;
  final Duration timeout;
  final http.Client _http;

  /// `localhost:8000/` → `http://localhost:8000`
  static String normalizeBaseUrl(String raw) {
    var s = raw.trim();
    if (s.isEmpty) return s;
    if (!s.startsWith('http://') && !s.startsWith('https://')) s = 'http://$s';
    while (s.endsWith('/')) {
      s = s.substring(0, s.length - 1);
    }
    if (s.endsWith('/api/v1')) s = s.substring(0, s.length - '/api/v1'.length);
    return s;
  }

  void close() => _http.close();

  Uri _uri(String path, [Map<String, Object?> query = const {}]) {
    final q = <String, String>{
      for (final e in query.entries)
        if (e.value != null) e.key: '${e.value}',
    };
    final p = path == '/health' ? path : '/api/v1$path';
    return Uri.parse('$baseUrl$p').replace(queryParameters: q.isEmpty ? null : q);
  }

  Future<Object?> _send(String method, Uri uri, [Object? body]) async {
    final req = http.Request(method, uri)..headers['Accept'] = 'application/json';
    if (body != null) {
      req.headers['Content-Type'] = 'application/json';
      req.body = jsonEncode(body);
    }
    final http.Response res;
    try {
      res = await http.Response.fromStream(await _http.send(req).timeout(timeout));
    } on TimeoutException {
      throw const ApiException(
        'Server tidak merespons. Periksa koneksi atau coba lagi sebentar.',
      );
    } on Exception {
      throw ApiException(
        'Tidak bisa terhubung ke server $baseUrl. Pastikan API berjalan dan '
        'alamatnya benar di Pengaturan.',
      );
    }
    final text = utf8.decode(res.bodyBytes);
    final Object? data = text.isEmpty ? null : _tryJson(text);
    if (res.statusCode >= 200 && res.statusCode < 300) return data;
    throw ApiException(describeError(res.statusCode, data), statusCode: res.statusCode);
  }

  static Object? _tryJson(String text) {
    try {
      return jsonDecode(text);
    } on FormatException {
      return text;
    }
  }

  /// Turns FastAPI's `detail` (string or validation list) into one sentence.
  static String describeError(int status, Object? data) {
    final detail = data is Map ? data['detail'] : data;
    String? msg;
    if (detail is String) {
      msg = detail;
    } else if (detail is List && detail.isNotEmpty) {
      msg = detail.map((e) {
        if (e is Map) {
          final loc = (e['loc'] as List?)?.where((p) => p != 'body').join('.') ?? '';
          final m = e['msg'] ?? '';
          return loc.isEmpty ? '$m' : '$loc: $m';
        }
        return '$e';
      }).join('; ');
    }
    final prefix = switch (status) {
      404 => 'Data tidak ditemukan',
      409 => 'Tidak bisa diproses',
      422 => 'Input belum valid',
      >= 500 => 'Terjadi kesalahan di server',
      _ => 'Permintaan gagal ($status)',
    };
    return msg == null || msg.isEmpty ? prefix : '$prefix: $msg';
  }

  Future<List<Map<String, dynamic>>> _getList(String path, [Map<String, Object?> q = const {}]) async {
    final data = await _send('GET', _uri(path, q));
    return (data as List).map((e) => (e as Map).cast<String, dynamic>()).toList();
  }

  Future<Map<String, dynamic>> _json(String method, String path, [Object? body]) async {
    final data = await _send(method, _uri(path), body);
    return (data as Map).cast<String, dynamic>();
  }

  // ------------------------------------------------------------ reference
  Future<bool> health() async {
    final data = await _send('GET', _uri('/health'));
    return data is Map && data['status'] == 'ok';
  }

  Future<List<AbcFamily>> families() async =>
      (await _getList('/abc-families')).map(AbcFamily.fromJson).toList();

  Future<List<Ingredient>> materials({String? q, String? family, bool? solvent, bool? inStock}) async =>
      (await _getList('/materials', {
        'q': q,
        'family': family,
        'solvent': solvent,
        'in_stock': inStock,
      }))
          .map(Ingredient.fromJson)
          .toList();

  // ------------------------------------------------------------ customers
  /// Partial update; send only changed fields. `sources` is merged per field
  /// by the server (an empty text removes that citation).
  Future<Ingredient> updateMaterial(int id, Map<String, dynamic> changes) async =>
      Ingredient.fromJson(await _json('PATCH', '/materials/$id', changes));

  /// Diagnosis + replacement candidates; solves several swaps, so it takes a few seconds.
  Future<RecommendResult> recommend(SolveRequest req, {List<String> targetFamilies = const []}) async =>
      RecommendResult.fromJson(await _json('POST', '/calc/recommend', {
        ...req.toJson(),
        'dry_down': false,
        if (targetFamilies.isNotEmpty) 'target_families': targetFamilies,
      }));

  Future<Ingredient> createMaterial(Map<String, dynamic> body) async =>
      Ingredient.fromJson(await _json('POST', '/materials', body));

  Future<List<UnifacGroup>> unifacGroups() async =>
      (await _getList('/unifac/groups')).map(UnifacGroup.fromJson).toList();

  Future<List<Customer>> customers({String? q}) async =>
      (await _getList('/customers', {'q': q})).map(Customer.fromJson).toList();

  Future<Customer> customer(int id) async => Customer.fromJson(await _json('GET', '/customers/$id'));

  Future<Customer> createCustomer({required String name, String? phone, String? email, String? notes}) async =>
      Customer.fromJson(await _json('POST', '/customers', {
        'name': name,
        if (phone != null && phone.isNotEmpty) 'phone': phone,
        if (email != null && email.isNotEmpty) 'email': email,
        if (notes != null && notes.isNotEmpty) 'notes': notes,
      }));

  // -------------------------------------------------------- consultations
  Future<List<Consultation>> consultations({int? customerId}) async =>
      (await _getList('/consultations', {'customer_id': customerId}))
          .map(Consultation.fromJson)
          .toList();

  Future<Consultation> consultation(int id) async =>
      Consultation.fromJson(await _json('GET', '/consultations/$id'));

  Future<Consultation> createConsultation({
    required int customerId,
    required String brief,
    List<String> tags = const [],
    List<String> suggestedFamilies = const [],
    String? consultant,
  }) async =>
      Consultation.fromJson(await _json('POST', '/consultations', {
        'customer_id': customerId,
        'brief': brief,
        'tags': tags,
        'suggested_families': suggestedFamilies,
        if (consultant != null && consultant.isNotEmpty) 'consultant': consultant,
      }));

  Future<void> addRatings(int consultationId, List<Rating> ratings) async {
    await _send('POST', _uri('/consultations/$consultationId/ratings'),
        [for (final r in ratings) r.toJson()]);
  }

  // ---------------------------------------------------------- calculation
  Future<SolveResult> solve(SolveRequest req) async =>
      SolveResult.fromJson(await _json('POST', '/calc/solve', req.toJson()));

  Future<Formulation> createFormulation(SolveRequest req, {required String name, int? consultationId}) async =>
      Formulation.fromJson(await _json('POST', '/formulations', {
        ...req.toJson(),
        'name': name,
        'consultation_id': ?consultationId,
      }));

  Future<Formulation> formulation(int id) async =>
      Formulation.fromJson(await _json('GET', '/formulations/$id'));

  Future<List<Formulation>> formulations({int? consultationId}) async =>
      (await _getList('/formulations', {'consultation_id': consultationId}))
          .map(Formulation.fromJson)
          .toList();

  // --------------------------------------------------------------- orders
  Future<List<Order>> orders({OrderStatus? status, int? customerId}) async =>
      (await _getList('/orders', {'status': status?.api, 'customer_id': customerId}))
          .map(Order.fromJson)
          .toList();

  Future<Order> createOrder({
    required int customerId,
    required int formulationId,
    required double volumeMl,
    required double concentrationPct,
    double? price,
  }) async =>
      Order.fromJson(await _json('POST', '/orders', {
        'customer_id': customerId,
        'formulation_id': formulationId,
        'volume_ml': volumeMl,
        'concentration_pct': concentrationPct,
        'price': ?price,
      }));

  Future<Order> changeStatus(int orderId, OrderStatus status, {DateTime? macerationStart, int? macerationDays}) async =>
      Order.fromJson(await _json('POST', '/orders/$orderId/status', {
        'status': status.api,
        if (macerationStart != null) 'maceration_start': isoDate(macerationStart),
        'maceration_days': ?macerationDays,
      }));

  Future<void> addFeedback(int orderId, OrderFeedback feedback) async {
    await _send('POST', _uri('/orders/$orderId/feedback'), feedback.toJson());
  }

  // ------------------------------------------------------------- insights
  Future<BriefSuggestions> suggestFamilies(String brief, {int limit = 6}) async =>
      BriefSuggestions.fromJson(await _json('POST', '/suggest/families', {'brief': brief, 'limit': limit}));

  Future<List<MaterialRank>> suggestMaterials({List<String> families = const []}) async {
    // repeated ?families=V&families=W
    final uri = _uri('/suggest/materials').replace(
      queryParameters: families.isEmpty ? null : {'families': families},
    );
    final data = await _send('GET', uri);
    return (data as List).map((e) => MaterialRank.fromJson((e as Map).cast<String, dynamic>())).toList();
  }

  Future<Stats> stats() async => Stats.fromJson(await _json('GET', '/stats'));

  /// null when the customer has not given feedback yet.
  Future<OrderFeedback?> feedback(int orderId) async {
    try {
      return OrderFeedback.fromJson(await _json('GET', '/orders/$orderId/feedback'));
    } on ApiException catch (e) {
      if (e.isNotFound) return null;
      rethrow;
    }
  }
}
