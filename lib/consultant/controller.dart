import 'package:askreatif_app/ifra_safety.dart' show isProhibitedMaterial;
import 'package:flutter/foundation.dart';
import 'package:shared_preferences/shared_preferences.dart';

import 'api/api_client.dart';
import 'api/models.dart';

/// Server address, consultant name and the reference data every screen
/// needs (ABC families, materials). Rebuilds the [ApiClient] when the
/// address changes.
class ConsultantController extends ChangeNotifier {
  ConsultantController({ApiClient Function(String baseUrl)? clientFactory, String? initialBaseUrl})
      : _clientFactory = clientFactory ?? ((url) => ApiClient(url)),
        _baseUrl = ApiClient.normalizeBaseUrl(initialBaseUrl ?? defaultBaseUrl) {
    _client = _clientFactory(_baseUrl);
  }

  /// Set with `--dart-define=API_URL=…` for the web build on the server.
  static const defaultBaseUrl = String.fromEnvironment('API_URL', defaultValue: 'http://localhost:8000');
  static const _kBaseUrl = 'consultant.api_base_url';
  static const _kConsultant = 'consultant.name';

  final ApiClient Function(String baseUrl) _clientFactory;
  late ApiClient _client;
  String _baseUrl;
  String _consultantName = '';

  List<AbcFamily> families = const [];
  List<Ingredient> materials = const [];
  bool loading = false;
  ApiException? error;

  ApiClient get api => _client;
  String get baseUrl => _baseUrl;
  String get consultantName => _consultantName;
  bool get hasReferenceData => materials.isNotEmpty;

  Map<String, AbcFamily> get familyByCode => {for (final f in families) f.code: f};
  Map<int, Ingredient> get materialById => {for (final m in materials) m.id: m};
  List<Ingredient> get fragranceMaterials => materials.where((m) => !m.isSolvent).toList();

  /// What may go into a new formula: prohibited materials stay visible in the
  /// catalogue but are not offered.
  List<Ingredient> get selectableMaterials =>
      fragranceMaterials.where((m) => !isProhibitedMaterial(cas: m.cas, name: m.name)).toList();
  List<Ingredient> get solventMaterials => materials.where((m) => m.isSolvent).toList();

  Future<void> loadSettings() async {
    final prefs = await SharedPreferences.getInstance();
    final url = prefs.getString(_kBaseUrl);
    _consultantName = prefs.getString(_kConsultant) ?? '';
    if (url != null && url.isNotEmpty && url != _baseUrl) {
      _baseUrl = ApiClient.normalizeBaseUrl(url);
      _client.close();
      _client = _clientFactory(_baseUrl);
    }
    notifyListeners();
  }

  Future<void> saveSettings({required String baseUrl, required String consultantName}) async {
    final normalized = ApiClient.normalizeBaseUrl(baseUrl);
    final prefs = await SharedPreferences.getInstance();
    await prefs.setString(_kBaseUrl, normalized);
    await prefs.setString(_kConsultant, consultantName.trim());
    _consultantName = consultantName.trim();
    if (normalized != _baseUrl) {
      _baseUrl = normalized;
      _client.close();
      _client = _clientFactory(_baseUrl);
      families = const [];
      materials = const [];
    }
    notifyListeners();
    await loadReferenceData();
  }

  /// Checks an address without saving it. Returns (ok, message).
  Future<(bool, String)> testConnection(String baseUrl) async {
    final client = _clientFactory(ApiClient.normalizeBaseUrl(baseUrl));
    try {
      final ok = await client.health();
      return ok
          ? (true, 'Terhubung ke ${client.baseUrl}')
          : (false, 'Server merespons, tapi bukan API ASKREATIF.');
    } on ApiException catch (e) {
      return (false, e.message);
    } finally {
      client.close();
    }
  }

  /// Families and materials; cheap enough to reload after edits.
  Future<void> loadReferenceData() async {
    loading = true;
    error = null;
    notifyListeners();
    try {
      final results = await Future.wait([_client.families(), _client.materials()]);
      families = results[0] as List<AbcFamily>;
      materials = results[1] as List<Ingredient>;
    } on ApiException catch (e) {
      error = e;
    } finally {
      loading = false;
      notifyListeners();
    }
  }

  /// Saves a material edit and swaps the new version into [materials].
  Future<Ingredient> updateMaterial(int id, Map<String, dynamic> changes) async {
    final updated = await _client.updateMaterial(id, changes);
    materials = [for (final m in materials) m.id == id ? updated : m];
    notifyListeners();
    return updated;
  }

  /// Adds a new material and keeps [materials] sorted by name.
  Future<Ingredient> createMaterial(Map<String, dynamic> body) async {
    final created = await _client.createMaterial(body);
    materials = [...materials, created]..sort((a, b) => a.name.toLowerCase().compareTo(b.name.toLowerCase()));
    notifyListeners();
    return created;
  }

  @override
  void dispose() {
    _client.close();
    super.dispose();
  }
}
