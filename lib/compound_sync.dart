// Keeps the offline calculator's compound data in step with the backend.
//
// Order of trust: server (fresh) → last copy saved on this device → the
// built-in list in compound.dart. A material from the server replaces the
// built-in one with the same name; built-in compounds the server does not
// know stay available. Materials whose UNIFAC groups the calculator's engine
// does not support are skipped (and reported), never half-used.

import 'dart:convert';

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/consultant/api/api_client.dart';
import 'package:askreatif_app/consultant/api/models.dart';
import 'package:askreatif_app/consultant/controller.dart';
import 'package:askreatif_app/group_params.dart';
import 'package:askreatif_app/threshold_note.dart';
import 'package:flutter/foundation.dart';
import 'package:shared_preferences/shared_preferences.dart';

enum CatalogSource { builtin, cache, server }

@immutable
class CatalogStatus {
  const CatalogStatus({
    required this.source,
    required this.count,
    this.updatedAt,
    this.skipped = const [],
    this.error,
    this.syncing = false,
  });

  final CatalogSource source;
  final int count;
  final DateTime? updatedAt;

  /// Names left out because the calculator cannot handle their UNIFAC groups.
  final List<String> skipped;

  /// Last refresh error (Indonesian), if the last attempt failed.
  final String? error;
  final bool syncing;

  CatalogStatus copyWith({bool? syncing, String? error, bool clearError = false}) => CatalogStatus(
        source: source,
        count: count,
        updatedAt: updatedAt,
        skipped: skipped,
        error: clearError ? null : (error ?? this.error),
        syncing: syncing ?? this.syncing,
      );
}

/// One server material in the shape the calculator needs, plus its profile.
@immutable
class CatalogEntry {
  const CatalogEntry(this.compound, this.profile);
  final Compound compound;
  final Map<String, double> profile;

  Map<String, Object?> toJson() => {
        'name': compound.name,
        if (compound.cas != null) 'cas': compound.cas,
        'mw': compound.mw,
        'psat_pa': compound.psat,
        'odor_threshold_g_m3': compound.thr,
        'thr_in_water': compound.thrInWater,
        'thr_unverified': compound.thrUnverified,
        'unifac_groups': compound.groups,
        if (compound.density != null) 'density_g_ml': compound.density,
        'abc_profile': profile,
      };

  static CatalogEntry fromJson(Map<String, dynamic> j) => CatalogEntry(
        Compound(
          name: j['name'] as String,
          cas: j['cas'] as String?,
          mw: (j['mw'] as num).toDouble(),
          psat: (j['psat_pa'] as num).toDouble(),
          thr: (j['odor_threshold_g_m3'] as num).toDouble(),
          groups: (j['unifac_groups'] as Map).map((k, v) => MapEntry(k as String, (v as num).toInt())),
          density: (j['density_g_ml'] as num?)?.toDouble(),
          // Copies saved before this field existed: go by the built-in data.
          thrInWater: j['thr_in_water'] as bool? ??
              builtinCompounds.any((c) => c.thrInWater && c.name == j['name'] && c.thr == j['odor_threshold_g_m3']),
          thrUnverified: j['thr_unverified'] as bool? ??
              builtinCompounds.any((c) => c.thrUnverified && c.name == j['name'] && c.thr == j['odor_threshold_g_m3']),
        ),
        (j['abc_profile'] as Map? ?? const {}).map((k, v) => MapEntry(k as String, (v as num).toDouble())),
      );
}

/// Converts server materials; returns usable entries and the names skipped.
(List<CatalogEntry>, List<String>) entriesFromIngredients(List<Ingredient> items) {
  final ok = <CatalogEntry>[];
  final skipped = <String>[];
  for (final m in items) {
    final groups = m.unifacGroups;
    final usable = groups.isNotEmpty &&
        groups.keys.every(groupParams.containsKey) &&
        m.mw > 0 &&
        m.psatPa > 0 &&
        m.odorThresholdGM3 > 0;
    if (!usable) {
      skipped.add(m.name);
      continue;
    }
    ok.add(CatalogEntry(
      Compound(
        name: m.name,
        cas: m.cas,
        mw: m.mw,
        psat: m.psatPa,
        thr: m.odorThresholdGM3,
        groups: groups,
        density: !m.isSolid && (m.densityGMl ?? 0) > 0 ? m.densityGMl : null, // solids are weighed
        thrInWater: isWaterThresholdNote(m.sources['odor_threshold_g_m3']),
        thrUnverified: isUnverifiedThresholdNote(m.sources['odor_threshold_g_m3']),
      ),
      m.abcShares,
    ));
  }
  return (ok, skipped);
}

/// Built-in list with server entries laid over it (same name → server wins).
List<Compound> mergeWithBuiltin(List<CatalogEntry> entries) {
  final byName = {for (final e in entries) e.compound.name: e.compound};
  return [
    for (final c in builtinCompounds) byName.remove(c.name) ?? c,
    ...byName.values, // materials only the server has
  ];
}

class CompoundCatalog {
  CompoundCatalog._();
  static final CompoundCatalog instance = CompoundCatalog._();

  static const _kCache = 'calculator.catalog.v1';

  final ValueNotifier<CatalogStatus> status = ValueNotifier(
    CatalogStatus(source: CatalogSource.builtin, count: builtinCompounds.length),
  );

  bool _loadedCache = false;

  /// Uses the copy saved on this device, if any. Safe to call repeatedly.
  Future<void> loadCache() async {
    if (_loadedCache) return;
    _loadedCache = true;
    final prefs = await SharedPreferences.getInstance();
    final raw = prefs.getString(_kCache);
    if (raw == null) return;
    try {
      final j = jsonDecode(raw) as Map<String, dynamic>;
      final entries = (j['materials'] as List).map((e) => CatalogEntry.fromJson((e as Map).cast())).toList();
      _apply(
        entries,
        CatalogSource.cache,
        DateTime.tryParse(j['saved_at'] as String? ?? ''),
        (j['skipped'] as List? ?? const []).cast<String>(),
      );
    } on Object {
      await prefs.remove(_kCache); // unreadable copy: fall back to built-in
    }
  }

  /// Fetches the catalogue from the server saved in Pengaturan (consultant
  /// mode). Keeps the current data when the server cannot be reached.
  Future<bool> refresh({ApiClient? client}) async {
    await loadCache();
    status.value = status.value.copyWith(syncing: true, clearError: true);
    final prefs = await SharedPreferences.getInstance();
    final api = client ??
        ApiClient(prefs.getString('consultant.api_base_url') ?? ConsultantController.defaultBaseUrl,
            timeout: const Duration(seconds: 8));
    try {
      final (entries, skipped) = entriesFromIngredients(await api.materials());
      if (entries.isEmpty) throw const ApiException('Server tidak mengirim data bahan.');
      final now = DateTime.now();
      _apply(entries, CatalogSource.server, now, skipped);
      await prefs.setString(
        _kCache,
        jsonEncode({
          'saved_at': now.toIso8601String(),
          'skipped': skipped,
          'materials': [for (final e in entries) e.toJson()],
        }),
      );
      return true;
    } on ApiException catch (e) {
      status.value = status.value.copyWith(syncing: false, error: e.message);
      return false;
    } on Object {
      status.value = status.value.copyWith(syncing: false, error: 'Data bahan dari server tidak bisa dibaca.');
      return false;
    } finally {
      if (client == null) api.close();
    }
  }

  void _apply(List<CatalogEntry> entries, CatalogSource source, DateTime? at, List<String> skipped) {
    compounds = List.unmodifiable(mergeWithBuiltin(entries));
    abcProfileOverrides
      ..clear()
      ..addAll({
        for (final e in entries)
          if (e.profile.isNotEmpty) e.compound.name: e.profile,
      });
    status.value = CatalogStatus(
      source: source,
      count: compounds.length,
      updatedAt: at,
      skipped: skipped,
    );
  }

  /// Back to the built-in list (tests).
  @visibleForTesting
  void reset() {
    compounds = List.unmodifiable(builtinCompounds);
    abcProfileOverrides.clear();
    _loadedCache = false;
    status.value = CatalogStatus(source: CatalogSource.builtin, count: builtinCompounds.length);
  }
}
