/// Data classes for the ASKREATIF API (backend/app/schemas.py).
///
/// Units follow the API: Psat in Pa, odour threshold in g/m³, density in
/// g/mL at 25 °C, mass in grams, volume in mL.
library;

import 'package:askreatif_app/note_role.dart';

double _d(Object? v) => (v as num).toDouble();
double? _dn(Object? v) => v == null ? null : (v as num).toDouble();
DateTime _dt(Object? v) => DateTime.parse(v as String);
DateTime? _dtn(Object? v) => v == null ? null : DateTime.parse(v as String);
Map<String, dynamic> _m(Object? v) => (v as Map).cast<String, dynamic>();

/// ABC letter → % (profile of a material, or of a headspace). Missing → empty.
Map<String, double> _shares(Object? v) =>
    v == null ? const {} : _m(v).map((k, x) => MapEntry(k, _d(x)));
List<Map<String, dynamic>> _list(Object? v) =>
    (v as List? ?? const []).map(_m).toList();

/// `yyyy-mm-dd` for date-only fields.
String isoDate(DateTime d) =>
    '${d.year.toString().padLeft(4, '0')}-${d.month.toString().padLeft(2, '0')}-${d.day.toString().padLeft(2, '0')}';

enum NoteRole {
  top('Top', 'top'),
  heart('Heart', 'heart'),
  base('Base', 'base');

  const NoteRole(this.label, this.api);
  final String label;
  final String api;

  static NoteRole? parse(String? v) {
    for (final r in values) {
      if (r.api == v) return r;
    }
    return null;
  }

  /// Shared thresholds (lib/note_role.dart), the same as the backend
  /// (app/engine/notes.py): top > 1 Pa, heart > 0.01 Pa, else base.
  static NoteRole fromPsat(double psatPa) => switch (psatRole(psatPa)) {
        PsatRole.top => NoteRole.top,
        PsatRole.heart => NoteRole.heart,
        PsatRole.base => NoteRole.base,
      };
}

class AbcFamily {
  const AbcFamily({
    required this.code,
    required this.name,
    required this.description,
    required this.source,
  });

  final String code;
  final String name;
  final String description;
  final String source;

  factory AbcFamily.fromJson(Map<String, dynamic> j) => AbcFamily(
        code: j['code'] as String,
        name: j['name'] as String,
        description: j['description'] as String? ?? '',
        source: j['source'] as String? ?? '',
      );
}

class Ingredient {
  const Ingredient({
    required this.id,
    required this.name,
    this.cas,
    required this.mw,
    required this.psatPa,
    required this.odorThresholdGM3,
    this.densityGMl,
    this.physicalState,
    this.abcFamily,
    this.abcProfile = const {},
    this.unifacGroups = const {},
    this.relativeImpact,
    this.odorLifeHours,
    this.noteRole,
    required this.isSolvent,
    required this.inStock,
    required this.verified,
    this.sources = const {},
    this.notes,
  });

  final int id;
  final String name;
  final String? cas;
  final double mw;
  final double psatPa;
  final double odorThresholdGM3;
  final double? densityGMl;
  final String? physicalState;
  final String? abcFamily;

  /// ABC letter → share of the odour in % (totals 100). Empty if not set.
  final Map<String, double> abcProfile;

  /// UNIFAC subgroup → count (used by the offline calculator).
  final Map<String, int> unifacGroups;
  final double? relativeImpact;
  final double? odorLifeHours;
  final NoteRole? noteRole;
  final bool isSolvent;
  final bool inStock;
  final bool verified;
  final Map<String, String> sources;
  final String? notes;

  bool get isSolid => physicalState == 'solid';

  /// Profile, or 100 % of the main family when no profile is set.
  Map<String, double> get abcShares =>
      abcProfile.isNotEmpty ? abcProfile : (abcFamily == null ? const {} : {abcFamily!: 100.0});

  /// % of [letter] in this material's odour.
  double familyShare(String letter) => abcShares[letter] ?? 0;

  /// Short label such as "C90 F10".
  String get profileLabel {
    final e = abcShares.entries.toList()..sort((a, b) => b.value.compareTo(a.value));
    return e.map((x) => '${x.key}${x.value.round()}').join(' ');
  }

  /// Role the solver will use when the consultant does not choose one.
  NoteRole get effectiveRole => noteRole ?? NoteRole.fromPsat(psatPa);

  factory Ingredient.fromJson(Map<String, dynamic> j) => Ingredient(
        id: j['id'] as int,
        name: j['name'] as String,
        cas: j['cas'] as String?,
        mw: _d(j['mw']),
        psatPa: _d(j['psat_pa']),
        odorThresholdGM3: _d(j['odor_threshold_g_m3']),
        densityGMl: _dn(j['density_g_ml']),
        physicalState: j['physical_state'] as String?,
        abcFamily: j['abc_family'] as String?,
        abcProfile: _shares(j['abc_profile']),
        unifacGroups: (j['unifac_groups'] as Map? ?? const {}).map(
          (k, v) => MapEntry(k as String, (v as num).toInt()),
        ),
        relativeImpact: _dn(j['relative_impact']),
        odorLifeHours: _dn(j['odor_life_hours']),
        noteRole: NoteRole.parse(j['note_role'] as String?),
        isSolvent: j['is_solvent'] as bool? ?? false,
        inStock: j['in_stock'] as bool? ?? true,
        verified: j['verified'] as bool? ?? false,
        sources: (j['sources'] as Map? ?? const {}).map(
          (k, v) => MapEntry(k as String, v.toString()),
        ),
        notes: j['notes'] as String?,
      );
}

class Customer {
  const Customer({
    required this.id,
    required this.name,
    this.phone,
    this.email,
    this.notes,
    required this.createdAt,
  });

  final int id;
  final String name;
  final String? phone;
  final String? email;
  final String? notes;
  final DateTime createdAt;

  factory Customer.fromJson(Map<String, dynamic> j) => Customer(
        id: j['id'] as int,
        name: j['name'] as String,
        phone: j['phone'] as String?,
        email: j['email'] as String?,
        notes: j['notes'] as String?,
        createdAt: _dt(j['created_at']),
      );
}

class Rating {
  const Rating({
    required this.materialId,
    required this.liked,
    this.score,
    this.note,
  });

  final int materialId;
  final bool liked;
  final int? score;
  final String? note;

  factory Rating.fromJson(Map<String, dynamic> j) => Rating(
        materialId: j['material_id'] as int,
        liked: j['liked'] as bool,
        score: j['score'] as int?,
        note: j['note'] as String?,
      );

  Map<String, dynamic> toJson() => {
        'material_id': materialId,
        'liked': liked,
        if (score != null) 'score': score,
        if (note != null && note!.isNotEmpty) 'note': note,
      };
}

class Consultation {
  const Consultation({
    required this.id,
    required this.customerId,
    required this.brief,
    this.tags = const [],
    this.suggestedFamilies = const [],
    this.consultant,
    required this.createdAt,
    this.ratings = const [],
  });

  final int id;
  final int customerId;
  final String brief;
  final List<String> tags;
  final List<String> suggestedFamilies;
  final String? consultant;
  final DateTime createdAt;
  final List<Rating> ratings;

  factory Consultation.fromJson(Map<String, dynamic> j) => Consultation(
        id: j['id'] as int,
        customerId: j['customer_id'] as int,
        brief: j['brief'] as String,
        tags: (j['tags'] as List? ?? const []).cast<String>(),
        suggestedFamilies:
            (j['suggested_families'] as List? ?? const []).cast<String>(),
        consultant: j['consultant'] as String?,
        createdAt: _dt(j['created_at']),
        ratings: _list(j['ratings']).map(Rating.fromJson).toList(),
      );
}

class SolventPart {
  const SolventPart(this.materialId, [this.ratio = 1.0]);
  final int materialId;
  final double ratio;

  Map<String, dynamic> toJson() => {'material_id': materialId, 'ratio': ratio};
}

/// Body of POST /calc/solve and POST /formulations.
/// A UNIFAC subgroup a material may use (GET /unifac/groups).
class UnifacGroup {
  const UnifacGroup({required this.name, required this.mainGroup, required this.r, required this.q, this.mw});

  final String name;
  final String mainGroup;
  final double r;
  final double q;

  /// Molar mass of the group, g/mol (null when its atoms are unusual).
  final double? mw;

  factory UnifacGroup.fromJson(Map<String, dynamic> j) => UnifacGroup(
        name: j['name'] as String,
        mainGroup: j['main_group'] as String,
        r: _d(j['r']),
        q: _d(j['q']),
        mw: _dn(j['mw']),
      );
}

// ── Recommendations (POST /calc/recommend) ─────────────────────────────

class CandidateCheck {
  const CandidateCheck({required this.ovBalance, required this.converged, this.stuck = const [], this.improves = false});

  final double ovBalance;
  final bool converged;
  final List<String> stuck;
  final bool improves;

  factory CandidateCheck.fromJson(Map<String, dynamic> j) => CandidateCheck(
        ovBalance: _d(j['ov_balance']),
        converged: j['converged'] as bool,
        stuck: (j['stuck'] as List? ?? const []).cast<String>(),
        improves: j['improves'] as bool? ?? false,
      );
}

class Candidate {
  const Candidate({
    required this.materialId,
    required this.name,
    required this.role,
    required this.reason,
    this.abcProfile = const {},
    this.similarity = 0,
    this.inStock = true,
    this.partnerId,
    this.partnerName,
    this.check,
  });

  final int materialId;
  final String name;
  final String role;
  final String reason;
  final Map<String, double> abcProfile;
  final double similarity;
  final bool inStock;

  /// Second material when a pair from two families is proposed.
  final int? partnerId;
  final String? partnerName;

  /// The formula solved again with this swap (null when not checked).
  final CandidateCheck? check;

  String get label => partnerName == null ? name : '$name + $partnerName';

  factory Candidate.fromJson(Map<String, dynamic> j) => Candidate(
        materialId: j['material_id'] as int,
        name: j['name'] as String,
        role: j['role'] as String,
        reason: j['reason'] as String,
        abcProfile: _shares(j['abc_profile']),
        similarity: _d(j['similarity']),
        inStock: j['in_stock'] as bool? ?? true,
        partnerId: j['partner_id'] as int?,
        partnerName: j['partner_name'] as String?,
        check: j['check'] == null ? null : CandidateCheck.fromJson(_m(j['check'])),
      );
}

class MaterialAdvice {
  const MaterialAdvice({required this.materialId, required this.name, required this.status, required this.message, this.candidates = const []});

  final int materialId;
  final String name;

  /// ok | too_weak | too_strong | off_brief
  final String status;
  final String message;
  final List<Candidate> candidates;

  bool get isOk => status == 'ok';

  factory MaterialAdvice.fromJson(Map<String, dynamic> j) => MaterialAdvice(
        materialId: j['material_id'] as int,
        name: j['name'] as String,
        status: j['status'] as String,
        message: j['message'] as String,
        candidates: _list(j['candidates']).map(Candidate.fromJson).toList(),
      );
}

class AdditionSuggestion {
  const AdditionSuggestion({required this.kind, required this.message, this.family, this.role, this.candidates = const []});

  /// family | role
  final String kind;
  final String? family;
  final String? role;
  final String message;
  final List<Candidate> candidates;

  factory AdditionSuggestion.fromJson(Map<String, dynamic> j) => AdditionSuggestion(
        kind: j['kind'] as String,
        family: j['family'] as String?,
        role: j['role'] as String?,
        message: j['message'] as String,
        candidates: _list(j['candidates']).map(Candidate.fromJson).toList(),
      );
}

class RecommendResult {
  const RecommendResult({required this.ovBalance, required this.converged, this.materials = const [], this.additions = const []});

  final double ovBalance;
  final bool converged;
  final List<MaterialAdvice> materials;
  final List<AdditionSuggestion> additions;

  bool get allGood => materials.every((m) => m.isOk) && additions.isEmpty;

  factory RecommendResult.fromJson(Map<String, dynamic> j) => RecommendResult(
        ovBalance: _d(j['ov_balance']),
        converged: j['converged'] as bool,
        materials: _list(j['materials']).map(MaterialAdvice.fromJson).toList(),
        additions: _list(j['additions']).map(AdditionSuggestion.fromJson).toList(),
      );
}

class SolveRequest {
  const SolveRequest({
    required this.fragranceIds,
    required this.solvents,
    this.totalSolventFraction,
    this.concentrationPct,
    this.batchGram,
    this.volumeMl,
    this.roles = const {},
    this.roleWeights = const {},
    this.materialWeights = const {},
    this.dryDown = true,
  }) : assert((totalSolventFraction == null) != (concentrationPct == null));

  final List<int> fragranceIds;
  final List<SolventPart> solvents;
  final double? totalSolventFraction;
  final double? concentrationPct;
  final double? batchGram;
  final double? volumeMl;
  final Map<int, NoteRole> roles;
  final Map<NoteRole, double> roleWeights;

  /// material_id → extra factor on that material's target OV (1 = unchanged).
  final Map<int, double> materialWeights;
  final bool dryDown;

  Map<String, dynamic> toJson() => {
        'fragrance_ids': fragranceIds,
        'solvents': [for (final s in solvents) s.toJson()],
        if (totalSolventFraction != null)
          'total_solvent_fraction': totalSolventFraction,
        if (concentrationPct != null) 'concentration_pct': concentrationPct,
        if (batchGram != null) 'batch_gram': batchGram,
        if (volumeMl != null) 'volume_ml': volumeMl,
        if (roles.isNotEmpty)
          'roles': {for (final e in roles.entries) '${e.key}': e.value.api},
        if (roleWeights.isNotEmpty)
          'role_weights': {
            for (final e in roleWeights.entries) e.key.api: e.value,
          },
        if (materialWeights.isNotEmpty)
          'material_weights': {
            for (final e in materialWeights.entries) '${e.key}': e.value,
          },
        'dry_down': dryDown,
      };
}

class ComponentResult {
  const ComponentResult({
    required this.materialId,
    required this.name,
    required this.isSolvent,
    this.role,
    this.targetWeight,
    this.physicalState,
    required this.moleFraction,
    required this.gamma,
    required this.odorValue,
    required this.massFraction,
    required this.massGram,
    this.volumeMl,
  });

  final int materialId;
  final String name;
  final bool isSolvent;
  final NoteRole? role;
  final double? targetWeight;
  final String? physicalState;
  final double moleFraction;
  final double gamma;
  final double odorValue;
  final double massFraction;
  final double massGram;
  final double? volumeMl;

  bool get isSolid => physicalState == 'solid';

  factory ComponentResult.fromJson(Map<String, dynamic> j) => ComponentResult(
        materialId: j['material_id'] as int,
        name: j['name'] as String,
        isSolvent: j['is_solvent'] as bool,
        role: NoteRole.parse(j['role'] as String?),
        targetWeight: _dn(j['target_weight']),
        physicalState: j['physical_state'] as String?,
        moleFraction: _d(j['mole_fraction']),
        gamma: _d(j['gamma']),
        odorValue: _d(j['odor_value']),
        massFraction: _d(j['mass_fraction']),
        massGram: _d(j['mass_gram']),
        volumeMl: _dn(j['volume_ml']),
      );
}

class DryDownStep {
  const DryDownStep({
    required this.tSeconds,
    required this.label,
    required this.remainingMassPct,
    required this.odorValues,
    required this.dominant,
    required this.ovBalance,
    this.headspaceAbc = const {},
  });

  final double tSeconds;
  final String label;
  final double remainingMassPct;
  final Map<String, double> odorValues;
  final String dominant;
  final double ovBalance;

  /// ABC letter → % of the fragrance headspace at this time.
  final Map<String, double> headspaceAbc;

  factory DryDownStep.fromJson(Map<String, dynamic> j) => DryDownStep(
        tSeconds: _d(j['t_seconds']),
        label: j['label'] as String,
        remainingMassPct: _d(j['remaining_mass_pct']),
        odorValues: _m(j['odor_values']).map((k, v) => MapEntry(k, _d(v))),
        dominant: j['dominant'] as String,
        ovBalance: _d(j['ov_balance']),
        headspaceAbc: _shares(j['headspace_abc']),
      );
}

class SolveResult {
  const SolveResult({
    required this.components,
    required this.ovBalance,
    required this.converged,
    required this.iterations,
    required this.totalSolventFraction,
    required this.concentrationPct,
    required this.batchGram,
    this.volumeMl,
    this.mixtureDensityGMl,
    required this.solventDominates,
    this.suggestedSolventFraction,
    this.headspaceAbc = const {},
    this.dryDown = const [],
    this.warnings = const [],
    required this.engineVersion,
  });

  final List<ComponentResult> components;
  final double ovBalance;
  final bool converged;
  final int iterations;
  final double totalSolventFraction;
  final double concentrationPct;
  final double batchGram;
  final double? volumeMl;
  final double? mixtureDensityGMl;
  final bool solventDominates;
  final double? suggestedSolventFraction;

  /// ABC letter → % of the fragrance headspace right after spraying.
  final Map<String, double> headspaceAbc;
  final List<DryDownStep> dryDown;
  final List<String> warnings;
  final String engineVersion;

  List<ComponentResult> get fragrances =>
      components.where((c) => !c.isSolvent).toList();
  List<ComponentResult> get solvents =>
      components.where((c) => c.isSolvent).toList();

  factory SolveResult.fromJson(Map<String, dynamic> j) => SolveResult(
        components: _list(j['components']).map(ComponentResult.fromJson).toList(),
        ovBalance: _d(j['ov_balance']),
        converged: j['converged'] as bool,
        iterations: j['iterations'] as int,
        totalSolventFraction: _d(j['total_solvent_fraction']),
        concentrationPct: _d(j['concentration_pct']),
        batchGram: _d(j['batch_gram']),
        volumeMl: _dn(j['volume_ml']),
        mixtureDensityGMl: _dn(j['mixture_density_g_ml']),
        solventDominates: j['solvent_dominates'] as bool,
        suggestedSolventFraction: _dn(j['suggested_solvent_fraction']),
        headspaceAbc: _shares(j['headspace_abc']),
        dryDown: _list(j['dry_down']).map(DryDownStep.fromJson).toList(),
        warnings: (j['warnings'] as List? ?? const []).cast<String>(),
        engineVersion: j['engine_version'] as String,
      );
}

class Formulation {
  const Formulation({
    required this.id,
    this.consultationId,
    required this.name,
    required this.totalSolventFraction,
    required this.components,
    this.score,
    required this.engineVersion,
    required this.createdAt,
  });

  final int id;
  final int? consultationId;
  final String name;
  final double totalSolventFraction;
  final List<ComponentResult> components;
  final double? score;
  final String engineVersion;
  final DateTime createdAt;

  factory Formulation.fromJson(Map<String, dynamic> j) => Formulation(
        id: j['id'] as int,
        consultationId: j['consultation_id'] as int?,
        name: j['name'] as String,
        totalSolventFraction: _d(j['total_solvent_fraction']),
        components: _list(j['components']).map(ComponentResult.fromJson).toList(),
        score: _dn(j['score']),
        engineVersion: j['engine_version'] as String,
        createdAt: _dt(j['created_at']),
      );
}

enum OrderStatus {
  pending('pending', 'Menunggu bayar'),
  paid('paid', 'Dibayar'),
  macerating('macerating', 'Maserasi'),
  ready('ready', 'Siap diambil'),
  delivered('delivered', 'Diserahkan'),
  cancelled('cancelled', 'Dibatalkan');

  const OrderStatus(this.api, this.label);
  final String api;
  final String label;

  static OrderStatus parse(String v) =>
      values.firstWhere((s) => s.api == v, orElse: () => OrderStatus.pending);

  /// Mirrors ALLOWED in backend/app/routers/orders.py.
  List<OrderStatus> get next => switch (this) {
        OrderStatus.pending => [OrderStatus.paid, OrderStatus.cancelled],
        OrderStatus.paid => [OrderStatus.macerating, OrderStatus.cancelled],
        OrderStatus.macerating => [OrderStatus.ready],
        OrderStatus.ready => [OrderStatus.delivered],
        OrderStatus.delivered || OrderStatus.cancelled => const [],
      };

  bool get isOpen => next.isNotEmpty;
}

class Order {
  const Order({
    required this.id,
    required this.customerId,
    required this.formulationId,
    required this.volumeMl,
    required this.concentrationPct,
    this.price,
    required this.status,
    this.macerationStart,
    this.readyDate,
    required this.createdAt,
  });

  final int id;
  final int customerId;
  final int formulationId;
  final double volumeMl;
  final double concentrationPct;
  final double? price;
  final OrderStatus status;
  final DateTime? macerationStart;
  final DateTime? readyDate;
  final DateTime createdAt;

  factory Order.fromJson(Map<String, dynamic> j) => Order(
        id: j['id'] as int,
        customerId: j['customer_id'] as int,
        formulationId: j['formulation_id'] as int,
        volumeMl: _d(j['volume_ml']),
        concentrationPct: _d(j['concentration_pct']),
        price: _dn(j['price']),
        status: OrderStatus.parse(j['status'] as String),
        macerationStart: _dtn(j['maceration_start']),
        readyDate: _dtn(j['ready_date']),
        createdAt: _dt(j['created_at']),
      );
}

class OrderFeedback {
  const OrderFeedback({
    required this.rating,
    this.longevityRating,
    this.matchesBrief,
    this.wouldReorder,
    this.comments,
  });

  final int rating;
  final int? longevityRating;
  final int? matchesBrief;
  final bool? wouldReorder;
  final String? comments;

  factory OrderFeedback.fromJson(Map<String, dynamic> j) => OrderFeedback(
        rating: j['rating'] as int,
        longevityRating: j['longevity_rating'] as int?,
        matchesBrief: j['matches_brief'] as int?,
        wouldReorder: j['would_reorder'] as bool?,
        comments: j['comments'] as String?,
      );

  Map<String, dynamic> toJson() => {
        'rating': rating,
        if (longevityRating != null) 'longevity_rating': longevityRating,
        if (matchesBrief != null) 'matches_brief': matchesBrief,
        if (wouldReorder != null) 'would_reorder': wouldReorder,
        if (comments != null && comments!.isNotEmpty) 'comments': comments,
      };
}

// ------------------------------------------------------------ phase 4: insights

class FamilySuggestion {
  const FamilySuggestion({
    required this.code,
    required this.name,
    required this.score,
    required this.confidence,
    this.reasons = const [],
  });

  final String code;
  final String name;
  final double score;

  /// Relative to the top suggestion, 0–1.
  final double confidence;
  final List<String> reasons;

  factory FamilySuggestion.fromJson(Map<String, dynamic> j) => FamilySuggestion(
        code: j['code'] as String,
        name: j['name'] as String,
        score: _d(j['score']),
        confidence: _d(j['confidence']),
        reasons: (j['reasons'] as List? ?? const []).cast<String>(),
      );
}

class BriefSuggestions {
  const BriefSuggestions({
    this.families = const [],
    this.avoid = const [],
    this.matched = const [],
    this.negated = const [],
    this.historySessions = 0,
  });

  final List<FamilySuggestion> families;
  final List<FamilySuggestion> avoid;
  final List<String> matched;
  final List<String> negated;
  final int historySessions;

  bool get isEmpty => families.isEmpty && avoid.isEmpty;

  factory BriefSuggestions.fromJson(Map<String, dynamic> j) => BriefSuggestions(
        families: _list(j['families']).map(FamilySuggestion.fromJson).toList(),
        avoid: _list(j['avoid']).map(FamilySuggestion.fromJson).toList(),
        matched: (j['matched'] as List? ?? const []).cast<String>(),
        negated: (j['negated'] as List? ?? const []).cast<String>(),
        historySessions: j['history_sessions'] as int? ?? 0,
      );
}

class MaterialRank {
  const MaterialRank({
    required this.materialId,
    required this.name,
    this.abcFamily,
    required this.inStock,
    required this.liked,
    required this.disliked,
    this.avgScore,
    required this.rank,
  });

  final int materialId;
  final String name;
  final String? abcFamily;
  final bool inStock;
  final int liked;
  final int disliked;
  final double? avgScore;
  final double rank;

  int get rated => liked + disliked;

  factory MaterialRank.fromJson(Map<String, dynamic> j) => MaterialRank(
        materialId: j['material_id'] as int,
        name: j['name'] as String,
        abcFamily: j['abc_family'] as String?,
        inStock: j['in_stock'] as bool? ?? true,
        liked: j['liked'] as int,
        disliked: j['disliked'] as int,
        avgScore: _dn(j['avg_score']),
        rank: _d(j['rank']),
      );
}

class CountItem {
  const CountItem(this.key, this.label, this.count);
  final String key;
  final String label;
  final int count;

  factory CountItem.fromJson(Map<String, dynamic> j) =>
      CountItem(j['key'] as String, j['label'] as String, j['count'] as int);
}

class Stats {
  const Stats({
    required this.customers,
    required this.consultations,
    required this.formulations,
    required this.ordersTotal,
    required this.ordersByStatus,
    required this.revenue,
    required this.consultations30d,
    required this.orders30d,
    required this.feedbackCount,
    this.avgRating,
    this.avgLongevity,
    this.avgMatchesBrief,
    this.wouldReorderPct,
    this.topMaterials = const [],
    this.familiesLiked = const [],
    this.briefTerms = const [],
  });

  final int customers;
  final int consultations;
  final int formulations;
  final int ordersTotal;
  final Map<OrderStatus, int> ordersByStatus;
  final double revenue;
  final int consultations30d;
  final int orders30d;
  final int feedbackCount;
  final double? avgRating;
  final double? avgLongevity;
  final double? avgMatchesBrief;
  final double? wouldReorderPct;
  final List<MaterialRank> topMaterials;
  final List<CountItem> familiesLiked;
  final List<CountItem> briefTerms;

  int get openOrders => ordersByStatus.entries.where((e) => e.key.isOpen).fold(0, (a, e) => a + e.value);

  factory Stats.fromJson(Map<String, dynamic> j) {
    final fb = _m(j['feedback']);
    return Stats(
      customers: j['customers'] as int,
      consultations: j['consultations'] as int,
      formulations: j['formulations'] as int,
      ordersTotal: j['orders_total'] as int,
      ordersByStatus: _m(j['orders_by_status']).map((k, v) => MapEntry(OrderStatus.parse(k), v as int)),
      revenue: _d(j['revenue']),
      consultations30d: j['consultations_30d'] as int,
      orders30d: j['orders_30d'] as int,
      feedbackCount: fb['count'] as int,
      avgRating: _dn(fb['avg_rating']),
      avgLongevity: _dn(fb['avg_longevity']),
      avgMatchesBrief: _dn(fb['avg_matches_brief']),
      wouldReorderPct: _dn(fb['would_reorder_pct']),
      topMaterials: _list(j['top_materials']).map(MaterialRank.fromJson).toList(),
      familiesLiked: _list(j['families_liked']).map(CountItem.fromJson).toList(),
      briefTerms: _list(j['brief_terms']).map(CountItem.fromJson).toList(),
    );
  }
}
