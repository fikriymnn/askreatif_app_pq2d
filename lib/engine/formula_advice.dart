// Diagnosis and replacement suggestions for the calculator.
//
// Dart port of backend/app/services/recommend.py, so the calculator works
// offline with the same rules as the consultant mode:
//
// 1. After solving, a fragrance material is
//    * too weak   — at the ceiling (50 % of the concentrate) and its OV/w still
//                   below the target level: it cannot be smelled enough;
//    * too strong — at the floor and its OV/w still above the target level:
//                   even the smallest dose is too loud.
// 2. Replacements are ranked from the catalogue:
//        score = 0.55 · profile cosine + 0.30 · strength fit + 0.15 · same role
//    Strength S = Psat · M / Thr. The ideal ratio r* puts the replacement in
//    the middle of its allowed range:
//        too strong (at floor, F× too high): r* = √(floor/ceiling) / F
//        too weak   (at ceiling, F× too low): r* = F · √(ceiling/floor)
//    fit = exp(−(log10(r / r*))² / (2 · 0.5²)).
//    When no single material is ≥ 0.7 similar, a pair whose summed profile
//    covers the original (often two families) is proposed.
// 3. The two best swaps per material are solved again.
// 4. Empty heart or base roles get addition suggestions.

import 'dart:math';

import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:askreatif_app/engine/ov_solver.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:askreatif_app/ifra_safety.dart' show isProhibitedMaterial;

const double adviceTolerance = 0.1; // |ln(OV/w) − mean| beyond which a stuck material is off target
const double singleSimilarity = 0.7;
const int checksPerMaterial = 2;
const int maxFlagged = 3;

enum AdviceStatus { ok, tooWeak, tooStrong }

/// Status of one fragrance material in a solved formula.
class MaterialStatus {
  const MaterialStatus(this.name, this.status, this.factor);

  final String name;
  final AdviceStatus status;

  /// How many times its OV/w is away from the target level (≥ 1).
  final double factor;

  bool get isOk => status == AdviceStatus.ok;

  String get label => switch (status) {
        AdviceStatus.tooWeak => 'Terlalu lemah',
        AdviceStatus.tooStrong => 'Terlalu kuat',
        AdviceStatus.ok => 'Sesuai',
      };

  String get message => switch (status) {
        AdviceStatus.tooWeak => 'Sudah di batas atas (50 % konsentrat) tapi masih ${_x(factor)} di bawah target. '
            'Butuh bahan yang lebih kuat.',
        AdviceStatus.tooStrong =>
          'Sudah di batas bawah tapi masih ${_x(factor)} di atas target. Butuh bahan yang lebih lemah.',
        AdviceStatus.ok => 'Sesuai target.',
      };
}

String _x(double f) => '${f >= 10 ? f.toStringAsFixed(0) : f.toStringAsFixed(1)}×';

/// Weights used by the calculator for [fragrances].
List<double> calculatorWeights(List<Compound> fragrances, bool useRoleWeights) =>
    useRoleWeights ? defaultWeightsFor(fragrances) : List.filled(fragrances.length, 1.0);

/// Diagnoses a solved formula (cheap: no extra solving).
List<MaterialStatus> diagnoseFormula({
  required List<Compound> fragrances,
  required List<double> fractions,
  required List<double> odorValues,
  required List<double> weights,
  required double totalSolventFraction,
}) {
  final n = fragrances.length;
  if (n == 0) return const [];
  final fragrant = 1 - totalSolventFraction;
  final floor = minFractionFor(fragrant);
  final ceiling = max(maxShareOfConcentrate * fragrant, fragrant / n);
  final logDev = [for (var i = 0; i < n; i++) log(max(odorValues[i], 1e-30) / weights[i])];
  final mean = logDev.reduce((a, b) => a + b) / n;
  return [
    for (var i = 0; i < n; i++)
      () {
        final dev = logDev[i] - mean;
        var status = AdviceStatus.ok;
        if (fractions[i] >= ceiling * (1 - 1e-6) && dev < -adviceTolerance) {
          status = AdviceStatus.tooWeak;
        } else if (fractions[i] <= floor * (1 + 1e-6) && dev > adviceTolerance) {
          status = AdviceStatus.tooStrong;
        }
        return MaterialStatus(fragrances[i].name, status, exp(dev.abs()));
      }(),
  ];
}

// ── Recommendations ──────────────────────────────────────────────────────

class SwapCheck {
  const SwapCheck({required this.score, required this.converged, required this.stuck, required this.improves});

  /// Largest |ln(OV/w) − level| after the swap (0 = all on target).
  final double score;
  final bool converged;
  final List<String> stuck;
  final bool improves;
}

class SwapCandidate {
  SwapCandidate({
    required this.name,
    required this.profile,
    required this.role,
    required this.similarity,
    required this.ratio,
    required this.score,
    required this.reason,
    this.partner,
  });

  final String name;
  String? partner;
  final Map<String, double> profile;
  final String role;
  double similarity;

  /// Strength per mole relative to the replaced material (0 for additions).
  final double ratio;
  final double score;
  String reason;
  SwapCheck? check;

  List<String> get names => [name, ?partner];
  String get label => partner == null ? name : '$name + $partner';
}

class MaterialAdvice {
  const MaterialAdvice(this.status, this.candidates);

  final MaterialStatus status;
  final List<SwapCandidate> candidates;
}

class AdditionAdvice {
  const AdditionAdvice({required this.role, required this.message, required this.candidates});

  final String role;
  final String message;
  final List<SwapCandidate> candidates;
}

class FormulaAdvice {
  const FormulaAdvice({required this.score, required this.materials, required this.additions});

  final double score;

  /// Only materials that are off target.
  final List<MaterialAdvice> materials;
  final List<AdditionAdvice> additions;

  bool get isEmpty => materials.isEmpty && additions.isEmpty;
}

/// Everything [recommendForFormula] needs; plain data so it can run in an
/// isolate (globals such as the synced catalogue are not shared there).
class FormulaAdviceInput {
  const FormulaAdviceInput({
    required this.fragrances,
    required this.solvents,
    required this.solventRatios,
    required this.useConcentration,
    required this.concentrationPct,
    required this.totalSolventFraction,
    required this.useRoleWeights,
    required this.catalogue,
    required this.profiles,
    this.maxCandidates = 3,
  });

  final List<Compound> fragrances;
  final List<Compound> solvents;
  final List<double> solventRatios;
  final bool useConcentration;
  final double concentrationPct;

  /// Used when [useConcentration] is false (PTD mode).
  final double totalSolventFraction;
  final bool useRoleWeights;

  /// Fragrance materials that may be suggested (solvents excluded).
  final List<Compound> catalogue;
  final Map<String, Map<String, double>> profiles;
  final int maxCandidates;
}

class _Solved {
  const _Solved(this.x, this.tsf, this.score, this.converged, this.ov, this.weights);

  final List<double> x;
  final double tsf;
  final double score;
  final bool converged;
  final List<double> ov;
  final List<double> weights;
}

_Solved _solve(FormulaAdviceInput inp, List<Compound> frag) {
  final w = calculatorWeights(frag, inp.useRoleWeights);
  late final OvSolverResult r;
  late final double tsf;
  if (inp.useConcentration) {
    final c = solveAtConcentration(ConcentrationSolveInput(
      fragrances: frag,
      solvents: inp.solvents,
      solventRatios: inp.solventRatios,
      concentrationPct: inp.concentrationPct,
      weights: w,
    ));
    r = c.result;
    tsf = c.totalSolventFraction;
  } else {
    tsf = inp.totalSolventFraction;
    r = solveOvBalance(OvSolverInput(
      fragrances: frag,
      solvents: inp.solvents,
      solventRatios: inp.solventRatios,
      totalSolventFraction: tsf,
      weights: w,
    ));
  }
  final gammas = activityCoefficients(
    [...frag, ...inp.solvents],
    [...r.fractions, ...inp.solventRatios.map((s) => s * tsf)],
  );
  final ov = odorValues(frag, r.fractions, gammas.sublist(0, frag.length));
  return _Solved(r.fractions, tsf, r.score, r.converged, ov, w);
}

double profileCosine(Map<String, double> a, Map<String, double> b) {
  var dot = 0.0;
  for (final k in {...a.keys, ...b.keys}) {
    dot += (a[k] ?? 0) * (b[k] ?? 0);
  }
  final na = sqrt(a.values.fold<double>(0, (s, v) => s + v * v));
  final nb = sqrt(b.values.fold<double>(0, (s, v) => s + v * v));
  return na > 0 && nb > 0 ? dot / (na * nb) : 0;
}

double compoundStrength(Compound c) => c.thr > 0 ? c.psat * c.mw / c.thr : 0;

class _Scored {
  const _Scored(this.c, this.score, this.similarity, this.ratio);

  final Compound c;
  final double score;
  final double similarity;
  final double ratio;
}

String _topLetters(Map<String, double> p, [int k = 2]) {
  final e = p.entries.toList()..sort((a, b) => b.value.compareTo(a.value));
  return e.take(k).map((x) => '${x.key} ${x.value.round()}%').join(', ');
}

/// Runs the diagnosis, ranks replacements and checks the best swaps.
/// Several solves: call it through `compute`.
FormulaAdvice recommendForFormula(FormulaAdviceInput inp) {
  Map<String, double> prof(Compound c) => inp.profiles[c.name] ?? const {};
  final base = _solve(inp, inp.fragrances);
  final statuses = diagnoseFormula(
    fragrances: inp.fragrances,
    fractions: base.x,
    odorValues: base.ov,
    weights: base.weights,
    totalSolventFraction: base.tsf,
  );
  final n = inp.fragrances.length;
  final fragrant = 1 - base.tsf;
  final floor = minFractionFor(fragrant);
  final ceiling = max(maxShareOfConcentrate * fragrant, fragrant / n);
  final inFormula = {for (final c in inp.fragrances) c.name};
  final pool = [
    for (final c in inp.catalogue)
      if (!inFormula.contains(c.name) && !isProhibitedMaterial(cas: c.cas, name: c.name)) c,
  ];

  List<_Scored> rank(List<Compound> from, Map<String, double> ref, Compound? orig, double? ideal, String? role) {
    final s0 = orig == null ? 0.0 : compoundStrength(orig);
    final out = <_Scored>[];
    for (final c in from) {
      final sim = profileCosine(ref, prof(c));
      final sc = compoundStrength(c);
      final ratio = s0 > 0 && sc > 0 ? sc / s0 : 0.0;
      final fit = ideal == null
          ? 0.5
          : (ratio > 0 ? exp(-pow(log(ratio / ideal) / ln10, 2) / (2 * 0.25)) : 0.0);
      final roleOk = role == null || roleForPsat(c.psat) == role ? 1.0 : 0.0;
      out.add(_Scored(c, 0.55 * sim + 0.30 * fit + 0.15 * roleOk, sim, ratio));
    }
    return out..sort((a, b) => b.score.compareTo(a.score));
  }

  String reason(_Scored s, bool forSwap) {
    final parts = <String>[];
    if (forSwap) {
      parts.add('profil mirip ${(100 * s.similarity).round()}% (${_topLetters(prof(s.c))})');
      if (s.ratio > 0) {
        parts.add(s.ratio >= 1
            ? '${s.ratio >= 2 ? s.ratio.toStringAsFixed(0) : s.ratio.toStringAsFixed(1)}× lebih kuat per mol'
            : '${s.ratio <= 0.5 ? (1 / s.ratio).toStringAsFixed(0) : (1 / s.ratio).toStringAsFixed(1)}× lebih lemah per mol');
      }
    } else {
      parts.add(_topLetters(prof(s.c)));
    }
    parts.add('peran ${roleForPsat(s.c.psat)}');
    return parts.join('; ');
  }

  SwapCandidate candidate(_Scored s, bool forSwap) => SwapCandidate(
        name: s.c.name,
        profile: prof(s.c),
        role: roleForPsat(s.c.psat),
        similarity: s.similarity,
        ratio: s.ratio,
        score: s.score,
        reason: reason(s, forSwap),
      );

  final flagged = [for (var i = 0; i < n; i++) if (!statuses[i].isOk) i]
    ..sort((a, b) => statuses[b].factor.compareTo(statuses[a].factor));

  final materials = <MaterialAdvice>[];
  for (final i in flagged) {
    final st = statuses[i];
    if (materials.length >= maxFlagged) {
      materials.add(MaterialAdvice(st, const []));
      continue;
    }
    final m = inp.fragrances[i];
    final ref = prof(m);
    final ideal = st.status == AdviceStatus.tooStrong
        ? sqrt(floor / ceiling) / st.factor
        : st.factor * sqrt(ceiling / floor);
    final role = roleForPsat(m.psat);
    final ranked = rank(pool, ref, m, ideal, role);
    final cands = [for (final s in ranked.take(inp.maxCandidates)) candidate(s, true)];

    // A pair (often two families) when nothing single is close enough.
    if (ranked.isNotEmpty && ranked.first.similarity < singleSimilarity && ref.isNotEmpty) {
      final first = ranked.first.c;
      final fp = prof(first);
      final residual = {
        for (final e in ref.entries)
          if (e.value - (fp[e.key] ?? 0) > 0) e.key: e.value - (fp[e.key] ?? 0),
      };
      if (residual.isNotEmpty) {
        final second = rank([for (final c in pool) if (c.name != first.name) c], residual, m, ideal, role)
            .where((s) => s.similarity > 0)
            .firstOrNull;
        if (second != null) {
          final sp = prof(second.c);
          final combo = {for (final k in {...fp.keys, ...sp.keys}) k: (fp[k] ?? 0) + (sp[k] ?? 0)};
          final sim = profileCosine(ref, combo);
          if (sim > ranked.first.similarity + 0.05) {
            final pair = candidate(ranked.first, true)
              ..partner = second.c.name
              ..similarity = sim
              ..reason = 'gabungan ${first.name} + ${second.c.name} menutup profil ${(100 * sim).round()}% '
                  '(${_topLetters(ref, 3)})';
            cands.insert(min(1, cands.length), pair);
          }
        }
      }
    }

    for (final c in cands.take(checksPerMaterial)) {
      final added = [for (final name in c.names) inp.catalogue.firstWhere((x) => x.name == name)];
      final frag = [...inp.fragrances]
        ..removeAt(i)
        ..insertAll(i, added);
      try {
        final r = _solve(inp, frag);
        final f = 1 - r.tsf;
        final lo = minFractionFor(f);
        final hi = max(maxShareOfConcentrate * f, f / frag.length);
        c.check = SwapCheck(
          score: r.score,
          converged: r.converged,
          stuck: [
            for (var k = 0; k < frag.length; k++)
              if (r.x[k] >= hi * (1 - 1e-6) || r.x[k] <= lo * (1 + 1e-6)) frag[k].name,
          ],
          improves: r.score < base.score - 0.01,
        );
      } catch (_) {
        c.check = null; // e.g. a UNIFAC pair without parameters
      }
    }
    // Checked swaps that end better first, then the rest by score.
    int rankOf(SwapCandidate c) => c.check == null ? 2 : (c.check!.improves ? 0 : 1);
    cands.sort((a, b) {
      final r = rankOf(a).compareTo(rankOf(b));
      if (r != 0) return r;
      if (a.check != null && b.check != null) return a.check!.score.compareTo(b.check!.score);
      return b.score.compareTo(a.score);
    });
    materials.add(MaterialAdvice(st, cands.take(inp.maxCandidates).toList()));
  }

  // Additions for empty heart / base roles.
  final present = {for (final c in inp.fragrances) roleForPsat(c.psat)};
  final mix = <String, double>{};
  for (var i = 0; i < n; i++) {
    prof(inp.fragrances[i]).forEach((k, v) => mix[k] = (mix[k] ?? 0) + base.ov[i] * v);
  }
  final additions = <AdditionAdvice>[];
  for (final role in const ['heart', 'base']) {
    if (present.contains(role)) continue;
    final ranked = rank([for (final c in pool) if (roleForPsat(c.psat) == role) c], mix, null, null, role);
    if (ranked.isEmpty) continue;
    additions.add(AdditionAdvice(
      role: role,
      message: role == 'base'
          ? 'Belum ada bahan base note; aroma akan cepat hilang.'
          : 'Belum ada bahan heart note; transisi dari top ke base akan kosong.',
      candidates: [for (final s in ranked.take(inp.maxCandidates)) candidate(s, false)],
    ));
  }
  return FormulaAdvice(score: base.score, materials: materials, additions: additions);
}
