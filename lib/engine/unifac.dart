// UNIFAC activity-coefficient model (Fredenslund, Hansen et al. 1991).
// Pure Dart: no Flutter imports, so it can run in a background isolate
// and be unit-tested directly.
import 'dart:math';

import 'package:askreatif_app/amn_selected_groups.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/group_params.dart';
import 'package:askreatif_app/unifac_decomposed.dart';

/// Reference temperature used throughout the app (25 °C).
const double unifacTemperature = 298.15;

/// Subgroups that share interaction parameters with another subgroup of the
/// same main group but have no row/column of their own in [amn].
const Map<String, String> _interactionAlias = {'CH-O': 'CH2O'};

/// Group interaction parameter a_mn (K), as used in Ψ_mn = exp(−a_mn / T).
///
/// NOTE: `amn_selected_groups.dart` stores the Hansen table transposed —
/// `amn["CH3"]["OH"]` holds 156.4, which is Hansen's a(OH→CH2), while
/// a(CH2→OH) = 986.5 sits in `amn["OH"]["CH3"]`. We therefore read
/// a_mn from `amn[n][m]`. Verified against experimental γ∞
/// (benzene in water ≈ 2400, ethanol in hexane ≈ 30–50); see
/// test/unifac_test.dart.
double _interaction(String m, String n) =>
    amn[_interactionAlias[n] ?? n]?[_interactionAlias[m] ?? m] ?? 0.0;

/// Combinatorial (ln γᶜ) and residual (ln γᴿ) parts per component.
class UnifacTerms {
  final List<double> lnGammaC;
  final List<double> lnGammaR;

  const UnifacTerms(this.lnGammaC, this.lnGammaR);

  List<double> get gammas => List.generate(lnGammaC.length, (i) {
    final double g = exp(lnGammaC[i] + lnGammaR[i]);
    return g.isFinite ? g : 1.0;
  });
}

UnifacTerms unifacTerms(
  List<Compound> comps,
  List<double> x, {
  double temperature = unifacTemperature,
}) {
  final int n = comps.length;

  // r and q per component
  final List<double> r = List.filled(n, 0.0);
  final List<double> q = List.filled(n, 0.0);
  for (int i = 0; i < n; i++) {
    comps[i].groups.forEach((group, count) {
      final params = groupParams[group];
      if (params != null) {
        r[i] += count * params[0];
        q[i] += count * params[1];
      }
    });
  }

  // Mixture averages r̄ and q̄
  double rBar = 0.0, qBar = 0.0;
  for (int i = 0; i < n; i++) {
    rBar += x[i] * r[i];
    qBar += x[i] * q[i];
  }

  // ln γᶜ with Vi = ri/r̄, Fi = qi/q̄
  final List<double> lnGC = List.filled(n, 0.0);
  for (int i = 0; i < n; i++) {
    if (rBar <= 0 || qBar <= 0) continue;
    final double vi = r[i] / rBar;
    final double fi = q[i] / qBar;
    if (vi <= 0 || fi <= 0) continue;
    lnGC[i] = 1.0 - vi + log(vi) - 5.0 * q[i] * (1.0 - vi / fi + log(vi / fi));
    if (!lnGC[i].isFinite) lnGC[i] = 0.0;
  }

  // ln γᴿ — standard group-contribution residual term
  final List<String> allGroups =
      {for (final c in comps) ...c.groups.keys}.toList();

  final Map<String, double> qk = {
    for (final g in allGroups) g: groupParams[g]?[1] ?? 0.0,
  };

  // Group mole fractions in the mixture
  final Map<String, double> xm = {for (final g in allGroups) g: 0.0};
  double totalGroupMoles = 0.0;
  for (int i = 0; i < n; i++) {
    comps[i].groups.forEach((g, count) {
      xm[g] = xm[g]! + count * x[i];
      totalGroupMoles += count * x[i];
    });
  }
  if (totalGroupMoles > 0) {
    for (final g in allGroups) {
      xm[g] = xm[g]! / totalGroupMoles;
    }
  }

  // Group surface fractions Θm in the mixture
  final double sumQX = allGroups.fold(0.0, (s, g) => s + qk[g]! * xm[g]!);
  final Map<String, double> thetaMix = {
    for (final g in allGroups) g: sumQX > 0 ? qk[g]! * xm[g]! / sumQX : 0.0,
  };

  // Ψmn = exp(-amn / T)
  final Map<String, Map<String, double>> psi = {
    for (final g1 in allGroups)
      g1: {
        for (final g2 in allGroups)
          g2: exp(-_interaction(g1, g2) / temperature),
      },
  };

  Map<String, double> lnGammaGroups(
    List<String> groups,
    Map<String, double> theta,
  ) {
    final Map<String, double> result = {};
    for (final k in groups) {
      double s1 = 0.0;
      for (final m in groups) {
        s1 += (theta[m] ?? 0.0) * (psi[m]?[k] ?? 1.0);
      }
      double s2 = 0.0;
      for (final m in groups) {
        double denom = 0.0;
        for (final nn in groups) {
          denom += (theta[nn] ?? 0.0) * (psi[nn]?[m] ?? 1.0);
        }
        if (denom > 0) {
          s2 += (theta[m] ?? 0.0) * (psi[k]?[m] ?? 1.0) / denom;
        }
      }
      final double val =
          (qk[k] ?? 0.0) * (1.0 - (s1 > 0 ? log(s1) : 0.0) - s2);
      result[k] = val.isFinite ? val : 0.0;
    }
    return result;
  }

  final Map<String, double> lnGkMix = lnGammaGroups(allGroups, thetaMix);

  // ln γᴿi = Σk νki · (ln Γk,mix − ln Γk,pure i)
  final List<double> lnGR = List.filled(n, 0.0);
  for (int i = 0; i < n; i++) {
    if (comps[i].groups.isEmpty) continue;
    final List<String> compGroups = comps[i].groups.keys.toList();
    final int totalGroupsI = comps[i].groups.values.fold(0, (a, b) => a + b);
    if (totalGroupsI == 0) continue;

    final Map<String, double> xiPure = {
      for (final g in compGroups)
        g: (comps[i].groups[g] ?? 0) / totalGroupsI.toDouble(),
    };
    final double sumQXi = compGroups.fold(
      0.0,
      (s, g) => s + (qk[g] ?? 0.0) * xiPure[g]!,
    );
    final Map<String, double> thetaPure = {
      for (final g in compGroups)
        g: sumQXi > 0 ? (qk[g] ?? 0.0) * xiPure[g]! / sumQXi : 0.0,
    };
    final Map<String, double> lnGkPure = lnGammaGroups(compGroups, thetaPure);

    double residual = 0.0;
    comps[i].groups.forEach((k, count) {
      residual += count * ((lnGkMix[k] ?? 0.0) - (lnGkPure[k] ?? 0.0));
    });
    lnGR[i] = residual.isFinite ? residual : 0.0;
  }

  return UnifacTerms(lnGC, lnGR);
}

/// Activity coefficients γᵢ for every component in [comps].
List<double> activityCoefficients(List<Compound> comps, List<double> x) =>
    unifacTerms(comps, x).gammas;

/// γᵢ split into combinatorial and residual parts (for the UI table).
List<UnifacDecomposed> unifacDecomposed(
  List<Compound> comps,
  List<double> x,
) {
  final terms = unifacTerms(comps, x);
  return List.generate(comps.length, (i) {
    final double lnG = terms.lnGammaC[i] + terms.lnGammaR[i];
    final double g = exp(lnG);
    return UnifacDecomposed(
      name: comps[i].name,
      moleFraction: x[i],
      lnGammaC: terms.lnGammaC[i],
      lnGammaR: terms.lnGammaR[i],
      lnGamma: lnG,
      gamma: g.isFinite ? g : 1.0,
    );
  });
}
