// ============================================================
// ASKREATIF Perfumery Engine — Phase 8
// Real-World Formulation Engine
// ============================================================
// Converts mole fractions → mass fractions → gram weights.
// Supports batch scaling, density correction, mL output,
// concentration percentage, and lab-ready formulation sheets.
// ============================================================

import 'dart:math';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/evaporation.dart';

// ── Default densities (g/mL) at 25 °C ────────────────────
// Same values as backend/app/seed/materials.json, where the sources are.
// Solids and materials without a known density are left out.
const Map<String, double> _defaultDensities = {
  'Geraniol': 0.873,
  'Romandolide': 1.006,
  'Javanol': 0.945,
  'Benzyl Acetate': 1.051,
  'CIS-6-NONEAL': 0.845,
  'Iso E Super': 0.961,
  'Isoamyl Acetate': 0.866,
  'Benzaldehyde': 1.040,
  'Eugenol': 1.064,
  'Oenanthic Ether': 0.867,
  'Cis-3-Hexenyl Acetate': 0.897,
  'Dodecanal': 0.828,
  'Sandalmysore Core': 0.923,
  'a- ionone': 0.928,
  'Limonene': 0.838,
  'Frukton': 1.081,
  'Helvetolida': 0.938,
  'Hexyl Acetate': 0.869,
  'Hedione': 0.999,
  'Nerol': 0.876,
  'Citronellol': 0.852,
  'Octyl Acetate': 0.864,
  'Cinnamaldehyde': 1.045,
  'Bacdanol': 0.912,
  'Heptyl Acetate': 0.864,
  'Galaxolide': 1.039,
  'Linalool': 0.860,
  'Cedryl Acetate': 0.988,
  'Lily Aldehyde': 0.942,
  'Alpha Hexyl Cinnamaldehyde': 0.952,
  'Water': 0.997,
  'Ethanol': 0.785,
  'DPG': 1.018,
  'Linalyl Acetate': 0.895,
  'Alpha-Pinene': 0.859,
  'Beta-Pinene': 0.860,
  'Myrcene': 0.794,
  'Eucalyptol': 0.927,
  'Citral': 0.888,
  'Alpha-Terpineol': 0.935,
  'Carvone': 0.959,
  'Phenylethyl Alcohol': 1.020,
  'Phenylacetaldehyde': 1.034,
  'Ethyl Phenylacetate': 1.033,
  'Beta-Ionone': 0.946,
  'Anethole': 0.988,
  'Anisaldehyde': 1.119,
  'Methyl Salicylate': 1.184,
  'Octanal': 0.821,
  'Nonanal': 0.826,
  'Decanal': 0.830,
  'Trans-2-Hexenal': 0.845,
  'Ethyl Butyrate': 0.874,
  'Ethyl Isobutyrate': 0.865,
  'Ethyl Hexanoate': 0.869,
};

/// Density in g/mL, or null for solids and unknown materials: those are
/// weighed, never measured by volume.
double? densityForCompound(Compound c) => c.density ?? _defaultDensities[c.name];

// ── Formulation Entry ─────────────────────────────────────
class FormulationEntry {
  final String name;
  final bool isSolvent;
  final double moleFraction;
  final double massFraction; // 0–1
  final double massGram; // grams in batch
  final double? volumeMl; // mL in batch; null = weigh it (see density)
  final double concentrationPct; // w/w percent (0–100)
  final double? density; // g/mL; null for solids and unknown materials
  final double mw;

  const FormulationEntry({
    required this.name,
    required this.isSolvent,
    required this.moleFraction,
    required this.massFraction,
    required this.massGram,
    required this.volumeMl,
    required this.concentrationPct,
    required this.density,
    required this.mw,
  });
}

/// Approximate volume of the whole batch: the sum of the parts. Mixing
/// shrinkage is ignored and a part without a density counts as 1 g/mL.
double batchVolumeMl(List<FormulationEntry> entries) =>
    entries.fold(0.0, (a, e) => a + (e.volumeMl ?? e.massGram));

// ── Batch Formulation Builder ─────────────────────────────
/// Generates a full lab-ready formulation for a given batch mass.
/// Returns one [FormulationEntry] per compound (fragrance + solvent).
List<FormulationEntry> buildFormulation({
  required List<Compound> fragranceComps,
  required List<double> fragranceFractions,
  required List<Compound> solventComps,
  required List<double> solventRatios,
  required double totalSolventFraction,
  required double batchGram,
}) {
  if (fragranceComps.isEmpty) return [];

  // Combine all components
  final List<Compound> allComps = [...fragranceComps, ...solventComps];
  final List<double> allFractions = [
    ...fragranceFractions,
    ...solventRatios.map((r) => r * totalSolventFraction),
  ];

  final Set<String> solventNames = solventComps.map((c) => c.name).toSet();

  // MW-weighted mass fractions: w_i ∝ x_i × MW_i
  final List<double> wMW = [
    for (int i = 0; i < allComps.length; i++) allFractions[i] * allComps[i].mw,
  ];

  double totalWMW = wMW.fold(0.0, (a, b) => a + b);
  if (totalWMW <= 0) totalWMW = 1.0;

  final List<FormulationEntry> entries = [];

  for (int i = 0; i < allComps.length; i++) {
    final double massFrac = wMW[i] / totalWMW;
    final double massG = massFrac * batchGram;
    final double? density = densityForCompound(allComps[i]);
    final double? volMl = density == null ? null : massG / density;

    entries.add(
      FormulationEntry(
        name: allComps[i].name,
        isSolvent: solventNames.contains(allComps[i].name),
        moleFraction: allFractions[i],
        massFraction: massFrac,
        massGram: massG,
        volumeMl: volMl,
        concentrationPct: massFrac * 100.0,
        density: density,
        mw: allComps[i].mw,
      ),
    );
  }

  return entries;
}

// ── Plain-Text Lab Formulation Sheet ─────────────────────
/// Generates a human-readable lab formulation sheet string.
String generateFormulationSheet({
  required List<FormulationEntry> entries,
  required double batchGram,
  required String solventSystem,
  String? formulaName,
}) {
  final StringBuffer sb = StringBuffer();
  final String sep = '─' * 72;

  sb.writeln(
    '╔══════════════════════════════════════════════════════════════════╗',
  );
  sb.writeln(
    '║  ASKREATIF Perfumery Engine — Lab Formulation Sheet              ║',
  );
  sb.writeln(
    '╚══════════════════════════════════════════════════════════════════╝',
  );
  sb.writeln('Formula : ${formulaName ?? "Unnamed Formula"}');
  sb.writeln('Batch   : ${batchGram.toStringAsFixed(2)} g');
  sb.writeln('Solvent : $solventSystem');
  sb.writeln('Generated: ${DateTime.now().toLocal()}');
  sb.writeln(sep);

  sb.writeln(
    '${'Component'.padRight(26)}'
    '${'Mol%'.padLeft(6)}  '
    '${'w/w%'.padLeft(6)}  '
    '${'Mass (g)'.padLeft(10)}  '
    '${'Vol (mL)'.padLeft(9)}  '
    'Type',
  );
  sb.writeln(sep);

  // Fragrance rows
  sb.writeln('[FRAGRANCE COMPOUNDS]');
  for (final e in entries.where((e) => !e.isSolvent)) {
    sb.writeln(
      '${e.name.padRight(26)}'
      '${(e.moleFraction * 100).toStringAsFixed(2).padLeft(6)}  '
      '${e.concentrationPct.toStringAsFixed(2).padLeft(6)}  '
      '${e.massGram.toStringAsFixed(4).padLeft(10)}  '
      '${(e.volumeMl?.toStringAsFixed(4) ?? '-').padLeft(9)}  '
      'Fragrance',
    );
  }

  sb.writeln('');
  sb.writeln('[SOLVENT / CARRIER]');
  for (final e in entries.where((e) => e.isSolvent)) {
    sb.writeln(
      '${e.name.padRight(26)}'
      '${(e.moleFraction * 100).toStringAsFixed(2).padLeft(6)}  '
      '${e.concentrationPct.toStringAsFixed(2).padLeft(6)}  '
      '${e.massGram.toStringAsFixed(4).padLeft(10)}  '
      '${(e.volumeMl?.toStringAsFixed(4) ?? '-').padLeft(9)}  '
      'Solvent',
    );
  }

  sb.writeln(sep);

  final double totalMass = entries.fold(0.0, (a, e) => a + e.massGram);
  final double totalVol = batchVolumeMl(entries);

  sb.writeln(
    '${'TOTAL'.padRight(26)}'
    '${'100.00'.padLeft(6)}  '
    '${'100.00'.padLeft(6)}  '
    '${totalMass.toStringAsFixed(4).padLeft(10)}  '
    '${totalVol.toStringAsFixed(4).padLeft(9)}',
  );

  sb.writeln(sep);
  sb.writeln('Notes: Mole fractions from UNIFAC-optimised OV balancing.');
  sb.writeln('       Gram weights via MW-weighted conversion.');
  sb.writeln('       Volumes assume literature densities at 25 °C.');

  return sb.toString();
}

// ── Projected Longevity Estimate ─────────────────────────
/// Estimates hours until about 90 % of the odour value has gone, from the
/// OV-weighted rate at which the materials leave the dried film (evaporation
/// plus absorption, see evaporation.dart). [moleFractions] are those of the
/// fragrance materials in the finished perfume.
double projectedLongevityHours({
  required List<Compound> compounds,
  required List<double> moleFractions,
  required List<double> odorValues,
}) {
  if (compounds.isEmpty || odorValues.isEmpty) return 0.0;
  final double filmMoles = moleFractions.fold(0.0, (a, b) => a + b);

  final double totalOV = odorValues.fold(0.0, (a, b) => a + b);
  if (totalOV <= 0) return 0.0;

  double kEff = 0.0;
  for (int i = 0; i < compounds.length; i++) {
    final Compound c = compounds[i];
    final double k = evaporationConstant(c, filmMoles: filmMoles) + skinAbsorptionRate(c.mw);
    final double w = odorValues[i] / totalOV;
    kEff += w * k;
  }

  if (kEff <= 0) return 99.0;

  // t at which 90 % has decayed: N(t) = 0.10 × N(0)
  return -log(0.10) / kEff;
}
