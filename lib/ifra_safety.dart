// Safety check for a finished fine fragrance (IFRA Category 4, leave-on).
//
// Used by the offline calculator and by consultant mode. Every figure below
// was read from the source documents on 2026-12-23:
//
// * IFRA Standards, index of the 51st Amendment (30 June 2023), and the
//   individual standard of each restricted material. Limits are the maximum
//   concentration in the FINISHED product, Category 4 "fine fragrance".
//   https://ifrafragrance.org/standards-library
// * EU labelling of fragrance allergens: Regulation (EU) 2023/1545, and the
//   earlier list of 26 allergens (European Commission / SCCS).
//   Leave-on products: label above 0.001 %.
// * EU prohibition of CAS 80-54-6: Regulation (EU) 2021/1902, Annex II no.
//   1666, applies from 1 March 2022.
//
// This is a screening aid, not a safety assessment. Indonesian (BPOM) rules
// are not covered. Re-check the table whenever IFRA publishes an amendment.

/// What the sources say about one substance.
class SafetyRule {
  const SafetyRule(
    this.cas,
    this.name, {
    this.ifraMaxPct,
    this.rifmMaxPct,
    this.ifraStandard,
    this.needsAntioxidant = false,
    this.peroxideMax = 20,
    this.euAllergen = false,
    this.euProhibited = false,
  });

  final String cas;

  /// Name in the ASKREATIF catalogue; only used when a material has no CAS.
  final String name;

  /// IFRA Category 4 maximum, % w/w of the finished product.
  final double? ifraMaxPct;

  /// Stricter Category 4 maximum of a newer RIFM assessment that the IFRA
  /// standard does not follow (yet).
  final double? rifmMaxPct;

  /// File name of the standard the limit was read from.
  final String? ifraStandard;

  /// IFRA specification: peroxide value below [peroxideMax] mmol/L.
  final bool needsAntioxidant;
  final int peroxideMax;
  final bool euAllergen;
  final bool euProhibited;
}

const List<SafetyRule> safetyRules = [
  // Restricted by an IFRA standard.
  SafetyRule('80-54-6', 'Lily Aldehyde', ifraMaxPct: 1.4, ifraStandard: 'IFRA_STD_015', euProhibited: true),
  SafetyRule('100-52-7', 'Benzaldehyde', ifraMaxPct: 0.25, ifraStandard: 'IFRA_STD_007', euAllergen: true),
  SafetyRule('104-55-2', 'Cinnamaldehyde', ifraMaxPct: 0.25, ifraStandard: 'IFRA_STD_018', euAllergen: true),
  SafetyRule('91-64-5', 'Coumarin', ifraMaxPct: 1.5, ifraStandard: 'IFRA_STD_023', euAllergen: true),
  SafetyRule('106-02-5', 'Macrolide', ifraMaxPct: 2.4, ifraStandard: 'IFRA_STD_026'),
  SafetyRule('97-53-0', 'Eugenol', ifraMaxPct: 2.5, ifraStandard: 'IFRA_STD_035', euAllergen: true),
  SafetyRule('33704-61-9', 'Cashmeran', ifraMaxPct: 3.8, ifraStandard: 'IFRA_STD_028'),
  SafetyRule('106-24-1', 'Geraniol', ifraMaxPct: 4.7, ifraStandard: 'IFRA_STD_037', euAllergen: true),
  SafetyRule('101-86-0', 'Alpha Hexyl Cinnamaldehyde',
      // RIFM: Food Chem. Toxicol. 210 (2026) 115920, section X.
      ifraMaxPct: 9.9, rifmMaxPct: 8.8, ifraStandard: 'IFRA_STD_040', euAllergen: true),
  SafetyRule('106-22-9', 'Citronellol', ifraMaxPct: 12, ifraStandard: 'IFRA_STD_022', euAllergen: true),
  SafetyRule('54464-57-2', 'Iso E Super', ifraMaxPct: 20, ifraStandard: 'IFRA_STD_068', euAllergen: true),
  SafetyRule('6728-26-3', 'Trans-2-Hexenal', ifraMaxPct: 0.0077, ifraStandard: 'IFRA_STD_039'),
  SafetyRule('122-78-1', 'Phenylacetaldehyde', ifraMaxPct: 0.25, ifraStandard: 'IFRA_STD_073'),
  SafetyRule('99-49-0', 'Carvone', ifraMaxPct: 0.59, ifraStandard: 'IFRA_STD_016', euAllergen: true),
  SafetyRule('5392-40-5', 'Citral', ifraMaxPct: 0.6, ifraStandard: 'IFRA_STD_021', euAllergen: true),
  SafetyRule('123-11-5', 'Anisaldehyde', ifraMaxPct: 1.4, ifraStandard: 'IFRA_STD_054'),
  // IFRA specification only.
  SafetyRule('5989-27-5', 'Limonene', ifraStandard: 'IFRA_STD_186', needsAntioxidant: true, euAllergen: true),
  SafetyRule('78-70-6', 'Linalool', ifraStandard: 'IFRA_STD_187', needsAntioxidant: true, euAllergen: true),
  // "Pinacea derivatives": isolates from the pine family.
  SafetyRule('80-56-8', 'Alpha-Pinene',
      ifraStandard: 'IFRA_STD_184', needsAntioxidant: true, peroxideMax: 10, euAllergen: true),
  SafetyRule('127-91-3', 'Beta-Pinene',
      ifraStandard: 'IFRA_STD_184', needsAntioxidant: true, peroxideMax: 10, euAllergen: true),
  // No IFRA standard, but an EU label allergen.
  SafetyRule('115-95-7', 'Linalyl Acetate', euAllergen: true),
  SafetyRule('98-55-5', 'Alpha-Terpineol', euAllergen: true),
  SafetyRule('4180-23-8', 'Anethole', euAllergen: true),
  SafetyRule('119-36-8', 'Methyl Salicylate', euAllergen: true),
  SafetyRule('121-33-5', 'Vanillin', euAllergen: true),
  SafetyRule('89-78-1', 'Menthol', euAllergen: true),
  SafetyRule('1222-05-5', 'Galaxolide', euAllergen: true),
  // Looked up: not in the IFRA index and not found in the EU allergen lists.
  SafetyRule('236391-76-7', 'Romandolide'),
  SafetyRule('198404-98-7', 'Javanol'),
  SafetyRule('140-11-4', 'Benzyl Acetate'),
  SafetyRule('2277-19-2', 'CIS-6-NONEAL'),
  SafetyRule('123-92-2', 'Isoamyl Acetate'),
  SafetyRule('106-30-9', 'Oenanthic Ether'),
  SafetyRule('3681-71-8', 'Cis-3-Hexenyl Acetate'),
  SafetyRule('112-54-9', 'Dodecanal'),
  SafetyRule('28219-60-5', 'Sandalmysore Core'),
  SafetyRule('127-41-3', 'a- ionone'),
  SafetyRule('6413-10-1', 'Frukton'),
  SafetyRule('6790-58-5', 'Ambroxan'),
  SafetyRule('141773-73-1', 'Helvetolida'),
  SafetyRule('142-92-7', 'Hexyl Acetate'),
  SafetyRule('24851-98-7', 'Hedione'),
  SafetyRule('106-25-2', 'Nerol'),
  SafetyRule('112-14-1', 'Octyl Acetate'),
  SafetyRule('4707-47-5', 'Evernyl'),
  SafetyRule('28219-61-6', 'Bacdanol'),
  SafetyRule('112-06-1', 'Heptyl Acetate'),
  SafetyRule('1139-30-6', 'Caryophyllene Oxide'),
  SafetyRule('5986-55-0', 'Patchouli Alcohol'),
  SafetyRule('77-54-3', 'Cedryl Acetate'),
  SafetyRule('123-35-3', 'Myrcene'),
  SafetyRule('470-82-6', 'Eucalyptol'),
  SafetyRule('60-12-8', 'Phenylethyl Alcohol'),
  SafetyRule('101-97-3', 'Ethyl Phenylacetate'),
  SafetyRule('14901-07-6', 'Beta-Ionone'),
  SafetyRule('90-05-1', 'Guaiacol'),
  SafetyRule('124-13-0', 'Octanal'),
  SafetyRule('124-19-6', 'Nonanal'),
  SafetyRule('112-31-2', 'Decanal'),
  SafetyRule('105-54-4', 'Ethyl Butyrate'),
  SafetyRule('97-62-1', 'Ethyl Isobutyrate'),
  SafetyRule('123-66-0', 'Ethyl Hexanoate'),
];

/// EU label threshold for leave-on products, % w/w.
const double euAllergenLabelPct = 0.001;

/// One fragrance material of a finished product (leave solvents out).
class SafetyInput {
  const SafetyInput({required this.name, this.cas, required this.pct});

  final String name;
  final String? cas;

  /// % w/w of the finished product.
  final double pct;
}

enum AlertSeverity { info, warning, critical }

class SafetyAlert {
  const SafetyAlert({required this.severity, required this.message, this.materials = const []});

  final AlertSeverity severity;
  final String message;
  final List<String> materials;
}

/// CAS decides. The name only counts when there is no CAS, so a material that
/// merely shares a name is never cleared by mistake.
SafetyRule? safetyRuleFor({String? cas, required String name}) {
  final c = cas?.trim() ?? '';
  final n = name.trim().toLowerCase();
  for (final r in safetyRules) {
    if (c.isNotEmpty ? r.cas == c : r.name.toLowerCase() == n) return r;
  }
  return null;
}

/// True for materials that must not be offered in pickers or suggestions.
/// They stay in the catalogue so old formulas can still be opened. Keep in
/// step with backend/app/engine/regulatory.py.
bool isProhibitedMaterial({String? cas, required String name}) =>
    safetyRuleFor(cas: cas, name: name)?.euProhibited ?? false;

/// Checks a finished fine fragrance; most serious alerts first. Materials the
/// table does not know are reported, never silently passed.
List<SafetyAlert> checkFormulaSafety(List<SafetyInput> materials) {
  final critical = <SafetyAlert>[], warning = <SafetyAlert>[], info = <SafetyAlert>[];
  final names = <SafetyRule, List<String>>{};
  final totals = <SafetyRule, double>{};
  final unknown = <String>[];

  for (final m in materials) {
    if (m.pct <= 0) continue;
    final rule = safetyRuleFor(cas: m.cas, name: m.name);
    if (rule == null) {
      unknown.add(m.name);
      continue;
    }
    // The same substance under two names counts as one.
    (names[rule] ??= []).add(m.name);
    totals[rule] = (totals[rule] ?? 0) + m.pct;
  }

  final oxidise = <int, List<String>>{};
  final within = <String>[], label = <String>[], noStandard = <String>[];
  for (final MapEntry(key: rule, value: pct) in totals.entries) {
    final who = names[rule]!;
    final name = who.join(' + ');
    final max = rule.ifraMaxPct;
    if (rule.euProhibited) {
      critical.add(SafetyAlert(
        severity: AlertSeverity.critical,
        materials: who,
        message: '$name (CAS ${rule.cas}) dilarang dalam kosmetik di Uni Eropa sejak 1 Maret 2022. '
            'Ganti bahan ini.',
      ));
    }
    if (max != null) {
      if (pct > max + 1e-9) {
        critical.add(SafetyAlert(
          severity: AlertSeverity.critical,
          materials: who,
          message: '$name ${_pct(pct)} melebihi batas IFRA untuk parfum, yaitu ${_pct(max)} dari produk jadi.',
        ));
      } else {
        final rifm = rule.rifmMaxPct;
        if (rifm != null && pct > rifm + 1e-9) {
          warning.add(SafetyAlert(
            severity: AlertSeverity.warning,
            materials: who,
            message: '$name ${_pct(pct)} masih dalam batas IFRA, tetapi melebihi batas ${_pct(rifm)} '
                'dari penilaian RIFM 2026. Sebaiknya kurangi.',
          ));
        }
        within.add('$name ${_pct(pct)} (maks. ${_pct(max)})');
      }
    } else if (!rule.needsAntioxidant) {
      noStandard.add(name);
    }
    if (rule.needsAntioxidant) (oxidise[rule.peroxideMax] ??= []).add(name);
    if (rule.euAllergen && pct > euAllergenLabelPct) label.add(name);
  }

  if (unknown.isNotEmpty) {
    warning.add(SafetyAlert(
      severity: AlertSeverity.warning,
      materials: unknown,
      message: 'Belum ada data keamanan untuk: ${unknown.join(', ')}. '
          'Periksa dokumen IFRA dan SDS pemasok sebelum dipakai.',
    ));
  }
  void note(List<String> items, String message) {
    if (items.isNotEmpty) info.add(SafetyAlert(severity: AlertSeverity.info, message: message, materials: items));
  }

  note(within, 'Dalam batas IFRA: ${within.join(', ')}.');
  note(label, 'Alergen yang wajib ditulis di label untuk Uni Eropa: ${label.join(', ')}.');
  oxidise.forEach((max, names) => note(names, 'Mudah teroksidasi menjadi pemicu alergi: ${names.join(', ')}. '
      'IFRA mensyaratkan nilai peroksida di bawah $max mmol/L; antioksidan membantu.'));
  note(noStandard, 'Tidak punya standar IFRA (Amandemen 51): ${noStandard.join(', ')}. '
      'Ini bukan jaminan aman.');

  return [...critical, ...warning, ...info];
}

/// Shown under every result.
const String safetyDisclaimer = 'Pemeriksaan awal untuk parfum (IFRA Kategori 4) dan aturan label Uni Eropa. '
    'Aturan BPOM belum tercakup. Pastikan ke dokumen resmi sebelum menjual.';

String _pct(double v) {
  final digits = v >= 0.1 ? 2 : (v >= 0.001 ? 4 : 6);
  var s = v.toStringAsFixed(digits);
  s = s.replaceFirst(RegExp(r'\.?0+$'), '');
  return '${s.replaceFirst('.', ',')} %';
}
