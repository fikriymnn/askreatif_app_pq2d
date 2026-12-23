// ABC odour families and per-compound ABC profiles for the calculator.
//
// Family letters follow the ABC system (Dowthwaite / PerfumersWorld). The
// profiles below are ASKREATIF's own first estimates from common odour
// descriptors (Arctander 1969; The Good Scents Company), rounded to 10 %.
// They are NOT PerfumersWorld data. Keep them in sync with
// backend/app/seed/materials.json (`abc_profile`).

import 'dart:ui' show Color;

class AbcFamilyInfo {
  final String code;
  final String name;
  final String description;
  final Color color;
  const AbcFamilyInfo(this.code, this.name, this.description, this.color);
}

const List<AbcFamilyInfo> abcFamilies = [
  AbcFamilyInfo('A', 'Aliphatic', 'lemak, lilin, sabun, bersih', Color(0xFFB8A98A)),
  AbcFamilyInfo('B', 'iceBerg', 'dingin, mint, kamper', Color(0xFF6EC6D9)),
  AbcFamilyInfo('C', 'Citrus', 'segar, asam, kulit jeruk', Color(0xFFF2B33D)),
  AbcFamilyInfo('D', 'Dairy', 'susu, krim, mentega', Color(0xFFE8D6A8)),
  AbcFamilyInfo('E', 'Edible', 'kacang, sayur, gurih', Color(0xFFA77B4F)),
  AbcFamilyInfo('F', 'Fruity', 'buah manis-asam', Color(0xFFE8735A)),
  AbcFamilyInfo('G', 'Green', 'daun, rumput potong', Color(0xFF5FA855)),
  AbcFamilyInfo('H', 'Herbal', 'herba sejuk, lavender', Color(0xFF8FAE6B)),
  AbcFamilyInfo('I', 'Iris', 'violet, orris, bedak', Color(0xFF9C7BC4)),
  AbcFamilyInfo('J', 'Jasmine', 'melati, buah, berminyak', Color(0xFFF0D86E)),
  AbcFamilyInfo('K', 'Konifer', 'pinus, cemara', Color(0xFF3F7D5C)),
  AbcFamilyInfo('L', 'Light floral', 'bunga ringan, linalool', Color(0xFFB9D8EE)),
  AbcFamilyInfo('M', 'Muguet', 'lily of the valley, segar', Color(0xFFCFE6B8)),
  AbcFamilyInfo('N', 'Narcotic', 'bunga berat, ylang, sedap malam', Color(0xFFD9638C)),
  AbcFamilyInfo('O', 'Orchid', 'salisilat, bunga dalam', Color(0xFFC98BD6)),
  AbcFamilyInfo('P', 'Phenolic', 'fenol, obat, madu', Color(0xFF9E8E5E)),
  AbcFamilyInfo('Q', 'Balsam', 'resin, oriental', Color(0xFFB5652F)),
  AbcFamilyInfo('R', 'Rose', 'mawar, geranium', Color(0xFFE06C8A)),
  AbcFamilyInfo('S', 'Spice', 'rempah hangat, cengkeh, kayu manis', Color(0xFFC2452D)),
  AbcFamilyInfo('T', 'Smoky', 'asap, tar, terbakar', Color(0xFF5B5047)),
  AbcFamilyInfo('U', 'Animalic', 'hewani, kulit, amber', Color(0xFF8C5A3C)),
  AbcFamilyInfo('V', 'Vanilla', 'manis, vanila, tonka', Color(0xFFD9A35F)),
  AbcFamilyInfo('W', 'Woody', 'kayu, cedar, cendana', Color(0xFF8B6B47)),
  AbcFamilyInfo('X', 'Musk', 'musk lembut, sensual', Color(0xFFD7B5C9)),
  AbcFamilyInfo('Y', 'Mossy', 'lumut, tanah, marine', Color(0xFF6F8F7A)),
  AbcFamilyInfo('Z', 'Pelarut', 'hampir tanpa bau', Color(0xFFB0B0B0)),
];

AbcFamilyInfo abcFamily(String code) =>
    abcFamilies.firstWhere((f) => f.code == code, orElse: () => abcFamilies.last);

/// Compound name → ABC letter → share of the odour in % (totals 100).
const Map<String, Map<String, double>> abcProfiles = {
  'Geraniol': {'R': 70, 'C': 20, 'F': 10},
  'Romandolide': {'X': 80, 'F': 10, 'R': 10},
  'Cashmeran': {'W': 50, 'X': 30, 'Y': 10, 'S': 10},
  'Javanol': {'W': 80, 'X': 10, 'D': 10},
  'Benzyl Acetate': {'J': 60, 'F': 40},
  'Vanillin': {'V': 90, 'D': 10},
  'CIS-6-NONEAL': {'F': 50, 'G': 40, 'A': 10},
  'Iso E Super': {'W': 80, 'X': 10, 'Q': 10},
  'Isoamyl Acetate': {'F': 100},
  'Macrolide': {'X': 90, 'D': 10},
  'Benzaldehyde': {'F': 60, 'E': 40},
  'Eugenol': {'S': 80, 'P': 20},
  'Oenanthic Ether': {'F': 80, 'A': 10, 'G': 10},
  'Cis-3-Hexenyl Acetate': {'G': 70, 'F': 30},
  'Dodecanal': {'A': 90, 'C': 10},
  'Sandalmysore Core': {'W': 90, 'D': 10},
  'a- ionone': {'I': 70, 'W': 20, 'F': 10},
  'Limonene': {'C': 90, 'F': 10},
  'Frukton': {'F': 90, 'G': 10},
  'Ambroxan': {'U': 50, 'W': 30, 'X': 20},
  'Helvetolida': {'X': 70, 'F': 20, 'R': 10},
  'Hexyl Acetate': {'F': 80, 'G': 20},
  'Hedione': {'J': 70, 'C': 20, 'L': 10},
  'Nerol': {'R': 50, 'C': 40, 'F': 10},
  'Citronellol': {'R': 80, 'C': 10, 'G': 10},
  'Octyl Acetate': {'F': 60, 'C': 20, 'A': 20},
  'Cinnamaldehyde': {'S': 90, 'V': 10},
  'b-caryophyllenol': {'W': 70, 'S': 30},
  'Coumarin': {'V': 60, 'H': 30, 'D': 10},
  'Evernyl': {'Y': 90, 'W': 10},
  'Bacdanol': {'W': 90, 'X': 10},
  'Menthol': {'B': 90, 'H': 10},
  'Heptyl Acetate': {'F': 70, 'G': 20, 'A': 10},
  'Caryophyllene Oxide': {'W': 60, 'S': 20, 'Y': 20},
  'Galaxolide': {'X': 90, 'F': 10},
  'Linalool': {'L': 60, 'H': 20, 'C': 10, 'R': 10},
  'Patchouli Alcohol': {'W': 70, 'Y': 30},
  'Cedryl Acetate': {'W': 90, 'V': 10},
  'Lily Aldehyde': {'M': 80, 'G': 10, 'A': 10},
  'Alpha Hexyl Cinnamaldehyde': {'J': 70, 'N': 20, 'F': 10},
  'Water': {'Z': 100},
  'Ethanol': {'Z': 100},
  'DPG': {'Z': 100},
  'Linalyl Acetate': {'L': 50, 'C': 20, 'H': 20, 'F': 10},
  'Alpha-Pinene': {'K': 80, 'H': 10, 'C': 10},
  'Beta-Pinene': {'K': 70, 'W': 20, 'H': 10},
  'Myrcene': {'H': 40, 'C': 20, 'G': 20, 'Q': 20},
  'Eucalyptol': {'B': 80, 'H': 20},
  'Citral': {'C': 90, 'G': 10},
  'Alpha-Terpineol': {'L': 60, 'K': 20, 'H': 20},
  'Carvone': {'B': 60, 'H': 30, 'S': 10},
  'Phenylethyl Alcohol': {'R': 90, 'P': 10},
  'Phenylacetaldehyde': {'G': 50, 'P': 30, 'R': 20},
  'Ethyl Phenylacetate': {'P': 70, 'R': 20, 'F': 10},
  'Beta-Ionone': {'I': 70, 'W': 20, 'F': 10},
  'Anethole': {'S': 70, 'H': 20, 'V': 10},
  'Anisaldehyde': {'O': 40, 'V': 30, 'S': 30},
  'Methyl Salicylate': {'B': 50, 'P': 30, 'O': 20},
  'Guaiacol': {'T': 70, 'P': 30},
  'Octanal': {'C': 50, 'A': 40, 'G': 10},
  'Nonanal': {'A': 60, 'R': 20, 'C': 20},
  'Decanal': {'A': 60, 'C': 40},
  'Trans-2-Hexenal': {'G': 80, 'F': 20},
  'Ethyl Butyrate': {'F': 90, 'D': 10},
  'Ethyl Isobutyrate': {'F': 100},
  'Ethyl Hexanoate': {'F': 90, 'G': 10},
};

/// Profiles from the server catalogue (consultant edits); they win over
/// [abcProfiles]. Filled by compound_sync.dart.
final Map<String, Map<String, double>> abcProfileOverrides = {};

/// Profile of [name]; empty when unknown.
Map<String, double> abcProfileOf(String name) => abcProfileOverrides[name] ?? abcProfiles[name] ?? const {};

/// Letter with the largest share, or null.
String? mainAbcFamily(String name) {
  final p = abcProfileOf(name);
  if (p.isEmpty) return null;
  return p.entries.reduce((a, b) => b.value > a.value ? b : a).key;
}

/// % of [letter] in the odour of [name].
double abcShare(String name, String letter) => abcProfileOf(name)[letter] ?? 0;

/// Short label such as "C90 F10".
String abcProfileLabel(String name) {
  final e = abcProfileOf(name).entries.toList()
    ..sort((a, b) => b.value.compareTo(a.value));
  return e.map((x) => '${x.key}${x.value.round()}').join(' ');
}

/// ABC letter → % of the headspace, largest first.
///
/// Each compound is weighted by its odour value:
/// ABC[k] = Σ OVᵢ · Cᵢ[k] / 100, then scaled to 100 %.
/// Same formula as backend/app/engine/headspace.py.
Map<String, double> headspaceAbc(
  List<double> odorValues,
  List<Map<String, double>> profiles,
) {
  final acc = <String, double>{};
  for (var i = 0; i < odorValues.length && i < profiles.length; i++) {
    final ov = odorValues[i];
    if (!(ov > 0) || ov.isInfinite) continue;
    profiles[i].forEach((letter, share) {
      if (share > 0) acc[letter] = (acc[letter] ?? 0) + ov * share / 100;
    });
  }
  final total = acc.values.fold<double>(0, (a, b) => a + b);
  if (total <= 0) return const {};
  final entries = acc.entries.map((e) => MapEntry(e.key, e.value * 100 / total)).toList()
    ..sort((a, b) => b.value.compareTo(a.value));
  return Map.fromEntries(entries);
}
