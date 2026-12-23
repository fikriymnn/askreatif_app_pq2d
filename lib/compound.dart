/// A fragrance ingredient or solvent.
///
/// Units (consistent with the odour-value equation
/// OV = x·γ·psat·mw / (R·T·thr)):
/// * [mw]   – molar mass, g/mol
/// * [psat] – saturation vapour pressure at 25 °C, Pa
/// * [thr]  – odour detection threshold in air, g/m³
/// * [groups] – UNIFAC subgroup counts (keys of `groupParams`)
class Compound {
  final String name;
  final double mw;
  final double psat;
  final double thr;
  final Map<String, int> groups;

  /// CAS number from the server; null for built-in compounds, which the
  /// safety check recognises by name.
  final String? cas;

  /// True when [thr] is really a threshold in water, so computed amounts
  /// cannot be trusted (see threshold_note.dart).
  final bool thrInWater;

  /// True when no reference was found for [thr] (see threshold_note.dart).
  final bool thrUnverified;

  /// g/mL from the server; null for built-in compounds, solids and unknowns
  /// (see densityForCompound).
  final double? density;

  Compound({
    required this.name,
    required this.mw,
    required this.psat,
    required this.thr,
    required this.groups,
    this.cas,
    this.thrInWater = false,
    this.thrUnverified = false,
    this.density,
  });
}

/// Data bundled with the app (used until the server catalogue is synced).
final List<Compound> builtinCompounds = [
  Compound(
    name: "Geraniol",
    mw: 154.25,
    psat: 4.0, // Pa — Almeida et al., Int. J. Cosmet. Sci. 2021; was 2.67
    thr: 0.0000248, // g/m³ — Mata et al., AIChE J 52 (2006) Table 5
    groups: {"CH3": 3, "CH2": 3, "CH=C": 2, "OH": 1},
  ),
  Compound(
    name: "Romandolide",
    mw: 270.36,
    psat: 0.1,
    thr: 4e-7, // g/m³ — 0.4 ng/L, Liu et al., Eur. J. Org. Chem. 2016, 976; was 0.00004
    groups: {"CH3": 4, "CH2": 4, "CH": 2, "C": 1, "CH2COO": 2},
  ),
  Compound(
    name: "Cashmeran",
    mw: 206.32,
    psat: 1.24,
    thr: 8.9e-7, // g/m³ — 0.89 ng/L, Felker et al., Angew. Chem. Int. Ed. 2015, 54, 1960; was 0.00001
    groups: {"CH3": 5, "CH2": 2, "CH": 1, "C": 2, "C=C": 1, "CH2CO": 1},
  ),
  Compound(
    name: "Javanol",
    mw: 222.37,
    psat: 0.03,
    thr: 0.00000002,
    groups: {"CH3": 4, "CH2": 5, "CH": 3, "C": 3, "OH": 1},
  ),
  Compound(
    name: "Benzyl Acetate",
    mw: 150.18,
    psat: 0.219e2,
    thr: 3.32e-4, // g/m³ — Teixeira et al., Perfumery Radar 2.0, Table 3; was 1.66e-3
    groups: {"ACH": 5, "ACCH2": 1, "CH3COO": 1},
  ),
  Compound(
    name: "Vanillin",
    mw: 152.15,
    psat: 0.016, // Pa — Mata et al., AIChE J 52 (2006) Table 5
    thr: 1.87e-7, // g/m³ — Mata et al., AIChE J 52 (2006) Table 5
    groups: {"ACH": 3, "AC": 2, "ACOH": 1, "CHO": 1, "CH3O": 1},
  ),
  Compound(
    name: "CIS-6-NONEAL",
    mw: 140.23,
    psat: 60, // Using values closer to MATLAB
    thr: 1.4e-07, // g/m³ — 0.14 µg/m³, van Gemert 2011 p. 139; was 2e-11
    groups: {"CH3": 1, "CH2": 5, "CH=CH": 1, "CHO": 1},
  ),
  Compound(
    name: "Iso E Super",
    mw: 234.38,
    psat: 0.231,
    thr: 0.00000093,
    thrUnverified: true,
    groups: {"CH3": 4, "CH2": 5, "CH": 1, "C": 2, "C=C": 1, "CH3CO": 1},
  ),
  Compound(
    name: "Isoamyl Acetate",
    mw: 130.19,
    psat: 746.6, // Pa — 5.6 mmHg × 133.322 (Parchem); was 5.33, an mmHg-range value
    thr: 3.01e-4, // g/m³ — Teixeira, PhD thesis (2011) Table S1; was 0.002
    groups: {"CH3": 2, "CH2": 2, "CH": 1, "CH3COO": 1},
  ),
  Compound(
    name: "Macrolide",
    mw: 240.39,
    psat: 0.08,
    thr: 2.1e-6, // g/m³ — 2.1 ng/L, Gautschi et al., Chimia 2001, 55, 379; was 0.001
    groups: {"CH2": 13, "CH2COO": 1}, // ω-pentadecalactone, C15H28O2
  ),
  Compound(
    name: "Benzaldehyde",
    mw: 106.12,
    psat: 106, // Pa — Mata et al., Ind Eng Chem Res 44 (2005) Table 1
    thr: 1.99e-4, // g/m³ — Mata et al., Ind Eng Chem Res 44 (2005) Table 1
    groups: {"ACH": 5, "AC": 1, "CHO": 1},
  ),
  Compound(
    name: "Eugenol",
    mw: 164.2,
    psat: 3.01, // Pa — Almeida et al., Int. J. Cosmet. Sci. 2021; was 1.3
    thr: 8.06e-5, // g/m³ — Mata et al., Ind Eng Chem Res 44 (2005) Table 1
    groups: {"ACH": 3, "AC": 1, "ACOH": 1, "CH3O": 1, "ACCH2": 1, "CH2=CH": 1},
  ),
  Compound(
    name: "Oenanthic Ether",
    mw: 158.24,
    psat: 90.66, // Pa — 0.68 mmHg (EPI Suite via TGSC); was 0.0427
    thr: 0.00024, // g/m³ — 0.24 mg/m³, van Gemert 2011 p. 70; was 0.002 (water)
    groups: {"CH3": 2, "CH2": 5, "CH2COO": 1},
  ),
  Compound(
    name: "Cis-3-Hexenyl Acetate",
    mw: 142.2,
    psat: 162.65, // Pa — 1.22 mmHg × 133.322 (Parchem); was 2.14
    thr: 1.5e-05, // g/m³ — within 0.009–0.036 mg/m³, van Gemert 2011 p. 85
    groups: {"CH3": 1, "CH2": 3, "CH=CH": 1, "CH3COO": 1},
  ),
  Compound(
    name: "Dodecanal",
    mw: 184.32,
    psat: 1.99,
    thr: 3.3e-05, // g/m³ — 0.033 mg/m³, van Gemert 2011 p. 59; was 0.0005
    groups: {"CH3": 1, "CH2": 10, "CHO": 1},
  ),
  Compound(
    name: "Sandalmysore Core",
    mw: 194.31,
    psat: 0.128,
    thr: 1e-7, // g/m³ — 0.1 ng/L, Gautschi et al., Chimia 2001, 55, 379; was 0.051
    groups: {"CH3": 4, "CH2": 3, "CH": 1, "C": 1, "CH=C": 2, "OH": 1},
  ),
  Compound(
    name: "a- ionone",
    mw: 192.3,
    psat: 1.8,
    thr: 1.6e-06, // g/m³ — 1.6 µg/m³, van Gemert 2011 p. 175; was 0.00003 (water)
    groups: {
      "CH3": 3,
      "CH2": 2,
      "CH": 1,
      "C": 1,
      "CH=C": 1,
      "CH=CH": 1,
      "CH3CO": 1,
    },
  ),
  Compound(
    name: "Limonene",
    mw: 136.23,
    psat: 205, // Pa — Mata et al., AIChE J 52 (2006) Table 5
    thr: 2.45e-3, // g/m³ — Mata et al., AIChE J 52 (2006) Table 5
    groups: {"CH3": 2, "CH2": 3, "CH": 1, "CH2=C": 1, "CH=C": 1},
  ),
  Compound(
    name: "Frukton",
    mw: 174.19,
    psat: 29.2, // Pa — 0.219 mmHg × 133.322 (Parchem, est.); was 0.181
    thr: 0.00000406,
    thrUnverified: true,
    groups: {"CH3": 2, "CH2": 1, "C": 1, "CH2COO": 1, "CH2O": 2},
  ),
  Compound(
    name: "Ambroxan",
    mw: 236.39,
    psat: 1.25,
    thr: 0.0000029,
    groups: {"CH3": 4, "CH2": 6, "CH": 2, "C": 3, "CH2O": 1},
  ),
  Compound(
    name: "Helvetolida",
    mw: 284.44,
    psat: 1.33,
    thr: 1.1e-6, // g/m³ — 1.1 ng/L, Liu et al., Eur. J. Org. Chem. 2016, 976; was 0.0000017
    groups: {"CH3": 6, "CH2": 5, "CH": 1, "C": 2, "CH-O": 1, "CH2COO": 1},
  ),
  Compound(
    name: "Hexyl Acetate",
    mw: 144.21,
    psat: 176, // Pa at 25 °C (was 1.76e-5, exponent typo)
    thr: 2.62e-4, // g/m³ — Teixeira, PhD thesis (2011) Table S1; was 2e-9
    groups: {"CH3": 1, "CH2": 5, "CH3COO": 1},
  ),
  Compound(
    name: "Hedione",
    mw: 226.31,
    psat: 0.0947, // Pa — 0.00071 mmHg × 133.322 (Parchem); was 71e-5 (the mmHg figure)
    thr: 2.28e-6, // g/m³ — Teixeira, PhD thesis (2011) Table S1; was 1.5e-2
    groups: {"CH3": 2, "CH2": 5, "CH": 2, "CH2CO": 1, "CH2COO": 1},
  ),
  Compound(
    name: "Nerol",
    mw: 154.25,
    psat: 2.39,
    thr: 6e-5, // g/m³ — 60 ng/L, J. Agric. Food Chem. 2016, doi:10.1021/acs.jafc.6b04534; was 0.0000006
    groups: {"CH3": 3, "CH2": 3, "CH=C": 2, "OH": 1},
  ),
  Compound(
    name: "Citronellol",
    mw: 156.27,
    psat: 5.88, // Pa — Almeida et al., Int. J. Cosmet. Sci. 2021; was 8.6
    thr: 1e-5, // g/m³ — 10 ng/L, Food Chem. 2017, doi:10.1016/j.foodchem.2017.04.053; was 0.018
    groups: {"CH3": 3, "CH2": 4, "CH=C": 1, "CH": 1, "OH": 1},
  ),
  Compound(
    name: "Octyl Acetate",
    mw: 172.26,
    psat: 25.86,
    thr: 1.41e-4, // g/m³ — 20 ppb v/v at 25 °C, Physiol. Behav. 2008, doi:10.1016/j.physbeh.2008.09.021; was 0.00019
    groups: {"CH3": 1, "CH2": 7, "CH3COO": 1},
  ),
  Compound(
    name: "Cinnamaldehyde",
    mw: 132.16,
    psat: 3.85,
    thr: 4.42e-6, // g/m³ — Teixeira, PhD thesis (2011) Table S1; was 0.05
    groups: {"ACH": 5, "AC": 1, "CH=CH": 1, "CHO": 1},
  ),
  Compound(
    name: "b-caryophyllenol",
    mw: 222.37,
    psat: 0.2173,
    thr: 0.000845,
    thrUnverified: true,
    groups: {"CH3": 3, "CH2": 7, "CH": 2, "C": 3, "OH": 1},
  ),
  Compound(
    name: "Coumarin",
    mw: 146.14,
    psat: 0.13, // Pa — PubChem; was 1.33
    thr: 3.13e-6, // g/m³ — Teixeira, PhD thesis (2011) Table S1; was 0.034
    groups: {"ACH": 4, "AC": 2, "CH=CH": 1, "COO": 1},
  ),
  Compound(
    name: "Evernyl",
    mw: 196.2,
    psat: 0.002399,
    thr: 0.000000247,
    groups: {"CH3": 1, "ACH": 1, "AC": 1, "ACOH": 2, "ACCH3": 2, "COO": 1},
  ),
  Compound(
    name: "Bacdanol",
    mw: 208.34,
    psat: 0.142,
    thr: 0.00085,
    thrUnverified: true,
    groups: {"CH3": 4, "CH2": 4, "CH": 1, "C": 1, "CH=C": 2, "OH": 1},
  ),
  Compound(
    name: "Menthol",
    mw: 156.27,
    psat: 7.99,
    thr: 1.4e-4, // g/m³ — 0.022 ppm (upper estimate), Abraham et al., Chem. Senses 2012, Table 3; was 0.0021
    groups: {"CH3": 3, "CH2": 3, "CH": 4, "OH": 1},
  ),
  Compound(
    name: "Heptyl Acetate",
    mw: 158.24,
    psat: 67.99, // Pa — 0.51 mmHg × 133.322 (Parchem); was 0.1599
    thr: 0.00042, // g/m³ — a threshold in water (van Gemert 2011)
    thrInWater: true,
    groups: {"CH3": 1, "CH2": 6, "CH3COO": 1},
  ),
  Compound(
    name: "Caryophyllene Oxide",
    mw: 220.35,
    psat: 1,
    thr: 0.41,
    thrInWater: true,
    groups: {"CH3": 3, "CH2": 5, "CH": 2, "C": 2, "CH2=C": 1, "CH-O": 1},
  ),
  Compound(
    name: "Galaxolide",
    mw: 258.41,
    psat: 7.27e-2,
    thr: 9e-7,
    groups: {
      "CH3": 6,
      "CH": 1,
      "C": 2,
      "ACH": 2,
      "AC": 2,
      "ACCH2": 1,
      "ACCH": 1,
      "CH2O": 1,
    },
  ),
  Compound(
    name: "Linalool",
    mw: 154.25,
    psat: 21.3, // Pa — Almeida et al., Int. J. Cosmet. Sci. 2021; was 31
    thr: 1.26e-5, // g/m³ — Teixeira et al., Ind Eng Chem Res 50 (2011) 9390, Table 1
    groups: {"CH3": 3, "CH2": 2, "C": 1, "CH2=CH": 1, "CH=C": 1, "OH": 1},
  ),
  Compound(
    name: "Patchouli Alcohol",
    mw: 222.36,
    psat: 37e-3,
    thr: 9.3e-7, // g/m³ — 0.93 ng/L, van Beek & Joulain, Flavour Fragr. J. 2018, 33, 6; was 1.27e-9
    groups: {"CH3": 4, "CH2": 5, "CH": 3, "C": 3, "OH": 1},
  ),
  Compound(
    name: "Cedryl Acetate",
    mw: 264.41,
    psat: 29.33e-2,
    thr: 1.67e-7,
    thrUnverified: true,
    groups: {"CH3": 4, "CH2": 5, "CH": 3, "C": 3, "CH3COO": 1},
  ),
  Compound(
    name: "Lily Aldehyde",
    mw: 204.31,
    psat: 0.67,
    thr: 2.7e-7, // g/m³ — 0.27 ng/L, ScenTree (secondary source); was 2.7e-4
    groups: {
      "CH3": 4,
      "C": 1,
      "CH": 1,
      "ACH": 4,
      "AC": 1,
      "ACCH2": 1,
      "CHO": 1,
    },
  ),
  Compound(
    name: "Alpha Hexyl Cinnamaldehyde",
    mw: 216.32,
    psat: 0.0712, // Pa — RIFM 2026, EPI Suite estimate; was 3.85
    thr: 5e-2,
    thrUnverified: true,
    groups: {"CH3": 1, "CH2": 5, "CHO": 1, "CH=C": 1, "AC": 1, "ACH": 5},
  ),
  Compound(
    name: "Water",
    mw: 18.015,
    psat: 3169.9, // Pa at 25 °C (was 0.317)
    thr: 10,
    groups: {"H2O": 1},
  ),
  Compound(
    name: "Ethanol",
    mw: 46.07,
    psat: 7270, // Pa — Mata et al., AIChE J 52 (2006) Table 5
    thr: 5.53e-2, // g/m³ — Mata et al., AIChE J 52 (2006) Table 5
    groups: {"CH3": 1, "CH2": 1, "OH": 1},
  ),
  Compound(
    name: "DPG",
    mw: 134.17,
    psat: 4.25, // Pa — 0.0319 mmHg × 133.322 (TGSC SDS); was 0.013
    thr: 0.00143,
    groups: {"CH3": 2, "CH2": 1, "CH": 2, "OH": 2, "CH2O": 1},
  ),
  // Added 2026-12-23 from the literature; sources per field in
  // backend/app/seed/materials.json.
  Compound(
    name: "Linalyl Acetate",
    mw: 196.29,
    psat: 14.8, // Pa — PubChem
    thr: 0.000265, // g/m³ — Teixeira et al., Ind Eng Chem Res 50 (2011) 9390, Table 1
    groups: {"CH3": 3, "CH2": 2, "C": 1, "CH=C": 1, "CH2=CH": 1, "CH3COO": 1},
  ),
  Compound(
    name: "Alpha-Pinene",
    mw: 136.23,
    psat: 633, // Pa — Almeida et al. 2021
    thr: 0.000544, // g/m³ — Teixeira et al., Ind Eng Chem Res 50 (2011) 9390, Table 1
    groups: {"CH3": 3, "CH2": 2, "CH": 2, "C": 1, "CH=C": 1},
  ),
  Compound(
    name: "Beta-Pinene",
    mw: 136.23,
    psat: 391, // Pa — PubChem
    thr: 0.00018, // g/m³ — Nagata 2003 (detection), in van Gemert 2011
    groups: {"CH3": 2, "CH2": 3, "CH": 2, "C": 1, "CH2=C": 1},
  ),
  Compound(
    name: "Myrcene",
    mw: 136.23,
    psat: 279, // Pa — PubChem
    thr: 4.45e-05, // g/m³ — Buettner & Schieberle 2001, in van Gemert 2011
    groups: {"CH3": 2, "CH2": 2, "CH=C": 1, "CH2=C": 1, "CH2=CH": 1},
  ),
  Compound(
    name: "Eucalyptol",
    mw: 154.25,
    psat: 253, // Pa — Almeida et al. 2021
    thr: 4e-05, // g/m³ — Laska & Hudson 1991 (detection), in van Gemert 2011
    groups: {"CH3": 3, "CH2": 4, "C": 2, "CH-O": 1},
  ),
  Compound(
    name: "Citral",
    mw: 152.23,
    psat: 12, // Pa — PubChem
    thr: 2e-05, // g/m³ — Etzweiler et al. 1980, in van Gemert 2011
    groups: {"CH3": 3, "CH2": 2, "CH=C": 2, "CHO": 1},
  ),
  Compound(
    name: "Alpha-Terpineol",
    mw: 154.25,
    psat: 5.64, // Pa — PubChem
    thr: 2.08e-05, // g/m³ — Ferreira et al. 1998, in van Gemert 2011
    groups: {"CH3": 3, "CH2": 3, "CH": 1, "C": 1, "CH=C": 1, "OH": 1},
  ),
  Compound(
    name: "Carvone",
    mw: 150.22,
    psat: 13.7, // Pa — Almeida et al. 2021
    thr: 7.7e-06, // g/m³ — Langridge 2004 (orthonasal), in van Gemert 2011
    groups: {"CH3": 2, "CH2": 1, "CH": 1, "CH=C": 1, "CH2=C": 1, "CH2CO": 1},
  ),
  Compound(
    name: "Phenylethyl Alcohol",
    mw: 122.16,
    psat: 11.6, // Pa — PubChem
    thr: 1.6e-05, // g/m³ — Dalton et al. 2007 (detection), in van Gemert 2011
    groups: {"ACH": 5, "ACCH2": 1, "CH2": 1, "OH": 1},
  ),
  Compound(
    name: "Phenylacetaldehyde",
    mw: 120.15,
    psat: 52, // Pa — PubChem
    thr: 7.2e-07, // g/m³ — Von Ranson & Belitz 1992 (detection), in van Gemert 2011
    groups: {"ACH": 5, "ACCH2": 1, "CHO": 1},
  ),
  Compound(
    name: "Ethyl Phenylacetate",
    mw: 164.2,
    psat: 8, // Pa — PubChem
    thr: 6.6e-06, // g/m³ — Schieberle 1998, in van Gemert 2011
    groups: {"ACH": 5, "AC": 1, "CH2COO": 1, "CH2": 1, "CH3": 1},
  ),
  Compound(
    name: "Beta-Ionone",
    mw: 192.3,
    psat: 7.2, // Pa — PubChem
    thr: 1.2e-07, // g/m³ — Brenna et al. 2002, in van Gemert 2011
    groups: {"CH3": 3, "CH2": 3, "C": 1, "C=C": 1, "CH=CH": 1, "CH3CO": 1},
  ),
  Compound(
    name: "Anethole",
    mw: 148.2,
    psat: 6.67, // Pa — PubChem
    thr: 2.18e-05, // g/m³ — Langridge 2004 (orthonasal), in van Gemert 2011
    groups: {"CH3": 1, "CH=CH": 1, "ACH": 4, "AC": 2, "CH3O": 1},
  ),
  Compound(
    name: "Anisaldehyde",
    mw: 136.15,
    psat: 4.39, // Pa — PubChem
    thr: 1.4e-07, // g/m³ — Blank et al. 1989, in van Gemert 2011
    groups: {"ACH": 4, "AC": 2, "CHO": 1, "CH3O": 1},
  ),
  Compound(
    name: "Methyl Salicylate",
    mw: 152.15,
    psat: 4.57, // Pa — PubChem
    thr: 1.6e-05, // g/m³ — Etzweiler et al. 1980, in van Gemert 2011
    groups: {"ACH": 4, "AC": 1, "ACOH": 1, "COO": 1, "CH3": 1},
  ),
  Compound(
    name: "Guaiacol",
    mw: 124.14,
    psat: 13.7, // Pa — PubChem
    thr: 3.5e-07, // g/m³ — Atanasova et al. 2005 (detection), in van Gemert 2011
    groups: {"ACH": 4, "AC": 1, "ACOH": 1, "CH3O": 1},
  ),
  Compound(
    name: "Octanal",
    mw: 128.21,
    psat: 157, // Pa — PubChem
    thr: 8.8e-07, // g/m³ — Cometto-Muñiz & Abraham 2010 (detection), in van Gemert 2011
    groups: {"CH3": 1, "CH2": 6, "CHO": 1},
  ),
  Compound(
    name: "Nonanal",
    mw: 142.24,
    psat: 49.3, // Pa — PubChem
    thr: 3.1e-06, // g/m³ — Cometto-Muñiz & Abraham 2010 (detection), in van Gemert 2011
    groups: {"CH3": 1, "CH2": 7, "CHO": 1},
  ),
  Compound(
    name: "Decanal",
    mw: 156.26,
    psat: 13.7, // Pa — PubChem
    thr: 2.6e-06, // g/m³ — Nagata 2003 (detection), in van Gemert 2011
    groups: {"CH3": 1, "CH2": 8, "CHO": 1},
  ),
  Compound(
    name: "Trans-2-Hexenal",
    mw: 98.14,
    psat: 880, // Pa — PubChem
    thr: 0.0001, // g/m³ — Guth & Grosch 1991, in van Gemert 2011
    groups: {"CH3": 1, "CH2": 2, "CH=CH": 1, "CHO": 1},
  ),
  Compound(
    name: "Ethyl Butyrate",
    mw: 116.16,
    psat: 1710, // Pa — PubChem
    thr: 1.9e-07, // g/m³ — Nagata 2003 (detection), in van Gemert 2011
    groups: {"CH3": 2, "CH2": 2, "CH2COO": 1},
  ),
  Compound(
    name: "Ethyl Isobutyrate",
    mw: 116.16,
    psat: 3390, // Pa — PubChem
    thr: 1.1e-07, // g/m³ — Nagata 2003 (detection), in van Gemert 2011
    groups: {"CH3": 3, "CH2": 1, "CH": 1, "COO": 1},
  ),
  Compound(
    name: "Ethyl Hexanoate",
    mw: 144.21,
    psat: 208, // Pa — PubChem
    thr: 9e-06, // g/m³ — Guth 1997, in van Gemert 2011
    groups: {"CH3": 2, "CH2": 4, "CH2COO": 1},
  ),
];

enum SolventOption { waterEthanol, water, ethanol, dpg }

Map<SolventOption, String> solventNames = {
  SolventOption.waterEthanol: "Water + Ethanol",
  SolventOption.water: "Water",
  SolventOption.ethanol: "Ethanol",
  SolventOption.dpg: "DPG",
};

/// Compounds the calculator uses right now: [builtinCompounds], replaced by
/// the server catalogue once synced (see compound_sync.dart).
List<Compound> compounds = List.unmodifiable(builtinCompounds);
