import 'dart:math';

import 'package:askreatif_app/accord_intelligence.dart';
import 'package:askreatif_app/advanced_visualization_widgets.dart';
import 'package:askreatif_app/climate_model.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/compound_sync.dart';
import 'package:askreatif_app/consultant/format.dart' show fmtDate;
import 'package:askreatif_app/evaporation.dart';
import 'package:askreatif_app/formulation_engine.dart';
import 'package:askreatif_app/ml_data_layer.dart';
import 'package:askreatif_app/psycho_odor.dart';
import 'package:askreatif_app/unifac_decomposed.dart';
import 'package:askreatif_app/welcome_page.dart';
import 'package:askreatif_app/abc_compound_picker.dart';
import 'package:askreatif_app/abc_headspace_card.dart';
import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/engine/formula_advice.dart';
import 'package:askreatif_app/engine/odor_value.dart';
import 'package:askreatif_app/engine/ov_solver.dart';
import 'package:askreatif_app/engine/unifac.dart';
import 'package:askreatif_app/pw_roi_integration.dart';
import 'package:askreatif_app/classify_note.dart';
import 'package:askreatif_app/color_theme.dart';
import 'ifra_safety.dart';
import 'package:flutter/foundation.dart' show compute;
import 'package:material_ui/material_ui.dart';

class SolverPage extends StatefulWidget {
  const SolverPage({super.key});

  @override
  State<SolverPage> createState() => _SolverPageState();
}

class _SolverPageState extends State<SolverPage> with TickerProviderStateMixin {
  bool isLoading = false;
  double progressValue = 0.0;
  late AnimationController _sidebarController;

  SolventOption selectedSolvent = SolventOption.waterEthanol;
  /// Fragrance compounds in the formula, in the order they were added.
  /// Any number from 2 up to [maxCalculatorCompounds].
  final List<String> selectedCompounds = [];
  static const int maxCalculatorCompounds = 12;

  /// Solvent mole fraction for the PTD mode (slider). In concentration mode
  /// the solver finds it; the value actually used is [_lastTsf].
  double totalSolventFraction = 0.3;

  /// true: product concentration in mass % (same as consultant mode);
  /// false: solvent mole fraction, as in the Perfumery Ternary Diagram papers.
  bool _useConcentration = true;
  double concentrationPct = 18;

  /// Role weights top 2 : heart 1 : base 1 (backend default); off = equal OV (classic PTP).
  bool _useRoleWeights = true;

  /// Solvent mole fraction of the last result.
  double _lastTsf = 0.3;

  /// Last result, saved to the history only when "Simpan formula" is pressed.
  FormulaRecord? _pendingRecord;
  bool _recordSaved = false;

  /// Diagnosis of the last result (computed with it, no extra solving).
  List<MaterialStatus> _statuses = [];
  double _lastScore = 0;
  bool _lastConverged = true;

  /// Replacement suggestions: only when "Cari pengganti" is pressed.
  FormulaAdvice? _advice;
  bool _adviceLoading = false;

  /// Set after a swap/addition until the next calculation.
  String? _swapNote;
  double ethanolRatio = 0.4;
  double waterRatio = 0.6;

  List<double> fractions = [];
  String result = "";

  List<Compound> _lastSelectedList = [];
  List<double> _lastFractions = [];
  List<double> _lastOV = [];
  List<Compound> _lastSolvents = [];
  List<double> _lastSolventRatios = [];
  List<double> _lastSolventOVs = [];
  List<double> _lastGammas = [];
  List<ClimatePerformanceReport> _lastClimateReports = [];

  double batchMassGram = 100.0;
  late TextEditingController _batchController;
  List<Map<String, dynamic>> _gramComposition = [];

  // ── Phase 1/2: Evaporation trajectory ────────────────────
  List<EvaporationPoint> _trajectory = [];

  // ── Phase 3: ROI + dynamic notes (at t=0) ────────────────
  List<PwNoteState> _noteStates = [];
  List<String> _topAccords = [];

  // ── Phase 4/5: Psychophysical intensities ─────────────────
  // Hasil Phase 4/5 sudah dihitung tapi belum ditampilkan di UI.
  // ignore: unused_field
  List<double> _blendedIntensities = [];

  // ── Phase 6: Accord scores ────────────────────────────────
  List<AccordScore> _accordScores = [];

  // ── Phase 9: Safety alerts ────────────────────────────────
  List<SafetyAlert> _safetyAlerts = [];

  // ── Phase 10: selected time for evolution chart ───────────
  // (managed inside EvolutionChartWidget itself)

  @override
  void initState() {
    super.initState();
    _sidebarController = AnimationController(
      vsync: this,
      duration: Duration(milliseconds: 300),
      value: 1.0,
    );
    _batchController = TextEditingController(text: '100');
    CompoundCatalog.instance.status.addListener(_onCatalogChanged);
    // Only the copy saved on this device; the server is asked when the
    // refresh button is pressed.
    CompoundCatalog.instance.loadCache();
  }

  /// Server catalogue → this device. Quietly keeps the current data offline.
  Future<void> _refreshCatalog({bool fromUser = false}) async {
    final ok = await CompoundCatalog.instance.refresh();
    if (!mounted || !fromUser) return;
    final st = CompoundCatalog.instance.status.value;
    ScaffoldMessenger.of(context).showSnackBar(
      SnackBar(
        content: Text(
          ok
              ? 'Data bahan diperbarui dari server (${st.count} bahan).'
              : '${st.error ?? 'Gagal memperbarui.'} Kalkulator tetap memakai data yang ada.',
        ),
        backgroundColor: AppTheme.green800,
      ),
    );
  }

  /// Back to the welcome page. Older builds replaced the welcome page with
  /// the calculator, so fall back to opening it when there is nothing to pop.
  void _goBack() {
    final nav = Navigator.of(context);
    if (nav.canPop()) {
      nav.pop();
    } else {
      nav.pushReplacement(MaterialPageRoute(builder: (_) => const WelcomePage()));
    }
  }

  /// Adds the last result to the formula history (only on request).
  void _saveFormula() {
    final r = _pendingRecord;
    if (r == null || _recordSaved) return;
    FormulaHistoryStore.instance.add(r);
    setState(() => _recordSaved = true);
    ScaffoldMessenger.of(context).showSnackBar(
      SnackBar(content: Text('Formula disimpan ke riwayat.'), backgroundColor: AppTheme.green800),
    );
  }

  void _onCatalogChanged() {
    if (!mounted) return;
    setState(() {
      // A compound the new catalogue no longer has cannot stay in the formula.
      final names = {for (final c in compounds) c.name};
      selectedCompounds.removeWhere((n) => !names.contains(n));
    });
  }

  @override
  void dispose() {
    CompoundCatalog.instance.status.removeListener(_onCatalogChanged);
    _batchController.dispose();
    _sidebarController.dispose();
    super.dispose();
  }


  void generateRandomFractions() {
    final int filled = selectedCompounds.where((c) => c.isNotEmpty).length;
    if (filled == 0) return;
    Random random = Random();
    final int n = filled;
    final double available = 1.0 - totalSolventFraction;
    final double reserved = minFraction * n;
    List<double> temp = List.generate(n, (_) => random.nextDouble());
    double sum = temp.reduce((a, b) => a + b);
    fractions =
        temp
            .map((f) => minFraction + (f / sum) * (available - reserved))
            .toList();
  }

  List<UnifacDecomposed> _lastUnifacDecomposed = [];

  void solveEquations() async {
    final filled = selectedCompounds.where((c) => c.isNotEmpty).toList();
    if (filled.length < 2) {
      ScaffoldMessenger.of(context).showSnackBar(
        SnackBar(
          content: Text('Pilih minimal 2 senyawa terlebih dahulu'),
          backgroundColor: AppTheme.green800,
        ),
      );
      return;
    }

    setState(() {
      isLoading = true;
      progressValue = 0.0;
    });

    await Future.delayed(Duration(milliseconds: 50));

    List<Compound> selectedList =
        selectedCompounds
            .where((name) => name.isNotEmpty)
            .map((name) => compounds.firstWhere((c) => c.name == name))
            .toList();

    List<Compound> solvents = [];
    List<double> solventRatios = [];

    if (selectedSolvent case SolventOption.waterEthanol) {
      solvents = [
        compounds.firstWhere((c) => c.name == "Ethanol"),
        compounds.firstWhere((c) => c.name == "Water"),
      ];
      solventRatios = [ethanolRatio, waterRatio];
    } else if (selectedSolvent case SolventOption.water) {
      solvents = [compounds.firstWhere((c) => c.name == "Water")];
      solventRatios = [1.0];
    } else if (selectedSolvent case SolventOption.ethanol) {
      solvents = [compounds.firstWhere((c) => c.name == "Ethanol")];
      solventRatios = [1.0];
    } else if (selectedSolvent case SolventOption.dpg) {
      solvents = [compounds.firstWhere((c) => c.name == "DPG")];
      solventRatios = [1.0];
    }

    // Same solver as the backend (solver v2). Heavy UNIFAC iteration runs in a
    // background isolate (inline on web).
    final List<double> weights =
        _useRoleWeights ? defaultWeightsFor(selectedList) : List.filled(selectedList.length, 1.0);
    final OvSolverResult solved;
    final double tsf;
    if (_useConcentration) {
      final res = await compute(
        solveAtConcentration,
        ConcentrationSolveInput(
          fragrances: selectedList,
          solvents: solvents,
          solventRatios: solventRatios,
          concentrationPct: concentrationPct,
          weights: weights,
        ),
      );
      solved = res.result;
      tsf = res.totalSolventFraction;
    } else {
      tsf = totalSolventFraction;
      solved = await compute(
        solveOvBalance,
        OvSolverInput(
          fragrances: selectedList,
          solvents: solvents,
          solventRatios: solventRatios,
          totalSolventFraction: tsf,
          weights: weights,
        ),
      );
    }
    if (!mounted) return;
    final List<double> optimizedFractions = solved.fractions;

    List<double> totalFractions = [
      ...optimizedFractions,
      ...solventRatios.map((ratio) => ratio * tsf),
    ];
    List<Compound> totalCompounds = [...selectedList, ...solvents];
    List<double> gammas = activityCoefficients(
      totalCompounds,
      totalFractions,
    );
    List<double> ov = odorValues(
      selectedList,
      optimizedFractions,
      gammas.sublist(0, selectedList.length),
    );

    // Hitung decomposed UNIFAC untuk semua komponen (fragrance + solvent)
    _lastUnifacDecomposed = unifacDecomposed(
      totalCompounds,
      totalFractions,
    );

    String newResult = "PERFUME SOLUTION DETAILS:\n";
    newResult += "\n=== MOLE FRACTIONS ===\n";
    for (int i = 0; i < selectedList.length; i++) {
      newResult +=
          "${selectedList[i].name}: ${optimizedFractions[i].toStringAsFixed(4)}\n";
    }
    for (int i = 0; i < solvents.length; i++) {
      newResult +=
          "${solvents[i].name}: ${(solventRatios[i] * tsf).toStringAsFixed(4)}\n";
    }
    newResult += "\n=== TARGET ===\n";
    newResult += _useConcentration
        ? "Konsentrasi: ${concentrationPctOf(optimizedFractions, tsf, selectedList, solventRatios, solvents).toStringAsFixed(1)} % massa\n"
        : "Mode PTD (fraksi mol pelarut)\n";
    newResult += "Fraksi mol pelarut: ${tsf.toStringAsFixed(4)}\n";
    for (int i = 0; i < selectedList.length; i++) {
      newResult += "${selectedList[i].name}: ${_useRoleWeights ? roleForPsat(selectedList[i].psat) : 'sama'} · bobot ${weights[i].toStringAsFixed(0)}\n";
    }
    newResult += solved.converged
        ? "Seimbang\n"
        : "Belum seimbang (selisih maks ${exp(solved.score).toStringAsFixed(1)}×)\n";
    newResult += "\n=== ACTIVITY COEFFICIENTS ===\n";
    for (int i = 0; i < selectedList.length; i++) {
      newResult += "${selectedList[i].name}: ${gammas[i].toStringAsFixed(4)}\n";
    }
    for (int i = 0; i < solvents.length; i++) {
      newResult +=
          "${solvents[i].name}: ${gammas[selectedList.length + i].toStringAsFixed(4)}\n";
    }
    newResult += "\n=== ODOR VALUES ===\n";
    for (int i = 0; i < selectedList.length; i++) {
      newResult += "${selectedList[i].name}: ${ov[i].toStringAsFixed(4)}\n";
    }
    final List<double> solventOVsList = [
      for (int i = 0; i < solvents.length; i++)
        solventOdorValue(
          solvent: solvents[i],
          fraction: solventRatios[i] * tsf,
          fragrances: selectedList,
          fragranceFractions: optimizedFractions,
        ),
    ];
    newResult += "\n=== SOLVENT ODOR VALUES ===\n";
    for (int i = 0; i < solvents.length; i++) {
      newResult +=
          "${solvents[i].name}: ${solventOVsList[i].toStringAsFixed(6)}\n";
    }
    // newResult += "\n=== UNIFAC DECOMPOSED (lnγC & lnγR) ===\n";
    // newResult +=
    //     "${'Senyawa'.padRight(22)} ${'x'.padLeft(7)} ${'lnγC'.padLeft(9)} ${'lnγR'.padLeft(9)} ${'lnγ'.padLeft(9)} ${'γ'.padLeft(9)}\n";
    // newResult += "${'─' * 70}\n";

    // // Fragrance compounds
    // for (int i = 0; i < selectedList.length; i++) {
    //   final d = _lastUnifacDecomposed[i];
    //   newResult +=
    //       "${d.name.padRight(22)} "
    //       "${d.moleFraction.toStringAsFixed(4).padLeft(7)} "
    //       "${d.lnGammaC.toStringAsFixed(4).padLeft(9)} "
    //       "${d.lnGammaR.toStringAsFixed(4).padLeft(9)} "
    //       "${d.lnGamma.toStringAsFixed(4).padLeft(9)} "
    //       "${d.gamma.toStringAsFixed(4).padLeft(9)}\n";
    // }
    // // Solvents
    // for (int i = 0; i < solvents.length; i++) {
    //   final d = _lastUnifacDecomposed[selectedList.length + i];
    //   newResult +=
    //       "${d.name.padRight(22)} "
    //       "${d.moleFraction.toStringAsFixed(4).padLeft(7)} "
    //       "${d.lnGammaC.toStringAsFixed(4).padLeft(9)} "
    //       "${d.lnGammaR.toStringAsFixed(4).padLeft(9)} "
    //       "${d.lnGamma.toStringAsFixed(4).padLeft(9)} "
    //       "${d.gamma.toStringAsFixed(4).padLeft(9)}\n";
    // }

    final statuses = diagnoseFormula(
      fragrances: selectedList,
      fractions: optimizedFractions,
      odorValues: ov,
      weights: weights,
      totalSolventFraction: tsf,
    );

    _lastSelectedList = selectedList;
    _lastFractions = optimizedFractions;
    _lastOV = ov;
    List<ClimatePerformanceReport> climateReports =
        presetClimates
            .map(
              (climate) => evaluateClimatePerformance(
                fragranceComps: selectedList,
                moleFractions: optimizedFractions,
                odorValues: ov,
                climate: climate,
              ),
            )
            .toList();
    _lastSolvents = solvents;
    _lastSolventRatios = solventRatios;
    _lastSolventOVs = solventOVsList;
    _lastGammas = gammas.sublist(0, selectedList.length); // ← tambah ini

    setState(() {
      result = newResult; // ← ADD THIS LINE (was missing)
      isLoading = false;
      _statuses = statuses;
      _lastScore = solved.score;
      _lastConverged = solved.converged;
      _advice = null;
      _swapNote = null;
      // ── Phase 1+2: Build evaporation trajectory ───────────
      _trajectory = computeEvaporationTrajectory(
        compounds: selectedList,
        x0: optimizedFractions,
        gammaFn:
            (xt) => activityCoefficients(
              [...selectedList, ...solvents],
              [...xt, ...solventRatios.map((r) => r * tsf)],
            ).sublist(0, selectedList.length),
      );

      // ── Phase 3: ROI + dynamic note states at t=0 ─────────
      _noteStates = classifyWithPwData(
        compounds: selectedList,
        moleFractions:
            optimizedFractions, // ← must be same length as selectedList
        t: 0.0,
      );
      _topAccords = topAccordNames(selectedList, optimizedFractions);

      // ── Phase 4+5: Psychophysical intensities ─────────────
      // Use headspace at t=0 from trajectory
      final List<double> hsConc =
          _trajectory.isNotEmpty
              ? _trajectory.first.headspaceConc
              : List.filled(selectedList.length, 0.0);
      final List<double> rawI = intensityVector(
        compounds: selectedList,
        headspaceConc: hsConc,
      );
      _blendedIntensities = blendedIntensity(
        compounds: selectedList,
        rawIntensities: rawI,
      );

      // ── Phase 6: Accord scores ─────────────────────────────
      _accordScores = scoreAccords(
        compounds: selectedList,
        moleFractions: optimizedFractions,
      );

      // ── Phase 8: Enhanced gram formulation ────────────────
      // (replaces/extends the existing calculateGramComposition)
      final List<FormulationEntry> formulationEntries = buildFormulation(
        fragranceComps: selectedList,
        fragranceFractions: optimizedFractions,
        solventComps: solvents,
        solventRatios: solventRatios,
        totalSolventFraction: tsf,
        batchGram: batchMassGram,
      );

      // ── Phase 9: IFRA / safety check ──────────────────────
      final FormulaSafetyChecker checker = FormulaSafetyChecker(
        category: IfraCategory.cat1, // adjust per product type
      );
      _safetyAlerts = checker.check(
        compoundNames: formulationEntries.map((e) => e.name).toList(),
        massFractionsPct:
            formulationEntries.map((e) => e.concentrationPct).toList(),
      );

      // ── Phase 7: Store formula record ─────────────────────
      final double longevity = projectedLongevityHours(
        compounds: selectedList,
        odorValues: ov,
      );
      final List<double> nRoi = normalisedPwRoi(
        compounds: selectedList,
        moleFractions: optimizedFractions, // ← same here
      );
      final List<double> ovSafeForStore =
          ov
              .map((v) => (v <= 0 || v.isNaN || v.isInfinite) ? 1e-30 : v)
              .toList();
      final double ovBal = ovBalance([for (int i = 0; i < ovSafeForStore.length; i++) ovSafeForStore[i] / weights[i]]);

      // Kept until the user presses "Simpan formula".
      _lastTsf = tsf;
      _recordSaved = false;
      _pendingRecord = (
        FormulaRecord(
          id: DateTime.now().millisecondsSinceEpoch.toString(),
          createdAt: DateTime.now(),
          solventSystem: solventNames[selectedSolvent]!,
          totalSolventFraction: tsf,
          compoundNames: selectedList.map((c) => c.name).toList(),
          moleFractions: optimizedFractions,
          activityCoefficients: gammas.sublist(0, selectedList.length),
          odorValues: ov,
          roiWeights: nRoi,
          headspaceConc: hsConc,
          topAccords: _topAccords,
          accordBalance: accordBalance(selectedList, optimizedFractions),
          projectedLongevityHours: longevity,
          ovBalance: ovBal,
        )
      );
      progressValue = 1.0;
      _lastClimateReports = climateReports;
    });

    _gramComposition = gramComposition(
      fragranceComps: selectedList,
      fragranceFractions: optimizedFractions,
      solventComps: solvents,
      solventRatios: solventRatios,
      totalSolventFraction: tsf,
      batchGram: batchMassGram,
    );
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      backgroundColor: AppTheme.bg,
      body: Column(
        children: [
          _buildTopBar(),
          Expanded(
            child: Row(
              children: [
                // LEFT SIDEBAR
                _buildSidebar(),
                // MAIN CONTENT
                Expanded(child: _buildMainContent()),
              ],
            ),
          ),
        ],
      ),
    );
  }

  Widget _buildTopBar() {
    return Container(
      height: 56,
      decoration: BoxDecoration(
        color: AppTheme.bgSurface,
        border: Border(bottom: BorderSide(color: AppTheme.border, width: 1)),
      ),
      child: Padding(
        padding: EdgeInsets.symmetric(horizontal: 24),
        child: Row(
          children: [
            IconButton(
              tooltip: 'Kembali ke beranda',
              onPressed: _goBack,
              icon: Icon(Icons.arrow_back, color: AppTheme.textSecondary, size: 20),
            ),
            SizedBox(width: 4),
            // Logo
            Container(
              width: 32,
              height: 32,
              decoration: BoxDecoration(
                shape: BoxShape.circle,
                gradient: AppTheme.primaryGradient,
                border: Border.all(color: AppTheme.green400.withValues(alpha: 0.5)),
              ),
              child: Center(
                child: Text(
                  'ask',
                  style: TextStyle(
                    fontFamily: AppTheme.fontSerif,
                    color: Colors.white,
                    fontSize: 14,
                    fontStyle: FontStyle.italic,
                  ),
                ),
              ),
            ),
            SizedBox(width: 12),
            Text(
              'ASKREATIF Essential Oil',
              style: TextStyle(
                fontFamily: AppTheme.fontSerif,
                color: AppTheme.textPrimary,
                fontSize: 15,
                letterSpacing: 1,
              ),
            ),
            Container(
              margin: EdgeInsets.symmetric(horizontal: 16),
              width: 1,
              height: 20,
              color: AppTheme.border,
            ),
            Text(
              'POS Calculator',
              style: TextStyle(color: AppTheme.textSecondary, fontSize: 13),
            ),
            Spacer(),
            if (isLoading) ...[
              SizedBox(
                width: 200,
                child: Column(
                  mainAxisAlignment: MainAxisAlignment.center,
                  children: [
                    ClipRRect(
                      borderRadius: BorderRadius.circular(2),
                      child: LinearProgressIndicator(
                        // null = indeterminate while the solver runs
                        value: progressValue > 0 ? progressValue : null,
                        backgroundColor: AppTheme.border,
                        color: AppTheme.green400,
                        minHeight: 3,
                      ),
                    ),
                    SizedBox(height: 3),
                    Text(
                      progressValue > 0
                          ? 'Menghitung... ${(progressValue * 100).toStringAsFixed(0)}%'
                          : 'Menghitung...',
                      style: TextStyle(
                        color: AppTheme.textSecondary,
                        fontSize: 10,
                      ),
                    ),
                  ],
                ),
              ),
              SizedBox(width: 16),
            ],
            _StatusDot(label: 'UNIFAC Ready', active: !isLoading),
          ],
        ),
      ),
    );
  }

  Widget _buildSidebar() {
    return Container(
      width: 300,
      decoration: BoxDecoration(
        color: AppTheme.bgSurface,
        border: Border(right: BorderSide(color: AppTheme.border, width: 1)),
      ),
      child: Column(
        children: [
          // Sidebar header
          Container(
            padding: EdgeInsets.all(20),
            child: Row(
              children: [
                Icon(Icons.tune, color: AppTheme.green400, size: 16),
                SizedBox(width: 8),
                Text(
                  'PARAMETER',
                  style: TextStyle(
                    color: AppTheme.green400,
                    fontSize: 11,
                    letterSpacing: 2,
                    fontWeight: FontWeight.w600,
                  ),
                ),
              ],
            ),
          ),
          Divider(color: AppTheme.border, height: 1),

          Expanded(
            child: SingleChildScrollView(
              padding: EdgeInsets.all(16),
              child: Column(
                crossAxisAlignment: CrossAxisAlignment.start,
                children: [
                  // Compound selection
                  _SectionLabel(
                    label: 'SENYAWA PEWANGI',
                    icon: Icons.science_outlined,
                  ),
                  SizedBox(height: 6),
                  _CatalogStatusRow(
                    status: CompoundCatalog.instance.status.value,
                    onRefresh: () => _refreshCatalog(fromUser: true),
                  ),
                  SizedBox(height: 10),
                  _buildCompoundList(),

                  SizedBox(height: 20),
                  _SectionLabel(
                    label: 'PELARUT',
                    icon: Icons.water_drop_outlined,
                  ),
                  SizedBox(height: 10),

                  // Solvent dropdown
                  Container(
                    padding: EdgeInsets.symmetric(horizontal: 12, vertical: 4),
                    decoration: BoxDecoration(
                      color: AppTheme.bgCard,
                      borderRadius: BorderRadius.circular(4),
                      border: Border.all(color: AppTheme.border),
                    ),
                    child: DropdownButton<SolventOption>(
                      isExpanded: true,
                      value: selectedSolvent,
                      dropdownColor: AppTheme.bgCard,
                      underline: SizedBox(),
                      style: TextStyle(
                        color: AppTheme.textPrimary,
                        fontSize: 13,
                      ),
                      iconEnabledColor: AppTheme.green400,
                      onChanged: (newValue) {
                        setState(() {
                          selectedSolvent = newValue!;
                          if (newValue == SolventOption.waterEthanol) {
                            waterRatio = 0.6;
                            ethanolRatio = 0.4;
                          }
                        });
                      },
                      items:
                          SolventOption.values
                              .map(
                                (option) => DropdownMenuItem(
                                  value: option,
                                  child: Text(solventNames[option]!),
                                ),
                              )
                              .toList(),
                    ),
                  ),

                  SizedBox(height: 16),

                  // Solvent config card
                  Container(
                    padding: EdgeInsets.all(14),
                    decoration: BoxDecoration(
                      color: AppTheme.bgCard,
                      borderRadius: BorderRadius.circular(4),
                      border: Border.all(color: AppTheme.border),
                    ),
                    child: Column(
                      crossAxisAlignment: CrossAxisAlignment.start,
                      children: [
                        if (selectedSolvent == SolventOption.waterEthanol) ...[
                          Text(
                            'Rasio Water : Ethanol',
                            style: TextStyle(
                              color: AppTheme.textSecondary,
                              fontSize: 11,
                              letterSpacing: 0.5,
                            ),
                          ),
                          SizedBox(height: 8),
                          _WaterEthanolBar(
                            waterRatio: waterRatio,
                            ethanolRatio: ethanolRatio,
                          ),
                          SliderTheme(
                            data: SliderThemeData(
                              trackHeight: 2,
                              activeTrackColor: AppTheme.green400,
                              inactiveTrackColor: AppTheme.border,
                              thumbColor: AppTheme.green400,
                              overlayColor: AppTheme.green400.withValues(alpha: 0.1),
                              thumbShape: RoundSliderThumbShape(
                                enabledThumbRadius: 6,
                              ),
                            ),
                            child: Slider(
                              value: waterRatio,
                              min: 0.1,
                              max: 0.9,
                              divisions: 8,
                              onChanged: (value) {
                                setState(() {
                                  waterRatio = value;
                                  ethanolRatio = 1.0 - value;
                                });
                              },
                            ),
                          ),
                          SizedBox(height: 8),
                        ],

                        Text(
                          'Takaran pelarut',
                          style: TextStyle(color: AppTheme.textSecondary, fontSize: 11, letterSpacing: 0.5),
                        ),
                        SizedBox(height: 6),
                        SegmentedButton<bool>(
                          segments: [
                            ButtonSegment(value: true, label: Text('% massa', style: TextStyle(fontSize: 11))),
                            ButtonSegment(value: false, label: Text('Fraksi mol (PTD)', style: TextStyle(fontSize: 11))),
                          ],
                          selected: {_useConcentration},
                          showSelectedIcon: false,
                          style: SegmentedButton.styleFrom(
                            foregroundColor: AppTheme.textSecondary,
                            selectedForegroundColor: AppTheme.textPrimary,
                            selectedBackgroundColor: AppTheme.green900,
                            side: BorderSide(color: AppTheme.border),
                            visualDensity: VisualDensity.compact,
                          ),
                          onSelectionChanged: (v) => setState(() => _useConcentration = v.first),
                        ),
                        SizedBox(height: 10),
                        if (_useConcentration) ...[
                          Row(
                            children: [
                              Expanded(
                                child: Text(
                                  'Konsentrasi bahan wangi di produk',
                                  style: TextStyle(color: AppTheme.textSecondary, fontSize: 11),
                                ),
                              ),
                              Text(
                                '${concentrationPct.toStringAsFixed(0)} %',
                                style: TextStyle(color: AppTheme.green200, fontSize: 12, fontFamily: 'Courier'),
                              ),
                            ],
                          ),
                          SliderTheme(
                            data: SliderThemeData(
                              trackHeight: 2,
                              activeTrackColor: AppTheme.green600,
                              inactiveTrackColor: AppTheme.border,
                              thumbColor: AppTheme.green600,
                              thumbShape: RoundSliderThumbShape(enabledThumbRadius: 6),
                            ),
                            child: Slider(
                              value: concentrationPct,
                              min: 3,
                              max: 40,
                              divisions: 37,
                              label: '${concentrationPct.toStringAsFixed(0)} %',
                              onChanged: (v) => setState(() => concentrationPct = v),
                            ),
                          ),
                          Text(
                            'EDC 3–5 · EDT 5–15 · EDP 15–20 · Parfum 20–40 (% massa)',
                            style: TextStyle(color: AppTheme.textMuted, fontSize: 10),
                          ),
                        ],
                        if (!_useConcentration) ...[
                        Text(
                          'Total Solvent Fraction',
                          style: TextStyle(
                            color: AppTheme.textSecondary,
                            fontSize: 11,
                            letterSpacing: 0.5,
                          ),
                        ),
                        SizedBox(height: 4),
                        SliderTheme(
                          data: SliderThemeData(
                            trackHeight: 2,
                            activeTrackColor: AppTheme.green600,
                            inactiveTrackColor: AppTheme.border,
                            thumbColor: AppTheme.green600,
                            overlayColor: AppTheme.green600.withValues(alpha: 0.1),
                            thumbShape: RoundSliderThumbShape(
                              enabledThumbRadius: 6,
                            ),
                          ),
                          child: Slider(
                            value: totalSolventFraction,
                            min: 0.1,
                            max: 0.5,
                            divisions: 40,
                            onChanged: (value) {
                              setState(() {
                                totalSolventFraction = value;
                                generateRandomFractions();
                              });
                            },
                          ),
                        ),
                        Row(
                          mainAxisAlignment: MainAxisAlignment.spaceBetween,
                          children: [
                            Text(
                              'Fraksi Pelarut',
                              style: TextStyle(
                                color: AppTheme.textMuted,
                                fontSize: 10,
                              ),
                            ),
                            Container(
                              padding: EdgeInsets.symmetric(
                                horizontal: 8,
                                vertical: 2,
                              ),
                              decoration: BoxDecoration(
                                color: AppTheme.green900.withValues(alpha: 0.5),
                                borderRadius: BorderRadius.circular(3),
                                border: Border.all(color: AppTheme.green800),
                              ),
                              child: Text(
                                totalSolventFraction.toStringAsFixed(2),
                                style: TextStyle(
                                  color: AppTheme.green200,
                                  fontSize: 11,
                                  fontFamily: 'Courier',
                                ),
                              ),
                            ),
                          ],
                        ),
                        ],
                      ],
                    ),
                  ),

                  SizedBox(height: 12),
                  Container(
                    padding: EdgeInsets.fromLTRB(14, 4, 4, 4),
                    decoration: BoxDecoration(
                      color: AppTheme.bgCard,
                      borderRadius: BorderRadius.circular(4),
                      border: Border.all(color: AppTheme.border),
                    ),
                    child: Row(
                      children: [
                        Expanded(
                          child: Column(
                            crossAxisAlignment: CrossAxisAlignment.start,
                            children: [
                              Text('Bobot peran 2 : 1 : 1', style: TextStyle(color: AppTheme.textPrimary, fontSize: 12)),
                              Text(
                                _useRoleWeights
                                    ? 'Top dibuat 2× lebih tercium (sama dengan mode konsultan)'
                                    : 'Semua OV sama (PTP klasik)',
                                style: TextStyle(color: AppTheme.textMuted, fontSize: 10),
                              ),
                            ],
                          ),
                        ),
                        Switch(
                          value: _useRoleWeights,
                          activeThumbColor: AppTheme.green400,
                          onChanged: (v) => setState(() => _useRoleWeights = v),
                        ),
                      ],
                    ),
                  ),

                  SizedBox(height: 24),

                  // Calculate button
                  _CalcButton(isLoading: isLoading, onPressed: solveEquations),
                ],
              ),
            ),
          ),
        ],
      ),
    );
  }

  Widget _buildUnifacDecomposedTable() {
    if (_lastUnifacDecomposed.isEmpty) return SizedBox.shrink();

    final List<UnifacDecomposed> fragrance =
        _lastUnifacDecomposed
            .where((d) => !['Ethanol', 'Water', 'DPG'].contains(d.name))
            .toList();
    final List<UnifacDecomposed> solvent =
        _lastUnifacDecomposed
            .where((d) => ['Ethanol', 'Water', 'DPG'].contains(d.name))
            .toList();

    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        // Header
        Row(
          children: [
            Icon(Icons.functions, color: AppTheme.green400, size: 18),
            SizedBox(width: 8),
            Text(
              'Dekomposisi UNIFAC — lnγC & lnγR',
              style: TextStyle(
                fontFamily: AppTheme.fontSerif,
                color: AppTheme.textPrimary,
                fontSize: 20,
              ),
            ),
          ],
        ),
        SizedBox(height: 6),
        Text(
          'lnγC = kontribusi kombinatorial (perbedaan ukuran & bentuk molekul)  '
          '·  lnγR = kontribusi residual (interaksi energi antar grup fungsional)',
          style: TextStyle(
            color: AppTheme.textMuted,
            fontSize: 11,
            height: 1.5,
          ),
        ),
        SizedBox(height: 16),

        Container(
          decoration: BoxDecoration(
            color: AppTheme.bgCard,
            borderRadius: BorderRadius.circular(4),
            border: Border.all(color: AppTheme.border),
          ),
          child: Column(
            crossAxisAlignment: CrossAxisAlignment.start,
            children: [
              // ── Column headers ──────────────────────────────
              Container(
                color: AppTheme.bg,
                padding: EdgeInsets.symmetric(horizontal: 16, vertical: 10),
                child: Row(
                  children: [
                    Expanded(flex: 3, child: _ColHeader('Senyawa')),
                    Expanded(flex: 2, child: _ColHeader('x (mol fraksi)')),
                    Expanded(
                      flex: 2,
                      child: _ColHeader('lnγC', color: Color(0xFF4FC3F7)),
                    ),
                    Expanded(
                      flex: 2,
                      child: _ColHeader('lnγR', color: Color(0xFFA5D6A7)),
                    ),
                    Expanded(flex: 2, child: _ColHeader('lnγ (total)')),
                    Expanded(flex: 2, child: _ColHeader('γ')),
                  ],
                ),
              ),
              Divider(color: AppTheme.border, height: 1),

              // ── Label SENYAWA PEWANGI ───────────────────────
              _GroupLabel('SENYAWA PEWANGI'),

              // ── Fragrance rows ──────────────────────────────
              ...fragrance.asMap().entries.map(
                (e) => _UnifacRow(data: e.value, index: e.key),
              ),

              Divider(color: AppTheme.border, height: 1),

              // ── Label PELARUT ───────────────────────────────
              _GroupLabel('PELARUT'),

              // ── Solvent rows ────────────────────────────────
              ...solvent.asMap().entries.map(
                (e) => _UnifacRow(data: e.value, index: e.key, isSolvent: true),
              ),

              Divider(color: AppTheme.border, height: 1),

              // ── Keterangan bawah ────────────────────────────
              Padding(
                padding: EdgeInsets.all(14),
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    _KetRow(
                      color: Color(0xFF4FC3F7),
                      label: 'lnγC',
                      desc:
                          'Flory-Huggins combinatorial — entropi pencampuran akibat '
                          'perbedaan ukuran molekul. Negatif jika senyawa lebih kecil '
                          'dari rata-rata campuran.',
                    ),
                    SizedBox(height: 6),
                    _KetRow(
                      color: Color(0xFFA5D6A7),
                      label: 'lnγR',
                      desc:
                          'UNIFAC residual — energi interaksi antar grup fungsional. '
                          'Positif = deviasi positif dari larutan ideal (senyawa kurang '
                          'terstabilkan). Negatif = interaksi lebih kuat dari pure.',
                    ),
                    SizedBox(height: 6),
                    _KetRow(
                      color: AppTheme.green400,
                      label: 'γ',
                      desc:
                          'Activity coefficient = exp(lnγC + lnγR). '
                          'γ > 1 → deviasi positif (Raoult). '
                          'γ < 1 → deviasi negatif. '
                          'γ = 1 → larutan ideal.',
                    ),
                  ],
                ),
              ),
            ],
          ),
        ),
      ],
    );
  }

  Widget _buildMainContent() {
    return Container(
      color: AppTheme.bg,
      child:
          result.isEmpty && !isLoading
              ? _buildEmptyState()
              : SingleChildScrollView(
                padding: EdgeInsets.all(28),
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    if (result.isNotEmpty) ...[
                      _buildResultsSection(),
                      SizedBox(height: 24),
                      if (_lastUnifacDecomposed.isNotEmpty) ...[
                        _buildUnifacDecomposedTable(),
                        SizedBox(height: 24),
                      ],

                      _buildGramSection(),
                      SizedBox(height: 24),
                      if (_lastSelectedList.isNotEmpty)
                        buildNotesAndTernary(
                          _lastSelectedList,
                          _lastFractions,
                          _lastOV,
                        ),
                      SizedBox(height: 24),
                      buildOctonaryDiagram(
                        _lastSelectedList,
                        _lastFractions,
                        _lastOV,
                        _lastSolvents,
                        _lastSolventRatios,
                        _lastSolventOVs,
                      ),
                      SizedBox(height: 24),

                      if (_trajectory.isNotEmpty) ...[
                        _SectionTitle(title: 'Fragrance Evolution'),
                        SizedBox(height: 12),
                        EvolutionChartWidget(
                          trajectory: _trajectory,
                          compounds: _lastSelectedList,
                        ),
                        SizedBox(height: 24),
                      ],

                      if (_accordScores.isNotEmpty) ...[
                        _SectionTitle(title: 'Accord Profile'),
                        SizedBox(height: 12),
                        AccordRadarWidget(scores: _accordScores),
                        SizedBox(height: 24),
                      ],

                      if (_noteStates.isNotEmpty) ...[
                        _SectionTitle(title: 'Dynamic Note Classification'),
                        SizedBox(height: 12),
                        Container(
                          padding: EdgeInsets.all(16),
                          decoration: BoxDecoration(
                            color: AppTheme.bgCard,
                            borderRadius: BorderRadius.circular(4),
                            border: Border.all(color: AppTheme.border),
                          ),
                          child: BlendProfilePanel(
                            compounds: _lastSelectedList,
                            moleFractions: _lastFractions,
                          ),
                        ),
                        SizedBox(height: 24),

                        buildPwRoiPanel(
                          _lastSelectedList,
                          _lastFractions,
                          _noteStates,
                        ),
                      ],
                      SizedBox(height: 24),

                      if (_trajectory.isNotEmpty) ...[
                        _SectionTitle(title: 'Profil Aroma ABC'),
                        SizedBox(height: 12),
                        AbcHeadspaceCard(
                          frames: _headspaceFrames(),
                          style: AbcHeadspaceStyle(
                            surface: AppTheme.bgCard,
                            border: AppTheme.border,
                            text: AppTheme.textPrimary,
                            muted: AppTheme.textSecondary,
                            track: AppTheme.bgSurface,
                            accent: AppTheme.green400,
                          ),
                        ),
                        SizedBox(height: 24),
                      ],

                      SafetyAlertsPanel(alerts: _safetyAlerts),
                      SizedBox(height: 24),

                      // ── Accord Intelligence ───────────────────
                      if (_lastGammas.isNotEmpty) ...[
                        buildAccordIntelligence(
                          _lastSelectedList,
                          _lastFractions,
                          _lastGammas,
                        ),
                        SizedBox(height: 24),
                      ],

                      // ── Accord Evolution Timeline ─────────────
                      if (_lastSelectedList.isNotEmpty &&
                          _lastGammas.isNotEmpty) ...[
                        buildAccordEvolution(
                          _lastSelectedList,
                          _lastFractions,
                          (x) => activityCoefficients(
                            [..._lastSelectedList, ..._lastSolvents],
                            [
                              ...x,
                              ..._lastSolventRatios.map(
                                (r) => r * _lastTsf,
                              ),
                            ],
                          ).sublist(0, _lastSelectedList.length),
                        ),
                        SizedBox(height: 24),
                      ],

                      // ── Climate Performance ───────────────────
                      if (_lastClimateReports.isNotEmpty) ...[
                        buildClimatePerformance(_lastClimateReports),
                        SizedBox(height: 40),
                      ],
                    ],
                  ],
                ),
              ),
    );
  }

  Widget _buildEmptyState() {
    return Center(
      child: Column(
        mainAxisAlignment: MainAxisAlignment.center,
        children: [
          Container(
            width: 80,
            height: 80,
            decoration: BoxDecoration(
              shape: BoxShape.circle,
              color: AppTheme.bgCard,
              border: Border.all(color: AppTheme.border),
            ),
            child: Icon(
              Icons.science_outlined,
              color: AppTheme.textMuted,
              size: 32,
            ),
          ),
          SizedBox(height: 20),
          Text(
            'Siap untuk Kalkulasi',
            style: TextStyle(
              fontFamily: AppTheme.fontSerif,
              color: AppTheme.textPrimary,
              fontSize: 22,
            ),
          ),
          SizedBox(height: 8),
          Text(
            'Pilih senyawa dan konfigurasi pelarut di panel kiri,\nlalu klik "Hitung" untuk memulai optimasi.',
            textAlign: TextAlign.center,
            style: TextStyle(
              color: AppTheme.textMuted,
              fontSize: 13,
              height: 1.6,
            ),
          ),
          SizedBox(height: 32),
          // Mini feature pills
          Wrap(
            spacing: 8,
            runSpacing: 8,
            alignment: WrapAlignment.center,
            children: [
              _Pill(label: 'UNIFAC Model'),
              _Pill(label: 'Log-space Balancing'),
              _Pill(label: 'Ternary Diagram'),
              _Pill(label: 'Octonary System'),
            ],
          ),
        ],
      ),
    );
  }

  Widget _buildResultsSection() {
    final lines = result.split('\n').where((l) => l.trim().isNotEmpty).toList();

    // Parse sections
    Map<String, List<String>> sections = {};
    String currentSection = '';
    for (String line in lines) {
      if (line.startsWith('===')) {
        currentSection = line.replaceAll('=', '').trim();
        sections[currentSection] = [];
      } else if (currentSection.isNotEmpty && !line.startsWith('PERFUME')) {
        sections[currentSection]!.add(line);
      }
    }

    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Row(
          children: [
            Icon(
              Icons.check_circle_outline,
              color: AppTheme.green400,
              size: 18,
            ),
            SizedBox(width: 8),
            Text(
              'Hasil Optimasi',
              style: TextStyle(
                fontFamily: AppTheme.fontSerif,
                color: AppTheme.textPrimary,
                fontSize: 20,
              ),
            ),
            Spacer(),
            if (_pendingRecord != null)
              OutlinedButton.icon(
                onPressed: _recordSaved ? null : _saveFormula,
                icon: Icon(_recordSaved ? Icons.check : Icons.bookmark_add_outlined, size: 16),
                label: Text(_recordSaved ? 'Tersimpan' : 'Simpan formula'),
                style: OutlinedButton.styleFrom(
                  foregroundColor: AppTheme.green200,
                  disabledForegroundColor: AppTheme.textMuted,
                  side: BorderSide(color: _recordSaved ? AppTheme.border : AppTheme.green800),
                ),
              ),
          ],
        ),
        SizedBox(height: 16),
        // Result cards in a row
        Row(
          crossAxisAlignment: CrossAxisAlignment.start,
          children: [
            for (var entry in sections.entries)
              Expanded(
                child: Padding(
                  padding: EdgeInsets.only(right: 12),
                  child: _ResultCard(title: entry.key, lines: entry.value),
                ),
              ),
          ],
        ),
        SizedBox(height: 16),
        _buildAdviceSection(),
      ],
    );
  }

  // ── Balance diagnosis + replacement suggestions ─────────────────────────

  Future<void> _findReplacements() async {
    if (_lastSelectedList.isEmpty) return;
    setState(() => _adviceLoading = true);
    final catalogue = [for (final c in compounds) if (!calculatorSolventNames.contains(c.name)) c];
    final advice = await compute(
      recommendForFormula,
      FormulaAdviceInput(
        fragrances: _lastSelectedList,
        solvents: _lastSolvents,
        solventRatios: _lastSolventRatios,
        useConcentration: _useConcentration,
        concentrationPct: concentrationPct,
        totalSolventFraction: totalSolventFraction,
        useRoleWeights: _useRoleWeights,
        catalogue: catalogue,
        profiles: {for (final c in compounds) c.name: abcProfileOf(c.name)},
      ),
    );
    if (!mounted) return;
    setState(() {
      _advice = advice;
      _adviceLoading = false;
    });
  }

  /// Puts [c] in place of [oldName]; the formula is not recalculated.
  void _applySwap(String oldName, SwapCandidate c) {
    setState(() {
      final at = selectedCompounds.indexOf(oldName);
      selectedCompounds.remove(oldName);
      final add = c.names.where((n) => !selectedCompounds.contains(n)).toList();
      final room = maxCalculatorCompounds - selectedCompounds.length;
      selectedCompounds.insertAll(at < 0 ? selectedCompounds.length : at, add.take(room));
      generateRandomFractions();
      _advice = null;
      _swapNote = '$oldName diganti ${c.label}. Tekan HITUNG OPTIMAL untuk menghitung ulang.';
    });
  }

  void _applyAddition(SwapCandidate c) {
    setState(() {
      final add = c.names.where((n) => !selectedCompounds.contains(n)).toList();
      final room = maxCalculatorCompounds - selectedCompounds.length;
      selectedCompounds.addAll(add.take(room));
      generateRandomFractions();
      _advice = null;
      _swapNote = '${c.label} ditambahkan. Tekan HITUNG OPTIMAL untuk menghitung ulang.';
    });
  }

  Widget _buildAdviceSection() {
    final flagged = _statuses.where((s) => !s.isOk).toList();
    final balanced = _lastConverged && flagged.isEmpty;
    const amber = Color(0xFFFFB74D);
    final advice = _advice;
    return Container(
      padding: EdgeInsets.all(16),
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(4),
        border: Border.all(color: balanced || _swapNote != null ? AppTheme.border : amber.withValues(alpha: 0.5)),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          if (_swapNote != null) ...[
            Row(
              children: [
                Icon(Icons.update, size: 16, color: AppTheme.green200),
                SizedBox(width: 8),
                Expanded(child: Text(_swapNote!, style: TextStyle(color: AppTheme.green200, fontSize: 12))),
              ],
            ),
          ] else ...[
            Row(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Icon(balanced ? Icons.check_circle_outline : Icons.warning_amber_rounded,
                    size: 18, color: balanced ? AppTheme.green400 : amber),
                SizedBox(width: 8),
                Expanded(
                  child: Column(
                    crossAxisAlignment: CrossAxisAlignment.start,
                    children: [
                      Text(
                        balanced
                            ? 'OV seimbang sesuai target'
                            : 'OV belum seimbang · selisih terbesar ${exp(_lastScore).toStringAsFixed(1)}× dari target',
                        style: TextStyle(color: AppTheme.textPrimary, fontSize: 14, fontWeight: FontWeight.w600),
                      ),
                      SizedBox(height: 2),
                      Text(
                        balanced
                            ? 'Setiap senyawa mencapai OV targetnya (bobot peran ${_useRoleWeights ? '2 : 1 : 1' : 'sama'}).'
                            : flagged.isEmpty
                                ? 'Belum konvergen, tapi tidak ada senyawa yang mentok di batas takaran.'
                                : 'Senyawa di bawah ini mentok di batas takaran, jadi takarannya tidak bisa diatur lagi.',
                        style: TextStyle(color: AppTheme.textSecondary, fontSize: 12),
                      ),
                    ],
                  ),
                ),
                if (!balanced) ...[
                  SizedBox(width: 12),
                  FilledButton.tonalIcon(
                    onPressed: _adviceLoading ? null : _findReplacements,
                    icon: _adviceLoading
                        ? SizedBox.square(dimension: 14, child: CircularProgressIndicator(strokeWidth: 2))
                        : Icon(Icons.lightbulb_outline, size: 16),
                    label: Text(_adviceLoading ? 'Mencoba pengganti…' : (advice == null ? 'Cari pengganti' : 'Cari ulang')),
                  ),
                ],
              ],
            ),
            for (final st in flagged) ...[
              SizedBox(height: 12),
              _AdviceHeader(status: st),
              if (advice != null)
                ..._candidatesFor(advice, st),
            ],
            if (advice != null)
              for (final add in advice.additions) ...[
                SizedBox(height: 12),
                _AdviceHeader(title: 'Peran ${add.role}', chip: 'Kurang', message: add.message),
                for (final c in add.candidates)
                  _CandidateTile(candidate: c, current: null, action: 'Tambah', onPressed: () => _applyAddition(c)),
              ],
          ],
        ],
      ),
    );
  }

  List<Widget> _candidatesFor(FormulaAdvice advice, MaterialStatus st) {
    final a = advice.materials.where((m) => m.status.name == st.name).firstOrNull;
    if (a == null || a.candidates.isEmpty) {
      return [
        Padding(
          padding: EdgeInsets.only(top: 4),
          child: Text('Belum ada calon yang cocok di katalog.', style: TextStyle(color: AppTheme.textMuted, fontSize: 12)),
        ),
      ];
    }
    return [
      for (final c in a.candidates)
        _CandidateTile(candidate: c, current: advice.score, action: 'Ganti', onPressed: () => _applySwap(st.name, c)),
    ];
  }

  Widget _buildGramSection() {
    if (_gramComposition.isEmpty) return SizedBox.shrink();

    final fragranceRows =
        _gramComposition.where((e) => !(e['isSolvent'] as bool)).toList();
    final solventRows =
        _gramComposition.where((e) => e['isSolvent'] as bool).toList();

    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        // ── Header + Batch Input ──────────────────────────────────
        Row(
          children: [
            Icon(Icons.scale_outlined, color: AppTheme.green400, size: 18),
            SizedBox(width: 8),
            Text(
              'Komposisi Massa',
              style: TextStyle(
                fontFamily: AppTheme.fontSerif,
                color: AppTheme.textPrimary,
                fontSize: 20,
              ),
            ),
            Spacer(),
            // Batch input
            Text(
              'Total Batch:',
              style: TextStyle(color: AppTheme.textSecondary, fontSize: 13),
            ),
            SizedBox(width: 8),
            SizedBox(
              width: 100,
              height: 36,
              child: TextField(
                controller: _batchController,
                keyboardType: TextInputType.numberWithOptions(decimal: true),
                style: TextStyle(
                  color: AppTheme.textPrimary,
                  fontSize: 13,
                  fontFamily: 'Courier',
                ),
                decoration: InputDecoration(
                  suffixText: 'g',
                  suffixStyle: TextStyle(
                    color: AppTheme.textMuted,
                    fontSize: 12,
                  ),
                  filled: true,
                  fillColor: AppTheme.bgCard,
                  contentPadding: EdgeInsets.symmetric(
                    horizontal: 10,
                    vertical: 8,
                  ),
                  border: OutlineInputBorder(
                    borderRadius: BorderRadius.circular(4),
                    borderSide: BorderSide(color: AppTheme.border),
                  ),
                  enabledBorder: OutlineInputBorder(
                    borderRadius: BorderRadius.circular(4),
                    borderSide: BorderSide(color: AppTheme.border),
                  ),
                  focusedBorder: OutlineInputBorder(
                    borderRadius: BorderRadius.circular(4),
                    borderSide: BorderSide(color: AppTheme.green400),
                  ),
                ),
                onChanged: (val) {
                  final parsed = double.tryParse(val);
                  if (parsed != null && parsed > 0) {
                    setState(() {
                      batchMassGram = parsed;
                      // Recalculate gram composition real-time
                      _gramComposition = gramComposition(
                        fragranceComps: _lastSelectedList,
                        fragranceFractions: _lastFractions,
                        solventComps: _lastSolvents,
                        solventRatios: _lastSolventRatios,
                        totalSolventFraction: _lastTsf,
                        batchGram: batchMassGram,
                      );
                    });
                  }
                },
              ),
            ),
          ],
        ),
        SizedBox(height: 16),

        // ── Summary Cards (ringkasan) ─────────────────────────────
        Row(
          crossAxisAlignment: CrossAxisAlignment.start,
          children: [
            // Card Fragrance
            Expanded(
              child: _GramSummaryCard(
                title: 'SENYAWA PEWANGI',
                rows: fragranceRows,
                accentColor: AppTheme.green400,
                totalGram: fragranceRows.fold(
                  0.0,
                  (sum, e) => sum + (e['massGram'] as double),
                ),
              ),
            ),
            SizedBox(width: 12),
            // Card Solvent
            Expanded(
              child: _GramSummaryCard(
                title: 'PELARUT',
                rows: solventRows,
                accentColor: Color(0xFF4FC3F7),
                totalGram: solventRows.fold(
                  0.0,
                  (sum, e) => sum + (e['massGram'] as double),
                ),
              ),
            ),
          ],
        ),
        SizedBox(height: 16),

        // ── Detail Table ──────────────────────────────────────────
        _GramDetailTable(rows: _gramComposition, totalGram: batchMassGram),
      ],
    );
  }

  // ── Compound list (flexible count, picked by ABC family) ──────────

  Future<void> _addCompounds() async {
    final room = maxCalculatorCompounds - selectedCompounds.length;
    if (room <= 0) return;
    final picked = await showAbcCompoundPicker(
      context,
      alreadySelected: selectedCompounds.toSet(),
      maxNew: room,
    );
    if (!mounted || picked == null || picked.isEmpty) return;
    setState(() {
      selectedCompounds.addAll(picked.where((n) => !selectedCompounds.contains(n)));
      generateRandomFractions();
    });
  }

  void _removeCompound(String name) {
    setState(() {
      selectedCompounds.remove(name);
      generateRandomFractions();
    });
  }

  void _clearCompounds() {
    setState(() {
      selectedCompounds.clear();
      fractions = [];
    });
  }

  /// Headspace ABC profile at each trajectory time point.
  List<AbcHeadspaceFrame> _headspaceFrames() {
    final profiles = [for (final c in _lastSelectedList) abcProfileOf(c.name)];
    return [
      for (final p in _trajectory)
        AbcHeadspaceFrame(abcTimeLabel(p.time), headspaceAbc(p.odorValues, profiles)),
    ];
  }

  Widget _buildCompoundList() {
    final count = selectedCompounds.length;
    final full = count >= maxCalculatorCompounds;
    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        if (count == 0)
          Container(
            padding: EdgeInsets.symmetric(horizontal: 14, vertical: 16),
            decoration: BoxDecoration(
              color: AppTheme.bgCard,
              borderRadius: BorderRadius.circular(4),
              border: Border.all(color: AppTheme.border),
            ),
            child: Text(
              'Belum ada senyawa. Tambahkan minimal 2, '
              'bisa dipilih per famili aroma ABC.',
              style: TextStyle(color: AppTheme.textSecondary, fontSize: 12, height: 1.4),
            ),
          )
        else
          for (int i = 0; i < count; i++) ...[
            _SelectedCompoundTile(
              index: i + 1,
              name: selectedCompounds[i],
              onRemove: () => _removeCompound(selectedCompounds[i]),
            ),
            SizedBox(height: 6),
          ],
        SizedBox(height: 8),
        Row(
          children: [
            Expanded(
              child: OutlinedButton.icon(
                onPressed: full || isLoading ? null : _addCompounds,
                icon: Icon(Icons.add, size: 16),
                label: Text(full ? 'Batas $maxCalculatorCompounds senyawa' : 'Tambah senyawa'),
                style: OutlinedButton.styleFrom(
                  foregroundColor: AppTheme.green200,
                  disabledForegroundColor: AppTheme.textMuted,
                  side: BorderSide(color: full ? AppTheme.border : AppTheme.green800),
                  padding: EdgeInsets.symmetric(vertical: 12),
                  shape: RoundedRectangleBorder(borderRadius: BorderRadius.circular(4)),
                ),
              ),
            ),
            if (count > 0) ...[
              SizedBox(width: 6),
              IconButton(
                tooltip: 'Hapus semua senyawa',
                onPressed: isLoading ? null : _clearCompounds,
                icon: Icon(Icons.delete_sweep_outlined, color: AppTheme.textSecondary, size: 20),
              ),
            ],
          ],
        ),
        SizedBox(height: 4),
        Text(
          '$count dari $maxCalculatorCompounds senyawa',
          style: TextStyle(color: AppTheme.textMuted, fontSize: 10),
        ),
      ],
    );
  }
}

// =========================================================
// SMALL COMPONENTS
// =========================================================

class _StatusDot extends StatelessWidget {
  final String label;
  final bool active;
  const _StatusDot({required this.label, required this.active});

  @override
  Widget build(BuildContext context) {
    return Row(
      children: [
        Container(
          width: 7,
          height: 7,
          decoration: BoxDecoration(
            shape: BoxShape.circle,
            color: active ? AppTheme.green400 : Colors.orange,
            boxShadow: [
              BoxShadow(
                color: (active ? AppTheme.green400 : Colors.orange).withValues(alpha: 
                  0.5,
                ),
                blurRadius: 4,
              ),
            ],
          ),
        ),
        SizedBox(width: 6),
        Text(
          label,
          style: TextStyle(color: AppTheme.textSecondary, fontSize: 11),
        ),
      ],
    );
  }
}

class _SectionLabel extends StatelessWidget {
  final String label;
  final IconData icon;
  const _SectionLabel({required this.label, required this.icon});

  @override
  Widget build(BuildContext context) {
    return Row(
      children: [
        Icon(icon, color: AppTheme.green400, size: 13),
        SizedBox(width: 6),
        Text(
          label,
          style: TextStyle(
            color: AppTheme.green400,
            fontSize: 10,
            letterSpacing: 2,
            fontWeight: FontWeight.w600,
          ),
        ),
      ],
    );
  }
}

class _WaterEthanolBar extends StatelessWidget {
  final double waterRatio;
  final double ethanolRatio;
  const _WaterEthanolBar({
    required this.waterRatio,
    required this.ethanolRatio,
  });

  @override
  Widget build(BuildContext context) {
    return ClipRRect(
      borderRadius: BorderRadius.circular(2),
      child: Row(
        children: [
          Expanded(
            flex: (waterRatio * 100).round(),
            child: Container(
              height: 18,
              color: Color(0xFF1565C0).withValues(alpha: 0.7),
              child: Center(
                child: Text(
                  'W ${(waterRatio * 100).round()}%',
                  style: TextStyle(fontSize: 10, color: Colors.white70),
                ),
              ),
            ),
          ),
          Expanded(
            flex: (ethanolRatio * 100).round(),
            child: Container(
              height: 18,
              color: AppTheme.green800.withValues(alpha: 0.8),
              child: Center(
                child: Text(
                  'E ${(ethanolRatio * 100).round()}%',
                  style: TextStyle(fontSize: 10, color: Colors.white70),
                ),
              ),
            ),
          ),
        ],
      ),
    );
  }
}

class _CalcButton extends StatefulWidget {
  final bool isLoading;
  final VoidCallback onPressed;
  const _CalcButton({required this.isLoading, required this.onPressed});

  @override
  __CalcButtonState createState() => __CalcButtonState();
}

class __CalcButtonState extends State<_CalcButton> {
  bool _hovered = false;

  @override
  Widget build(BuildContext context) {
    return MouseRegion(
      onEnter: (_) => setState(() => _hovered = true),
      onExit: (_) => setState(() => _hovered = false),
      child: GestureDetector(
        onTap: widget.isLoading ? null : widget.onPressed,
        child: AnimatedContainer(
          duration: Duration(milliseconds: 200),
          width: double.infinity,
          height: 44,
          decoration: BoxDecoration(
            gradient: LinearGradient(
              colors:
                  widget.isLoading
                      ? [AppTheme.border, AppTheme.border]
                      : _hovered
                      ? [AppTheme.green600, AppTheme.green800]
                      : [AppTheme.green800, AppTheme.green900],
            ),
            borderRadius: BorderRadius.circular(4),
            boxShadow:
                _hovered && !widget.isLoading
                    ? [
                      BoxShadow(
                        color: AppTheme.green800.withValues(alpha: 0.4),
                        blurRadius: 12,
                      ),
                    ]
                    : [],
            border: Border.all(
              color:
                  widget.isLoading
                      ? AppTheme.border
                      : AppTheme.green600.withValues(alpha: _hovered ? 0.8 : 0.4),
            ),
          ),
          child: Row(
            mainAxisAlignment: MainAxisAlignment.center,
            children: [
              Icon(
                widget.isLoading ? Icons.hourglass_top : Icons.play_arrow,
                color: widget.isLoading ? AppTheme.textMuted : Colors.white,
                size: 16,
              ),
              SizedBox(width: 8),
              Text(
                widget.isLoading ? 'Menghitung...' : 'HITUNG OPTIMAL',
                style: TextStyle(
                  color: widget.isLoading ? AppTheme.textMuted : Colors.white,
                  fontSize: 12,
                  fontWeight: FontWeight.w600,
                  letterSpacing: 2,
                ),
              ),
            ],
          ),
        ),
      ),
    );
  }
}

class _ResultCard extends StatelessWidget {
  final String title;
  final List<String> lines;
  const _ResultCard({required this.title, required this.lines});

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: EdgeInsets.all(16),
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(4),
        border: Border.all(color: AppTheme.border),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Text(
            title,
            style: TextStyle(
              color: AppTheme.green400,
              fontSize: 10,
              letterSpacing: 1.5,
              fontWeight: FontWeight.w600,
            ),
          ),
          Divider(color: AppTheme.border, height: 16),
          ...lines.map((line) {
            final parts = line.split(':');
            if (parts.length >= 2) {
              return Padding(
                padding: EdgeInsets.only(bottom: 6),
                child: Row(
                  children: [
                    Expanded(
                      flex: 3,
                      child: Text(
                        parts[0].trim(),
                        style: TextStyle(
                          color: AppTheme.textSecondary,
                          fontSize: 11,
                        ),
                      ),
                    ),
                    Text(
                      parts.sublist(1).join(':').trim(),
                      style: TextStyle(
                        color: AppTheme.textPrimary,
                        fontSize: 11,
                        fontFamily: 'Courier',
                      ),
                    ),
                  ],
                ),
              );
            }
            return Text(
              line,
              style: TextStyle(
                color:
                    line.startsWith('⚠')
                        ? Colors.amber[300]
                        : AppTheme.textMuted,
                fontSize: 11,
              ),
            );
          }),
        ],
      ),
    );
  }
}

class _Pill extends StatelessWidget {
  final String label;
  const _Pill({required this.label});

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: EdgeInsets.symmetric(horizontal: 12, vertical: 5),
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(20),
        border: Border.all(color: AppTheme.border),
      ),
      child: Text(
        label,
        style: TextStyle(color: AppTheme.textSecondary, fontSize: 11),
      ),
    );
  }
}

class _GramSummaryCard extends StatelessWidget {
  final String title;
  final List<Map<String, dynamic>> rows;
  final Color accentColor;
  final double totalGram;

  const _GramSummaryCard({
    required this.title,
    required this.rows,
    required this.accentColor,
    required this.totalGram,
  });

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: EdgeInsets.all(16),
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(4),
        border: Border.all(color: AppTheme.border),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Row(
            children: [
              Text(
                title,
                style: TextStyle(
                  color: accentColor,
                  fontSize: 10,
                  letterSpacing: 1.5,
                  fontWeight: FontWeight.w600,
                ),
              ),
              Spacer(),
              Container(
                padding: EdgeInsets.symmetric(horizontal: 8, vertical: 2),
                decoration: BoxDecoration(
                  color: accentColor.withValues(alpha: 0.1),
                  borderRadius: BorderRadius.circular(3),
                  border: Border.all(color: accentColor.withValues(alpha: 0.3)),
                ),
                child: Text(
                  '${totalGram.toStringAsFixed(2)} g',
                  style: TextStyle(
                    color: accentColor,
                    fontSize: 11,
                    fontFamily: 'Courier',
                    fontWeight: FontWeight.w600,
                  ),
                ),
              ),
            ],
          ),
          Divider(color: AppTheme.border, height: 16),
          ...rows.map((e) {
            final double gram = e['massGram'] as double;
            final double pct = (e['massFraction'] as double) * 100;
            return Padding(
              padding: EdgeInsets.only(bottom: 8),
              child: Column(
                crossAxisAlignment: CrossAxisAlignment.start,
                children: [
                  Row(
                    children: [
                      Expanded(
                        child: Text(
                          e['name'] as String,
                          style: TextStyle(
                            color: AppTheme.textSecondary,
                            fontSize: 11,
                          ),
                          overflow: TextOverflow.ellipsis,
                        ),
                      ),
                      Text(
                        '${gram.toStringAsFixed(3)} g',
                        style: TextStyle(
                          color: AppTheme.textPrimary,
                          fontSize: 11,
                          fontFamily: 'Courier',
                        ),
                      ),
                    ],
                  ),
                  SizedBox(height: 4),
                  // Mini progress bar
                  ClipRRect(
                    borderRadius: BorderRadius.circular(2),
                    child: LinearProgressIndicator(
                      value: e['massFraction'] as double,
                      backgroundColor: AppTheme.border,
                      color: accentColor.withValues(alpha: 0.6),
                      minHeight: 3,
                    ),
                  ),
                  SizedBox(height: 2),
                  Text(
                    '${pct.toStringAsFixed(1)}% massa  |  '
                    'MW: ${(e['MW'] as double).toStringAsFixed(1)}  |  '
                    'x: ${(e['moleFraction'] as double).toStringAsFixed(4)}',
                    style: TextStyle(color: AppTheme.textMuted, fontSize: 9),
                  ),
                ],
              ),
            );
          }),
        ],
      ),
    );
  }
}

class _GramDetailTable extends StatelessWidget {
  final List<Map<String, dynamic>> rows;
  final double totalGram;

  const _GramDetailTable({required this.rows, required this.totalGram});

  @override
  Widget build(BuildContext context) {
    final headers = [
      'Senyawa',
      'MW',
      'x (mol)',
      'w (massa)',
      'Massa (g)',
      'Tipe',
    ];
    final colFlex = [3, 1, 1, 1, 1, 1];

    return Container(
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(4),
        border: Border.all(color: AppTheme.border),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          // Table header
          Padding(
            padding: EdgeInsets.symmetric(horizontal: 16, vertical: 10),
            child: Row(
              children: [
                Icon(
                  Icons.table_chart_outlined,
                  color: AppTheme.green400,
                  size: 14,
                ),
                SizedBox(width: 6),
                Text(
                  'TABEL DETAIL KOMPOSISI',
                  style: TextStyle(
                    color: AppTheme.green400,
                    fontSize: 10,
                    letterSpacing: 1.5,
                    fontWeight: FontWeight.w600,
                  ),
                ),
              ],
            ),
          ),
          Divider(color: AppTheme.border, height: 1),

          // Column headers
          Container(
            color: AppTheme.bg,
            padding: EdgeInsets.symmetric(horizontal: 16, vertical: 8),
            child: Row(
              children: List.generate(headers.length, (i) {
                return Expanded(
                  flex: colFlex[i],
                  child: Text(
                    headers[i],
                    style: TextStyle(
                      color: AppTheme.textMuted,
                      fontSize: 10,
                      letterSpacing: 0.5,
                      fontWeight: FontWeight.w600,
                    ),
                    textAlign: i == 0 ? TextAlign.left : TextAlign.right,
                  ),
                );
              }),
            ),
          ),
          Divider(color: AppTheme.border, height: 1),

          // Rows
          ...rows.asMap().entries.map((entry) {
            final i = entry.key;
            final e = entry.value;
            final bool isSolvent = e['isSolvent'] as bool;
            final Color rowBg =
                i % 2 == 0 ? AppTheme.bgCard : AppTheme.bg.withValues(alpha: 0.5);

            return Container(
              color: rowBg,
              padding: EdgeInsets.symmetric(horizontal: 16, vertical: 9),
              child: Row(
                children: [
                  Expanded(
                    flex: 3,
                    child: Text(
                      e['name'] as String,
                      style: TextStyle(
                        color: AppTheme.textPrimary,
                        fontSize: 11,
                      ),
                    ),
                  ),
                  Expanded(
                    flex: 1,
                    child: Text(
                      (e['MW'] as double).toStringAsFixed(1),
                      style: TextStyle(
                        color: AppTheme.textSecondary,
                        fontSize: 11,
                        fontFamily: 'Courier',
                      ),
                      textAlign: TextAlign.right,
                    ),
                  ),
                  Expanded(
                    flex: 1,
                    child: Text(
                      (e['moleFraction'] as double).toStringAsFixed(4),
                      style: TextStyle(
                        color: AppTheme.textSecondary,
                        fontSize: 11,
                        fontFamily: 'Courier',
                      ),
                      textAlign: TextAlign.right,
                    ),
                  ),
                  Expanded(
                    flex: 1,
                    child: Text(
                      '${((e['massFraction'] as double) * 100).toStringAsFixed(1)}%',
                      style: TextStyle(
                        color: AppTheme.textSecondary,
                        fontSize: 11,
                        fontFamily: 'Courier',
                      ),
                      textAlign: TextAlign.right,
                    ),
                  ),
                  Expanded(
                    flex: 1,
                    child: Text(
                      '${(e['massGram'] as double).toStringAsFixed(3)}g',
                      style: TextStyle(
                        color: AppTheme.textPrimary,
                        fontSize: 11,
                        fontFamily: 'Courier',
                        fontWeight: FontWeight.w600,
                      ),
                      textAlign: TextAlign.right,
                    ),
                  ),
                  Expanded(
                    flex: 1,
                    child: Container(
                      alignment: Alignment.centerRight,
                      child: Container(
                        padding: EdgeInsets.symmetric(
                          horizontal: 6,
                          vertical: 2,
                        ),
                        decoration: BoxDecoration(
                          color:
                              isSolvent
                                  ? Color(0xFF1565C0).withValues(alpha: 0.2)
                                  : AppTheme.green900.withValues(alpha: 0.5),
                          borderRadius: BorderRadius.circular(3),
                          border: Border.all(
                            color:
                                isSolvent
                                    ? Color(0xFF4FC3F7).withValues(alpha: 0.4)
                                    : AppTheme.green600,
                          ),
                        ),
                        child: Text(
                          isSolvent ? 'Pelarut' : 'Pewangi',
                          style: TextStyle(
                            color:
                                isSolvent
                                    ? Color(0xFF4FC3F7)
                                    : AppTheme.green400,
                            fontSize: 9,
                          ),
                        ),
                      ),
                    ),
                  ),
                ],
              ),
            );
          }),

          // Total row
          Divider(color: AppTheme.border, height: 1),
          Container(
            color: AppTheme.green900.withValues(alpha: 0.3),
            padding: EdgeInsets.symmetric(horizontal: 16, vertical: 10),
            child: Row(
              children: [
                Expanded(
                  flex: 3,
                  child: Text(
                    'TOTAL',
                    style: TextStyle(
                      color: AppTheme.green400,
                      fontSize: 11,
                      fontWeight: FontWeight.w700,
                      letterSpacing: 1,
                    ),
                  ),
                ),
                Expanded(flex: 1, child: SizedBox()),
                Expanded(flex: 1, child: SizedBox()),
                Expanded(
                  flex: 1,
                  child: Text(
                    '100.0%',
                    style: TextStyle(
                      color: AppTheme.green400,
                      fontSize: 11,
                      fontFamily: 'Courier',
                      fontWeight: FontWeight.w700,
                    ),
                    textAlign: TextAlign.right,
                  ),
                ),
                Expanded(
                  flex: 1,
                  child: Text(
                    '${totalGram.toStringAsFixed(3)}g',
                    style: TextStyle(
                      color: AppTheme.green400,
                      fontSize: 11,
                      fontFamily: 'Courier',
                      fontWeight: FontWeight.w700,
                    ),
                    textAlign: TextAlign.right,
                  ),
                ),
                Expanded(flex: 1, child: SizedBox()),
              ],
            ),
          ),
        ],
      ),
    );
  }
}

class _SectionTitle extends StatelessWidget {
  final String title;
  const _SectionTitle({required this.title});

  @override
  Widget build(BuildContext context) {
    return Row(
      children: [
        Container(width: 3, height: 18, color: AppTheme.green400),
        SizedBox(width: 10),
        Text(
          title.toUpperCase(),
          style: TextStyle(
            color: AppTheme.textSecondary,
            fontSize: 11,
            letterSpacing: 1.5,
            fontWeight: FontWeight.w600,
          ),
        ),
      ],
    );
  }
}

class _ColHeader extends StatelessWidget {
  final String text;
  final Color? color;
  const _ColHeader(this.text, {this.color});

  @override
  Widget build(BuildContext context) {
    return Text(
      text,
      style: TextStyle(
        color: color ?? AppTheme.textMuted,
        fontSize: 10,
        letterSpacing: 0.5,
        fontWeight: FontWeight.w600,
      ),
      textAlign: TextAlign.right,
    );
  }
}

class _GroupLabel extends StatelessWidget {
  final String label;
  const _GroupLabel(this.label);

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: EdgeInsets.symmetric(horizontal: 16, vertical: 7),
      color: AppTheme.green900.withValues(alpha: 0.2),
      child: Text(
        label,
        style: TextStyle(
          color: AppTheme.green400,
          fontSize: 9,
          letterSpacing: 1.5,
          fontWeight: FontWeight.w600,
        ),
      ),
    );
  }
}

class _UnifacRow extends StatelessWidget {
  final UnifacDecomposed data;
  final int index;
  final bool isSolvent;
  const _UnifacRow({
    required this.data,
    required this.index,
    this.isSolvent = false,
  });

  // Warna teks berdasarkan nilai — positif/negatif
  Color _valColor(double v) {
    if (v > 0.01) return Color(0xFFFFA726); // positif → oranye
    if (v < -0.01) return Color(0xFF4FC3F7); // negatif → biru
    return AppTheme.textSecondary; // ~nol → abu
  }

  @override
  Widget build(BuildContext context) {
    final Color bg =
        index % 2 == 0 ? AppTheme.bgCard : AppTheme.bg.withValues(alpha: 0.5);

    return Container(
      color: bg,
      padding: EdgeInsets.symmetric(horizontal: 16, vertical: 10),
      child: Row(
        children: [
          // Nama senyawa
          Expanded(
            flex: 3,
            child: Row(
              children: [
                Container(
                  width: 3,
                  height: 14,
                  decoration: BoxDecoration(
                    color: isSolvent ? Color(0xFF4FC3F7) : AppTheme.green400,
                    borderRadius: BorderRadius.circular(2),
                  ),
                ),
                SizedBox(width: 8),
                Expanded(
                  child: Text(
                    data.name,
                    style: TextStyle(color: AppTheme.textPrimary, fontSize: 12),
                    overflow: TextOverflow.ellipsis,
                  ),
                ),
              ],
            ),
          ),

          // x
          Expanded(
            flex: 2,
            child: Text(
              data.moleFraction.toStringAsFixed(4),
              style: TextStyle(
                color: AppTheme.textSecondary,
                fontSize: 11,
                fontFamily: 'Courier',
              ),
              textAlign: TextAlign.right,
            ),
          ),

          // lnγC
          Expanded(
            flex: 2,
            child: Text(
              data.lnGammaC.toStringAsFixed(4),
              style: TextStyle(
                color: _valColor(data.lnGammaC),
                fontSize: 11,
                fontFamily: 'Courier',
                fontWeight: FontWeight.w500,
              ),
              textAlign: TextAlign.right,
            ),
          ),

          // lnγR
          Expanded(
            flex: 2,
            child: Text(
              data.lnGammaR.toStringAsFixed(4),
              style: TextStyle(
                color: _valColor(data.lnGammaR),
                fontSize: 11,
                fontFamily: 'Courier',
                fontWeight: FontWeight.w500,
              ),
              textAlign: TextAlign.right,
            ),
          ),

          // lnγ total
          Expanded(
            flex: 2,
            child: Text(
              data.lnGamma.toStringAsFixed(4),
              style: TextStyle(
                color: AppTheme.textPrimary,
                fontSize: 11,
                fontFamily: 'Courier',
                fontWeight: FontWeight.w600,
              ),
              textAlign: TextAlign.right,
            ),
          ),

          // γ
          Expanded(
            flex: 2,
            child: Container(
              alignment: Alignment.centerRight,
              child: Container(
                padding: EdgeInsets.symmetric(horizontal: 6, vertical: 2),
                decoration: BoxDecoration(
                  color:
                      data.gamma > 1.0
                          ? Color(0xFFFFA726).withValues(alpha: 0.1)
                          : data.gamma < 1.0
                          ? Color(0xFF4FC3F7).withValues(alpha: 0.1)
                          : AppTheme.green900.withValues(alpha: 0.3),
                  borderRadius: BorderRadius.circular(3),
                  border: Border.all(
                    color:
                        data.gamma > 1.0
                            ? Color(0xFFFFA726).withValues(alpha: 0.3)
                            : data.gamma < 1.0
                            ? Color(0xFF4FC3F7).withValues(alpha: 0.3)
                            : AppTheme.green800,
                  ),
                ),
                child: Text(
                  data.gamma.toStringAsFixed(4),
                  style: TextStyle(
                    color:
                        data.gamma > 1.0
                            ? Color(0xFFFFA726)
                            : data.gamma < 1.0
                            ? Color(0xFF4FC3F7)
                            : AppTheme.green400,
                    fontSize: 11,
                    fontFamily: 'Courier',
                    fontWeight: FontWeight.w600,
                  ),
                ),
              ),
            ),
          ),
        ],
      ),
    );
  }
}

class _KetRow extends StatelessWidget {
  final Color color;
  final String label;
  final String desc;
  const _KetRow({required this.color, required this.label, required this.desc});

  @override
  Widget build(BuildContext context) {
    return Row(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Container(
          padding: EdgeInsets.symmetric(horizontal: 6, vertical: 2),
          decoration: BoxDecoration(
            color: color.withValues(alpha: 0.12),
            borderRadius: BorderRadius.circular(3),
            border: Border.all(color: color.withValues(alpha: 0.35)),
          ),
          child: Text(
            label,
            style: TextStyle(
              color: color,
              fontSize: 10,
              fontWeight: FontWeight.w600,
              fontFamily: 'Courier',
            ),
          ),
        ),
        SizedBox(width: 8),
        Expanded(
          child: Text(
            desc,
            style: TextStyle(
              color: AppTheme.textMuted,
              fontSize: 10,
              height: 1.5,
            ),
          ),
        ),
      ],
    );
  }
}

class _SelectedCompoundTile extends StatelessWidget {
  final int index;
  final String name;
  final VoidCallback onRemove;

  const _SelectedCompoundTile({
    required this.index,
    required this.name,
    required this.onRemove,
  });

  @override
  Widget build(BuildContext context) {
    final main = mainAbcFamily(name);
    return Container(
      padding: EdgeInsets.fromLTRB(10, 8, 4, 8),
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(4),
        border: Border.all(color: AppTheme.border),
      ),
      child: Row(
        children: [
          SizedBox(
            width: 18,
            child: Text(
              '$index',
              style: TextStyle(color: AppTheme.textMuted, fontSize: 11),
            ),
          ),
          if (main != null) ...[
            AbcLetterBadge(letter: main, size: 24),
            SizedBox(width: 8),
          ],
          Expanded(
            child: Column(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Text(
                  name,
                  style: TextStyle(color: AppTheme.textPrimary, fontSize: 13),
                  overflow: TextOverflow.ellipsis,
                ),
                Text(
                  abcProfileLabel(name),
                  style: TextStyle(color: AppTheme.textSecondary, fontSize: 10.5),
                ),
              ],
            ),
          ),
          IconButton(
            tooltip: 'Hapus $name',
            visualDensity: VisualDensity.compact,
            onPressed: onRemove,
            icon: Icon(Icons.close, size: 16, color: AppTheme.textSecondary),
          ),
        ],
      ),
    );
  }
}

/// Where the compound data comes from, with a refresh button.
class _CatalogStatusRow extends StatelessWidget {
  final CatalogStatus status;
  final VoidCallback onRefresh;

  const _CatalogStatusRow({required this.status, required this.onRefresh});

  static String _when(DateTime? d) {
    if (d == null) return '';
    final hh = d.hour.toString().padLeft(2, '0');
    final mm = d.minute.toString().padLeft(2, '0');
    return ' · ${fmtDate(d)} $hh:$mm';
  }

  @override
  Widget build(BuildContext context) {
    final (IconData icon, Color color, String text) = switch (status.source) {
      CatalogSource.server => (Icons.cloud_done_outlined, AppTheme.green400, 'Data server${_when(status.updatedAt)}'),
      CatalogSource.cache => (Icons.cloud_off_outlined, AppTheme.textSecondary, 'Salinan tersimpan${_when(status.updatedAt)}'),
      CatalogSource.builtin => (Icons.inventory_2_outlined, AppTheme.textSecondary, 'Data bawaan aplikasi'),
    };
    final details = [
      '${status.count} bahan',
      if (status.skipped.isNotEmpty) '${status.skipped.length} dilewati (gugus UNIFAC belum didukung): ${status.skipped.join(', ')}',
      if (status.error != null) status.error!,
    ].join('\n');
    return Tooltip(
      message: details,
      child: Row(
        children: [
          Icon(icon, size: 14, color: color),
          SizedBox(width: 6),
          Expanded(
            child: Text(
              status.error != null && status.source != CatalogSource.server ? '$text · offline' : text,
              style: TextStyle(color: AppTheme.textMuted, fontSize: 10.5),
              overflow: TextOverflow.ellipsis,
            ),
          ),
          SizedBox(
            width: 28,
            height: 28,
            child: status.syncing
                ? Padding(
                    padding: EdgeInsets.all(7),
                    child: CircularProgressIndicator(strokeWidth: 1.5, color: AppTheme.green400),
                  )
                : IconButton(
                    tooltip: 'Perbarui data bahan dari server',
                    padding: EdgeInsets.zero,
                    iconSize: 16,
                    onPressed: onRefresh,
                    icon: Icon(Icons.refresh, color: AppTheme.textSecondary),
                  ),
          ),
        ],
      ),
    );
  }
}

class _AdviceHeader extends StatelessWidget {
  _AdviceHeader({MaterialStatus? status, String? title, String? chip, String? message})
      : title = status?.name ?? title!,
        chip = status?.label ?? chip!,
        message = status?.message ?? message!;

  final String title;
  final String chip;
  final String message;

  @override
  Widget build(BuildContext context) {
    const amber = Color(0xFFFFB74D);
    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Row(
          children: [
            Flexible(child: Text(title, style: TextStyle(color: AppTheme.textPrimary, fontWeight: FontWeight.w600))),
            SizedBox(width: 8),
            Container(
              padding: EdgeInsets.symmetric(horizontal: 8, vertical: 2),
              decoration: BoxDecoration(color: amber.withValues(alpha: 0.15), borderRadius: BorderRadius.circular(10)),
              child: Text(chip, style: TextStyle(color: amber, fontSize: 11)),
            ),
          ],
        ),
        SizedBox(height: 2),
        Text(message, style: TextStyle(color: AppTheme.textSecondary, fontSize: 12, height: 1.35)),
        SizedBox(height: 6),
      ],
    );
  }
}

class _CandidateTile extends StatelessWidget {
  const _CandidateTile({required this.candidate, required this.current, required this.action, required this.onPressed});

  final SwapCandidate candidate;

  /// Current imbalance (log); null for additions.
  final double? current;
  final String action;
  final VoidCallback onPressed;

  @override
  Widget build(BuildContext context) {
    final c = candidate;
    final check = c.check;
    final top = (c.profile.entries.toList()..sort((a, b) => b.value.compareTo(a.value))).take(2);
    return Container(
      margin: EdgeInsets.only(bottom: 6),
      padding: EdgeInsets.fromLTRB(12, 8, 8, 8),
      decoration: BoxDecoration(
        color: AppTheme.bgSurface,
        borderRadius: BorderRadius.circular(4),
        border: Border.all(color: check?.improves == true ? AppTheme.green800 : AppTheme.border),
      ),
      child: Row(
        children: [
          Expanded(
            child: Column(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Wrap(
                  spacing: 6,
                  crossAxisAlignment: WrapCrossAlignment.center,
                  children: [
                    for (final e in top)
                      Text('${e.key}${e.value.round()}',
                          style: TextStyle(color: AppTheme.green400, fontSize: 11, fontFamily: 'Courier')),
                    Text(c.label, style: TextStyle(color: AppTheme.textPrimary, fontWeight: FontWeight.w600)),
                  ],
                ),
                SizedBox(height: 2),
                Text(c.reason, style: TextStyle(color: AppTheme.textSecondary, fontSize: 12, height: 1.3)),
                if (check != null) ...[
                  SizedBox(height: 2),
                  Text(
                    'Setelah ditukar: ${check.converged ? 'seimbang' : 'selisih maks ${exp(check.score).toStringAsFixed(1)}×'}'
                    '${current == null ? '' : ' (sekarang ${exp(current!).toStringAsFixed(1)}×)'}'
                    '${check.stuck.isEmpty ? '' : ' · mentok: ${check.stuck.join(', ')}'}',
                    style: TextStyle(fontSize: 12, color: check.improves ? AppTheme.green200 : AppTheme.textMuted),
                  ),
                ],
              ],
            ),
          ),
          SizedBox(width: 8),
          OutlinedButton(
            onPressed: onPressed,
            style: OutlinedButton.styleFrom(
              foregroundColor: AppTheme.green200,
              side: BorderSide(color: AppTheme.green800),
            ),
            child: Text(action),
          ),
        ],
      ),
    );
  }
}
