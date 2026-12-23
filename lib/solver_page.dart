import 'responsive.dart';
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
import 'threshold_note.dart';
import 'note_role.dart';
import 'sheet.dart';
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
  bool _useRoleWeightsOfResult = true;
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

  /// Batch size as typed, in ml when [_inMl], otherwise in grams.
  double _batchAmount = 100.0;
  bool _inMl = false;
  late TextEditingController _batchController;
  List<FormulationEntry> _dosing = [];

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
  String? _thresholdWarning;

  /// Below this width the parameters and the results are two tabs instead of
  /// two columns.
  static const double _twoColumnMinWidth = 720;
  bool _showResultsTab = false;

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
      SnackBar(content: Text('Formula disimpan ke riwayat.')),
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
          content: Text('Pilih minimal 2 bahan dulu'),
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
      _showResultsTab = true;
      isLoading = false;
      _statuses = statuses;
      _useRoleWeightsOfResult = _useRoleWeights;
      _lastScore = solved.score;
      _lastConverged = solved.converged;
      _advice = null;
      _swapNote = null;
      // ── Phase 1+2: Build evaporation trajectory ───────────
      _trajectory = computeEvaporationTrajectory(
        fragrances: selectedList,
        fragranceX: optimizedFractions,
        solvents: solvents,
        solventX: [for (final r in solventRatios) r * tsf],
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
        batchGram: 100, // only the percentages are used
      );

      _thresholdWarning = thresholdWarning(selectedList);

      // ── Phase 9: IFRA / safety check ──────────────────────
      // buildFormulation keeps the order: fragrances first, then solvents.
      _safetyAlerts = checkFormulaSafety([
        for (var i = 0; i < selectedList.length; i++)
          SafetyInput(
            name: selectedList[i].name,
            cas: selectedList[i].cas,
            pct: formulationEntries[i].concentrationPct,
          ),
      ]);

      // ── Phase 7: Store formula record ─────────────────────
      final double longevity = projectedLongevityHours(
        compounds: selectedList,
        moleFractions: optimizedFractions,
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

    _dosing = _dosingFor(_batchAmount);
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      backgroundColor: AppTheme.bg,
      body: SafeArea(
        bottom: false,
        child: LayoutBuilder(
          builder: (context, box) {
            final narrow = box.maxWidth < _twoColumnMinWidth;
            return Column(
              children: [
                _buildTopBar(narrow: narrow),
                if (narrow) _buildTabs(),
                Expanded(
                  child: narrow
                      ? IndexedStack(
                          index: _showResultsTab ? 1 : 0,
                          sizing: StackFit.expand,
                          children: [_buildSidebar(narrow: true), _buildMainContent(narrow: true)],
                        )
                      : Row(
                          children: [
                            _buildSidebar(narrow: false),
                            Expanded(child: _buildMainContent(narrow: false)),
                          ],
                        ),
                ),
              ],
            );
          },
        ),
      ),
    );
  }

  /// Parameter | Hasil switch for narrow screens.
  Widget _buildTabs() {
    Widget tab(String label, bool results) {
      final selected = _showResultsTab == results;
      final color = selected ? AppTheme.brand : AppTheme.textSecondary;
      return Expanded(
        child: Semantics(
          selected: selected,
          button: true,
          child: InkWell(
            onTap: () => setState(() => _showResultsTab = results),
            child: Container(
              height: 48,
              decoration: BoxDecoration(
                border: Border(
                  bottom: BorderSide(color: selected ? AppTheme.brand : AppTheme.border, width: selected ? 3 : 1),
                ),
              ),
              alignment: Alignment.center,
              child: Text(label, style: TextStyle(color: color, fontSize: 15, fontWeight: FontWeight.w600)),
            ),
          ),
        ),
      );
    }

    return Material(
      color: AppTheme.bgSurface,
      child: Row(children: [tab('Parameter', false), tab('Hasil', true)]),
    );
  }

  Widget _buildTopBar({required bool narrow}) {
    return ColoredBox(
      color: AppTheme.brand,
      child: SizedBox(
        height: 56,
        child: Row(
          children: [
            SizedBox(width: narrow ? 4 : 12),
            IconButton(
              tooltip: 'Kembali ke beranda',
              onPressed: _goBack,
              icon: const Icon(Icons.arrow_back, color: Colors.white, size: 22),
            ),
            const SizedBox(width: 8),
            const Expanded(
              child: Text(
                'Kalkulator formula',
                maxLines: 1,
                overflow: TextOverflow.ellipsis,
                style: TextStyle(color: Colors.white, fontSize: 17, fontWeight: FontWeight.w600),
              ),
            ),
            if (isLoading)
              const Padding(
                padding: EdgeInsets.only(right: 20),
                child: Text('Menghitung…', style: TextStyle(color: Colors.white, fontSize: 14)),
              ),
          ],
        ),
      ),
    );
  }

  Widget _buildSidebar({required bool narrow}) {
    return Container(
      width: narrow ? null : 336,
      color: AppTheme.bgSurface,
      child: Column(
        children: [
          Expanded(
            child: SingleChildScrollView(
              padding: const EdgeInsets.fromLTRB(20, 24, 20, 24),
              child: Column(
                crossAxisAlignment: CrossAxisAlignment.stretch,
                children: [
                  const _Heading('Bahan wangi'),
                  _CatalogStatusRow(
                    status: CompoundCatalog.instance.status.value,
                    onRefresh: () => _refreshCatalog(fromUser: true),
                  ),
                  const SizedBox(height: 8),
                  _buildCompoundList(),
                  const SizedBox(height: 32),
                  const _Heading('Pelarut'),
                  const SizedBox(height: 10),
                  _buildSolventChoice(),
                  if (selectedSolvent == SolventOption.waterEthanol) ...[
                    const SizedBox(height: 16),
                    _ValueLine(
                      label: 'Air ${(waterRatio * 100).round()} %',
                      value: 'Etanol ${(ethanolRatio * 100).round()} %',
                    ),
                    Slider(
                      value: waterRatio,
                      min: 0.1,
                      max: 0.9,
                      divisions: 8,
                      padding: _sliderPadding,
                      onChanged: (value) => setState(() {
                        waterRatio = value;
                        ethanolRatio = 1.0 - value;
                      }),
                    ),
                  ],
                  const SizedBox(height: 32),
                  const _Heading('Kekuatan'),
                  const SizedBox(height: 10),
                  SegmentedButton<bool>(
                    segments: const [
                      ButtonSegment(value: true, label: Text('% massa')),
                      ButtonSegment(value: false, label: Text('Fraksi mol')),
                    ],
                    selected: {_useConcentration},
                    showSelectedIcon: false,
                    onSelectionChanged: (v) => setState(() => _useConcentration = v.first),
                  ),
                  const SizedBox(height: 16),
                  if (_useConcentration) ...[
                    _ValueLine(
                      label: 'Bahan wangi dalam produk',
                      value: '${concentrationPct.toStringAsFixed(0)} %',
                    ),
                    Slider(
                      value: concentrationPct,
                      min: 3,
                      max: 40,
                      divisions: 37,
                      padding: _sliderPadding,
                      onChanged: (v) => setState(() => concentrationPct = v),
                    ),
                    const Text(
                      'EDC 3–5 %, EDT 5–15 %, EDP 15–20 %, parfum 20–40 %',
                      style: TextStyle(color: AppTheme.textMuted, fontSize: 12.5),
                    ),
                  ] else ...[
                    _ValueLine(label: 'Fraksi mol pelarut', value: totalSolventFraction.toStringAsFixed(2)),
                    Slider(
                      value: totalSolventFraction,
                      min: 0.1,
                      max: 0.5,
                      divisions: 40,
                      padding: _sliderPadding,
                      onChanged: (value) => setState(() {
                        totalSolventFraction = value;
                        generateRandomFractions();
                      }),
                    ),
                    const Text(
                      'Cara Perfumery Ternary Diagram.',
                      style: TextStyle(color: AppTheme.textMuted, fontSize: 12.5),
                    ),
                  ],
                  const SizedBox(height: 24),
                  Row(
                    children: [
                      Expanded(
                        child: Column(
                          crossAxisAlignment: CrossAxisAlignment.start,
                          children: [
                            const Text(
                              'Top note dua kali lebih tercium',
                              style: TextStyle(color: AppTheme.textPrimary, fontSize: 14),
                            ),
                            Text(
                              _useRoleWeights
                                  ? 'Bobot 2 : 1 : 1, sama dengan mode konsultan.'
                                  : 'Semua bahan sama tercium (PTP klasik).',
                              style: const TextStyle(color: AppTheme.textMuted, fontSize: 12.5),
                            ),
                          ],
                        ),
                      ),
                      const SizedBox(width: 8),
                      Switch(value: _useRoleWeights, onChanged: (v) => setState(() => _useRoleWeights = v)),
                    ],
                  ),
                ],
              ),
            ),
          ),
          // Always in reach, however long the material list is.
          Container(
            padding: EdgeInsets.fromLTRB(20, 12, 20, 12 + MediaQuery.paddingOf(context).bottom),
            decoration: const BoxDecoration(border: Border(top: BorderSide(color: AppTheme.border))),
            child: SizedBox(
              width: double.infinity,
              height: 50,
              child: FilledButton(
                onPressed: isLoading ? null : solveEquations,
                child: Text(isLoading ? 'Menghitung…' : 'Hitung takaran', style: const TextStyle(fontSize: 16)),
              ),
            ),
          ),
        ],
      ),
    );
  }

  static const _sliderPadding = EdgeInsets.symmetric(vertical: 14, horizontal: 7);

  Widget _buildSolventChoice() {
    return Container(
      padding: const EdgeInsets.symmetric(horizontal: 12),
      decoration: BoxDecoration(
        color: AppTheme.bgCard,
        borderRadius: BorderRadius.circular(AppTheme.radius),
        border: Border.all(color: AppTheme.borderLight),
      ),
      child: DropdownButton<SolventOption>(
        isExpanded: true,
        value: selectedSolvent,
        dropdownColor: AppTheme.bgCard,
        underline: const SizedBox(),
        style: const TextStyle(fontFamily: AppTheme.font, color: AppTheme.textPrimary, fontSize: 15),
        onChanged: (v) => setState(() {
          selectedSolvent = v!;
          if (v == SolventOption.waterEthanol) {
            waterRatio = 0.6;
            ethanolRatio = 0.4;
          }
        }),
        items: [
          for (final (option, label) in const [
            (SolventOption.waterEthanol, 'Air dan etanol'),
            (SolventOption.water, 'Air'),
            (SolventOption.ethanol, 'Etanol'),
            (SolventOption.dpg, 'DPG'),
          ])
            DropdownMenuItem(value: option, child: Text(label)),
        ],
      ),
    );
  }

  /// Role, activity coefficient (with its two UNIFAC parts) and odour value.
  Widget _buildOdorValueTable() {
    final n = _lastSelectedList.length;
    const columns = [
      DataColumnSpec('Bahan'),
      DataColumnSpec('OV', width: 92, tooltip: 'Odour value'),
      DataColumnSpec('Bobot', width: 64, tooltip: 'Target OV relatif'),
      DataColumnSpec('γ', width: 80, tooltip: 'Koefisien aktivitas'),
      DataColumnSpec('ln γC', width: 80, tooltip: 'Bagian kombinatorial'),
      DataColumnSpec('ln γR', width: 80, tooltip: 'Bagian residual'),
      DataColumnSpec('Fraksi mol', width: 88),
    ];
    final weights = _useRoleWeightsOfResult
        ? defaultWeightsFor(_lastSelectedList)
        : List.filled(n, 1.0);
    Widget number(String t, {bool strong = false}) =>
        Text(t, style: figures(size: 14, weight: strong ? FontWeight.w500 : null));
    return Sheet(
      title: 'Odour value dan koefisien aktivitas',
      note: 'OV menunjukkan berapa kali lipat bahan melewati ambang baunya di udara.',
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          MinWidthScroll(
            minWidth: DataSheet.minWidthOf(columns),
            child: DataSheet(
              columns: columns,
              rows: [
                for (final (i, d) in _lastUnifacDecomposed.indexed)
                  DataSheetRow([
                    MaterialName(name: d.name, isSolvent: i >= n, sub: i >= n ? 'Pelarut' : null),
                    number(
                      i < n ? _formatOv(_lastOV[i]) : _formatOv(_lastSolventOVs[i - n]),
                      strong: true,
                    ),
                    number(i < n ? weights[i].toStringAsFixed(0) : ''),
                    number(d.gamma.toStringAsFixed(4)),
                    number(d.lnGammaC.toStringAsFixed(4)),
                    number(d.lnGammaR.toStringAsFixed(4)),
                    number(d.moleFraction.toStringAsFixed(4)),
                  ]),
              ],
            ),
          ),
          const SizedBox(height: 16),
          const Text(
            'γ di atas 1 berarti bahan lebih mudah menguap daripada di larutan ideal, di bawah 1 berarti lebih tertahan. '
            'ln γC berasal dari beda ukuran dan bentuk molekul, ln γR dari interaksi antar gugus fungsi.',
            style: TextStyle(color: AppTheme.textMuted, fontSize: 13, height: 1.45),
          ),
        ],
      ),
    );
  }

  static String _formatOv(double v) {
    if (v == 0) return '0';
    if (v.abs() >= 1e5 || v.abs() < 0.001) return v.toStringAsExponential(2);
    return v >= 100 ? v.toStringAsFixed(1) : v.toStringAsFixed(3);
  }

  Widget _buildMainContent({required bool narrow}) {
    if (result.isEmpty) return isLoading ? const SizedBox.expand() : _buildEmptyState(narrow: narrow);
    final panels = <Widget>[
      _buildGramSection(),
      if (_thresholdWarning != null) ThresholdNotice(message: _thresholdWarning!),
      _buildAdviceSection(),
      SafetyAlertsPanel(alerts: _safetyAlerts),
      if (_trajectory.isNotEmpty) ...[
        AbcHeadspaceCard(
          frames: _headspaceFrames(),
          borderRadius: AppTheme.radius,
          style: const AbcHeadspaceStyle(
            surface: AppTheme.bgCard,
            border: AppTheme.bgCard,
            text: AppTheme.textPrimary,
            muted: AppTheme.textMuted,
            track: AppTheme.bgCardHover,
            accent: AppTheme.brand,
          ),
        ),
        EvolutionChartWidget(trajectory: _trajectory, compounds: _lastSelectedList),
      ],
      if (_lastUnifacDecomposed.isNotEmpty) _buildOdorValueTable(),
      buildNotesAndTernary(_lastSelectedList, _lastFractions, _lastOV),
      buildOctonaryDiagram(
        _lastSelectedList,
        _lastFractions,
        _lastOV,
        _lastSolvents,
        _lastSolventRatios,
        _lastSolventOVs,
      ),
      if (_noteStates.isNotEmpty) ...[
        BlendProfilePanel(compounds: _lastSelectedList, moleFractions: _lastFractions),
        buildPwRoiPanel(_lastSelectedList, _lastFractions, _noteStates),
      ],
      if (_accordScores.isNotEmpty) AccordRadarWidget(scores: _accordScores),
      if (_lastGammas.isNotEmpty) ...[
        buildAccordIntelligence(_lastSelectedList, _lastFractions, _lastGammas),
        buildAccordEvolution(
          _lastSelectedList,
          _lastFractions,
          _lastSolvents,
          [for (final r in _lastSolventRatios) r * _lastTsf],
        ),
      ],
      if (_lastClimateReports.isNotEmpty) buildClimatePerformance(_lastClimateReports),
    ];
    return SingleChildScrollView(
      padding: narrow ? const EdgeInsets.fromLTRB(12, 20, 12, 32) : const EdgeInsets.fromLTRB(28, 28, 28, 48),
      child: Align(
        alignment: Alignment.topLeft,
        child: ConstrainedBox(
          constraints: const BoxConstraints(maxWidth: 980),
          child: Column(
            crossAxisAlignment: CrossAxisAlignment.stretch,
            children: [
              _buildResultsHeader(),
              for (final p in panels) Padding(padding: const EdgeInsets.only(top: 16), child: p),
            ],
          ),
        ),
      ),
    );
  }

  Widget _buildEmptyState({required bool narrow}) {
    return Center(
      child: SingleChildScrollView(
        padding: const EdgeInsets.all(24),
        child: ConstrainedBox(
          constraints: const BoxConstraints(maxWidth: 400),
          child: Column(
            crossAxisAlignment: CrossAxisAlignment.start,
            children: [
              // Clean strips: nothing dipped yet.
              Row(
                children: [
                  for (var i = 0; i < 5; i++)
                    const Padding(padding: EdgeInsets.only(right: 10), child: Blotter(color: Color(0xFFFBFCF9), height: 64)),
                ],
              ),
              const SizedBox(height: 24),
              const Text(
                'Belum ada takaran',
                style: TextStyle(color: AppTheme.textPrimary, fontSize: 24, fontWeight: FontWeight.w600),
              ),
              const SizedBox(height: 8),
              Text(
                '${narrow ? 'Di tab Parameter, tambahkan' : 'Tambahkan'} minimal 2 bahan wangi dan pilih pelarutnya, '
                'lalu tekan Hitung takaran.',
                style: const TextStyle(color: AppTheme.textSecondary, fontSize: 15, height: 1.5),
              ),
            ],
          ),
        ),
      ),
    );
  }

  Widget _buildResultsHeader() {
    return Wrap(
      alignment: WrapAlignment.spaceBetween,
      crossAxisAlignment: WrapCrossAlignment.center,
      spacing: 16,
      runSpacing: 12,
      children: [
        Column(
          crossAxisAlignment: CrossAxisAlignment.start,
          children: [
            const Text(
              'Hasil hitungan',
              style: TextStyle(color: AppTheme.textPrimary, fontSize: 26, fontWeight: FontWeight.w600, height: 1.15),
            ),
            const SizedBox(height: 4),
            Text(
              '${_lastSelectedList.length} bahan wangi, konsentrasi '
              '${concentrationPctOf(_lastFractions, _lastTsf, _lastSelectedList, _lastSolventRatios, _lastSolvents).toStringAsFixed(1)} % massa, '
              'fraksi mol pelarut ${_lastTsf.toStringAsFixed(2)}',
              style: const TextStyle(color: AppTheme.textSecondary, fontSize: 14),
            ),
          ],
        ),
        if (_pendingRecord != null)
          OutlinedButton(
            onPressed: _recordSaved ? null : _saveFormula,
            child: Text(_recordSaved ? 'Tersimpan' : 'Simpan formula'),
          ),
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
      _swapNote = '$oldName diganti ${c.label}. Tekan Hitung takaran untuk menghitung ulang.';
    });
  }

  void _applyAddition(SwapCandidate c) {
    setState(() {
      final add = c.names.where((n) => !selectedCompounds.contains(n)).toList();
      final room = maxCalculatorCompounds - selectedCompounds.length;
      selectedCompounds.addAll(add.take(room));
      generateRandomFractions();
      _advice = null;
      _swapNote = '${c.label} ditambahkan. Tekan Hitung takaran untuk menghitung ulang.';
    });
  }

  Widget _buildAdviceSection() {
    final flagged = _statuses.where((s) => !s.isOk).toList();
    final balanced = _lastConverged && flagged.isEmpty;
    final advice = _advice;
    final title = balanced
        ? 'OV seimbang sesuai target'
        : 'OV belum seimbang, selisih terbesar ${exp(_lastScore).toStringAsFixed(1)}×';
    if (_swapNote != null) {
      return Notice(
        text: _swapNote!,
        icon: Icons.update,
        color: AppTheme.brand,
        tint: AppTheme.brandTint,
      );
    }
    return Sheet(
      title: title,
      note: balanced
          ? 'Setiap bahan mencapai OV targetnya (bobot peran ${_useRoleWeightsOfResult ? '2 : 1 : 1' : 'sama'}).'
          : flagged.isEmpty
              ? 'Belum konvergen, tapi tidak ada bahan yang mentok di batas takaran.'
              : 'Bahan di bawah ini mentok di batas takaran, jadi takarannya tidak bisa diatur lagi.',
      trailing: balanced
          ? null
          : FilledButton(
              onPressed: _adviceLoading ? null : _findReplacements,
              child: Text(_adviceLoading ? 'Mencoba pengganti…' : (advice == null ? 'Cari pengganti' : 'Cari ulang')),
            ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          for (final (i, st) in flagged.indexed) ...[
            if (i > 0) const SizedBox(height: 16),
            _AdviceHeader(status: st),
            if (advice != null) ..._candidatesFor(advice, st),
          ],
          if (advice != null)
            for (final add in advice.additions) ...[
              const SizedBox(height: 16),
              _AdviceHeader(title: 'Peran ${add.role}', chip: 'Kurang', message: add.message),
              for (final c in add.candidates)
                _CandidateTile(candidate: c, current: null, action: 'Tambah', onPressed: () => _applyAddition(c)),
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
          child: const Text('Belum ada calon yang cocok di katalog.', style: TextStyle(color: AppTheme.textMuted, fontSize: 14)),
        ),
      ];
    }
    return [
      for (final c in a.candidates)
        _CandidateTile(candidate: c, current: advice.score, action: 'Ganti', onPressed: () => _applySwap(st.name, c)),
    ];
  }

  /// The last result scaled to [amount] grams, or ml when [_inMl].
  List<FormulationEntry> _dosingFor(double amount) {
    List<FormulationEntry> build(double grams) => buildFormulation(
          fragranceComps: _lastSelectedList,
          fragranceFractions: _lastFractions,
          solventComps: _lastSolvents,
          solventRatios: _lastSolventRatios,
          totalSolventFraction: _lastTsf,
          batchGram: grams,
        );
    return build(_inMl ? 100 * amount / batchVolumeMl(build(100)) : amount);
  }

  /// Switches the unit; the batch itself stays the same size.
  void _setUnit(bool ml) {
    if (ml == _inMl) return;
    setState(() {
      _batchAmount = ml ? batchVolumeMl(_dosing) : _dosing.fold(0.0, (a, e) => a + e.massGram);
      _inMl = ml;
      _batchController.text = _batchAmount.toStringAsFixed(2).replaceFirst(RegExp(r'\.?0+$'), '');
    });
  }

  /// The recipe: what to weigh in grams, or measure in ml.
  Widget _buildGramSection() {
    if (_dosing.isEmpty) return const SizedBox.shrink();
    final weighed = [for (final e in _dosing) if (e.volumeMl == null) e.name];
    final columns = [
      const DataColumnSpec('Bahan'),
      DataColumnSpec(_inMl ? 'ml' : 'Gram', width: 88),
      const DataColumnSpec('% massa', width: 80),
      const DataColumnSpec('Fraksi mol', width: 92),
      const DataColumnSpec('Massa molar', width: 100),
    ];
    final roles = {for (final c in _lastSelectedList) c.name: psatRole(c.psat)};
    return Sheet(
      title: 'Takaran',
      trailing: Wrap(
        crossAxisAlignment: WrapCrossAlignment.center,
        spacing: 16,
        runSpacing: 8,
        children: [
          SegmentedButton<bool>(
            segments: const [
              ButtonSegment(value: false, label: Text('g')),
              ButtonSegment(value: true, label: Text('ml')),
            ],
            selected: {_inMl},
            showSelectedIcon: false,
            onSelectionChanged: (v) => _setUnit(v.first),
          ),
          Row(
            mainAxisSize: MainAxisSize.min,
            children: [
              const Text('Jumlah yang dibuat', style: TextStyle(color: AppTheme.textSecondary, fontSize: 14)),
              const SizedBox(width: 10),
              SizedBox(
                width: 104,
                child: TextField(
                  controller: _batchController,
                  keyboardType: const TextInputType.numberWithOptions(decimal: true),
                  textAlign: TextAlign.right,
                  style: figures(size: 15),
                  decoration: InputDecoration(
                    isDense: true,
                    suffixText: _inMl ? ' ml' : ' g',
                    contentPadding: const EdgeInsets.symmetric(horizontal: 10, vertical: 10),
                    border: const OutlineInputBorder(),
                  ),
                  onChanged: (val) {
                    final parsed = double.tryParse(val.trim().replaceAll(',', '.'));
                    if (parsed == null || parsed <= 0) return;
                    setState(() {
                      _batchAmount = parsed;
                      _dosing = _dosingFor(parsed);
                    });
                  },
                ),
              ),
            ],
          ),
        ],
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          MinWidthScroll(
            minWidth: DataSheet.minWidthOf(columns),
            child: DataSheet(
              columns: columns,
              rows: [
                for (final e in _dosing)
                  DataSheetRow([
                    MaterialName(
                      name: e.name,
                      isSolvent: e.isSolvent,
                      sub: e.isSolvent
                          ? 'Pelarut'
                          : roles[e.name] == null
                              ? null
                              : psatRoleLabel(roles[e.name]!),
                      subColor: e.isSolvent || roles[e.name] == null
                          ? AppTheme.solvent
                          : psatRoleColor(roles[e.name]!),
                    ),
                    Text(
                      !_inMl
                          ? e.massGram.toStringAsFixed(3)
                          : e.volumeMl?.toStringAsFixed(3) ?? '${e.massGram.toStringAsFixed(3)} g',
                      style: figures(size: 16, weight: FontWeight.w500),
                    ),
                    Text(e.concentrationPct.toStringAsFixed(2), style: figures(size: 14)),
                    Text(e.moleFraction.toStringAsFixed(4), style: figures(size: 14)),
                    Text(e.mw.toStringAsFixed(1), style: figures(size: 14)),
                  ]),
                DataSheetRow([
                  const Text('Total', style: TextStyle(color: AppTheme.textPrimary, fontSize: 14, fontWeight: FontWeight.w600)),
                  Text(_inMl ? '± ${_batchAmount.toStringAsFixed(2)}' : _batchAmount.toStringAsFixed(3), style: figures(size: 16, weight: FontWeight.w500)),
                  Text('100', style: figures(size: 14)),
                  const SizedBox(),
                  const SizedBox(),
                ], strong: true),
              ],
            ),
          ),
          if (_inMl)
            Padding(
              padding: const EdgeInsets.only(top: 12),
              child: Text(
                [
                  if (weighed.isNotEmpty) 'Timbang dalam gram: ${weighed.join(', ')} (padat atau belum ada densitasnya).',
                  'Volume dihitung pada sekitar 25 °C. Totalnya perkiraan karena campuran etanol dan air sedikit menyusut. Untuk hasil paling tepat, timbang dalam gram.',
                ].join(' '),
                style: const TextStyle(color: AppTheme.textMuted, fontSize: 13, height: 1.45),
              ),
            ),
        ],
      ),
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
          const Padding(
            padding: EdgeInsets.only(bottom: 12),
            child: Text(
              'Tambahkan 2 sampai 12 bahan. Daftarnya bisa disaring per famili aroma ABC.',
              style: TextStyle(color: AppTheme.textSecondary, fontSize: 14, height: 1.45),
            ),
          )
        else ...[
          for (final name in selectedCompounds)
            _SelectedCompoundTile(name: name, onRemove: () => _removeCompound(name)),
          const SizedBox(height: 12),
        ],
        OutlinedButton.icon(
          onPressed: full || isLoading ? null : _addCompounds,
          icon: const Icon(Icons.add, size: 18),
          label: Text(full ? 'Batas $maxCalculatorCompounds bahan tercapai' : 'Tambah bahan'),
          style: OutlinedButton.styleFrom(minimumSize: const Size.fromHeight(46)),
        ),
        if (count > 0)
          Padding(
            padding: const EdgeInsets.only(top: 4),
            child: Row(
              children: [
                Expanded(
                  child: Text(
                    '$count dari $maxCalculatorCompounds bahan',
                    style: const TextStyle(color: AppTheme.textMuted, fontSize: 13),
                  ),
                ),
                TextButton(onPressed: isLoading ? null : _clearCompounds, child: const Text('Hapus semua')),
              ],
            ),
          ),
      ],
    );
  }
}

class _Heading extends StatelessWidget {
  const _Heading(this.text);

  final String text;

  @override
  Widget build(BuildContext context) => Text(
        text,
        style: const TextStyle(color: AppTheme.textPrimary, fontSize: 18, fontWeight: FontWeight.w600),
      );
}

/// Slider caption: name on the left, current value on the right.
class _ValueLine extends StatelessWidget {
  const _ValueLine({required this.label, required this.value});

  final String label;
  final String value;

  @override
  Widget build(BuildContext context) => Row(
        children: [
          Expanded(child: Text(label, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14))),
          Text(
            value,
            style: const TextStyle(color: AppTheme.textPrimary, fontSize: 15, fontWeight: FontWeight.w600),
          ),
        ],
      );
}

class _SelectedCompoundTile extends StatelessWidget {
  const _SelectedCompoundTile({required this.name, required this.onRemove});

  final String name;
  final VoidCallback onRemove;

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: const EdgeInsets.symmetric(vertical: 6),
      decoration: const BoxDecoration(border: Border(bottom: BorderSide(color: AppTheme.border))),
      child: Row(
        children: [
          Expanded(child: MaterialName(name: name, sub: abcProfileLabel(name))),
          IconButton(
            tooltip: 'Hapus $name',
            onPressed: onRemove,
            icon: const Icon(Icons.close, size: 18, color: AppTheme.textSecondary),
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
    return ', ${fmtDate(d)} $hh:$mm';
  }

  @override
  Widget build(BuildContext context) {
    final (IconData icon, Color color, String text) = switch (status.source) {
      CatalogSource.server => (Icons.cloud_done_outlined, AppTheme.brand, 'Data server${_when(status.updatedAt)}'),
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
              status.error != null && status.source != CatalogSource.server ? '$text (offline)' : text,
              style: TextStyle(color: AppTheme.textMuted, fontSize: 13),
              overflow: TextOverflow.ellipsis,
            ),
          ),
          SizedBox(
            width: 28,
            height: 28,
            child: status.syncing
                ? Padding(
                    padding: EdgeInsets.all(7),
                    child: CircularProgressIndicator(strokeWidth: 1.5, color: AppTheme.brand),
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
    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Wrap(
          spacing: 10,
          crossAxisAlignment: WrapCrossAlignment.center,
          children: [
            Text(title, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 15, fontWeight: FontWeight.w600)),
            Text(chip, style: const TextStyle(color: AppTheme.warn, fontSize: 14, fontWeight: FontWeight.w600)),
          ],
        ),
        const SizedBox(height: 2),
        Text(message, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 14, height: 1.4)),
        const SizedBox(height: 4),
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
    return Container(
      padding: const EdgeInsets.symmetric(vertical: 10),
      decoration: const BoxDecoration(border: Border(top: BorderSide(color: AppTheme.border))),
      child: Row(
        children: [
          Expanded(
            child: Column(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Text(c.label, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, fontWeight: FontWeight.w600)),
                const SizedBox(height: 2),
                Text(c.reason, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13.5, height: 1.35)),
                if (check != null) ...[
                  const SizedBox(height: 2),
                  Text(
                    'Setelah ditukar: ${check.converged ? 'seimbang' : 'selisih maks ${exp(check.score).toStringAsFixed(1)}×'}'
                    '${current == null ? '' : ' (sekarang ${exp(current!).toStringAsFixed(1)}×)'}'
                    '${check.stuck.isEmpty ? '' : ', mentok: ${check.stuck.join(', ')}'}',
                    style: TextStyle(
                      fontSize: 13.5,
                      fontWeight: check.improves ? FontWeight.w600 : FontWeight.w400,
                      color: check.improves ? AppTheme.brand : AppTheme.textMuted,
                    ),
                  ),
                ],
              ],
            ),
          ),
          const SizedBox(width: 12),
          OutlinedButton(onPressed: onPressed, child: Text(action)),
        ],
      ),
    );
  }
}
