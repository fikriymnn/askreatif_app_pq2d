import 'dart:math' as math;

import 'package:askreatif_app/abc_headspace_card.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/api_client.dart';
import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../theme.dart';
import '../widgets/common.dart';
import '../safety.dart';
import 'order_actions.dart';
import 'smelling_page.dart';

/// Product strength presets (fragrance materials, mass % of the product).
const concentrationPresets = <(String, double)>[
  ('Extrait', 25),
  ('EDP', 18),
  ('EDT', 10),
  ('EDC', 4),
];

const volumePresets = <double>[30, 50, 100];

/// Step 3: any number of materials → solver v2 → recipe in grams and ml,
/// odour balance, dry-down and warnings; then save and order.
class FormulaPage extends StatefulWidget {
  const FormulaPage({super.key, this.session, this.customer, this.initialMaterialIds = const []});

  final Consultation? session;
  final Customer? customer;
  final List<int> initialMaterialIds;

  @override
  State<FormulaPage> createState() => _FormulaPageState();
}

class _FormulaPageState extends State<FormulaPage> {
  late final List<int> _ids = [...widget.initialMaterialIds];
  final Map<int, NoteRole> _roles = {};
  int? _solventId;
  double _concentration = 18;

  /// Batch size as typed, in grams when [_inGram], otherwise in ml.
  double _amount = 50;
  bool _inGram = false;
  static const _defaultWeights = {NoteRole.top: 2.0, NoteRole.heart: 1.0, NoteRole.base: 1.0};
  final Map<NoteRole, double> _weights = {..._defaultWeights};

  /// Quick adjustments per material (1 = unchanged); see [_QuickAdjust].
  final Map<int, double> _materialWeights = {};
  final _amountCtl = TextEditingController(text: '50');

  SolveResult? _result;
  SolveRequest? _resultFor;
  bool _computing = false;
  String? _error;
  Customer? _customer;
  Formulation? _saved;
  final _resultsKey = GlobalKey();

  @override
  void initState() {
    super.initState();
    _customer = widget.customer;
    if (_customer == null && widget.session != null) _loadCustomer();
  }

  Future<void> _loadCustomer() async {
    try {
      final c = await ConsultantScope.read(context).api.customer(widget.session!.customerId);
      if (mounted) setState(() => _customer = c);
    } on ApiException {
      // The name is only used for labels; the page still works without it.
    }
  }

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    final solvents = ConsultantScope.of(context).solventMaterials;
    if (_solventId == null && solvents.isNotEmpty) {
      _solventId = solvents
          .firstWhere((m) => m.name.toLowerCase() == 'ethanol', orElse: () => solvents.first)
          .id;
    }
  }

  @override
  void dispose() {
    _amountCtl.dispose();
    super.dispose();
  }

  SolveRequest? get _request {
    if (_ids.length < 2 || _solventId == null) return null;
    return SolveRequest(
      fragranceIds: [..._ids],
      solvents: [SolventPart(_solventId!)],
      concentrationPct: _concentration,
      volumeMl: _inGram ? null : _amount,
      batchGram: _inGram ? _amount : null,
      roles: {..._roles},
      roleWeights: {..._weights},
      materialWeights: {
        for (final e in _materialWeights.entries)
          if (_ids.contains(e.key) && (e.value - 1).abs() > 1e-9) e.key: e.value,
      },
    );
  }

  bool get _stale {
    final r = _request;
    if (r == null || _resultFor == null) return _result != null;
    return _key(r) != _key(_resultFor!);
  }

  static String _key(SolveRequest r) => r.toJson().toString();

  void _changed(VoidCallback fn) => setState(() {
        fn();
        _saved = null;
        _rec = null; // advice was for the old inputs
      });

  // Recommendations: only when the consultant presses "Cari rekomendasi".
  RecommendResult? _rec;
  bool _recLoading = false;
  String? _recError;

  Future<void> _recommend() async {
    final req = _request;
    if (req == null) return;
    setState(() {
      _recLoading = true;
      _recError = null;
    });
    try {
      final r = await ConsultantScope.read(context).api.recommend(
            req,
            targetFamilies: widget.session?.suggestedFamilies ?? const [],
          );
      if (mounted) setState(() => _rec = r);
    } on ApiException catch (e) {
      if (mounted) setState(() => _recError = e.message);
    } finally {
      if (mounted) setState(() => _recLoading = false);
    }
  }

  /// Puts [c] (and its partner) in place of [oldId]; recompute stays manual.
  void _swap(int oldId, Candidate c) {
    final name = ConsultantScope.read(context).materialById[oldId]?.name ?? 'Bahan';
    _changed(() {
      final at = _ids.indexOf(oldId);
      _ids.remove(oldId);
      _roles.remove(oldId);
      _materialWeights.remove(oldId);
      for (final id in [c.materialId, ?c.partnerId]) {
        if (!_ids.contains(id)) _ids.insert(at < 0 ? _ids.length : math.min(at, _ids.length), id);
      }
    });
    showInfo(context, '$name diganti ${c.label}. Tekan “Hitung ulang” untuk melihat hasilnya.');
  }

  void _add(Candidate c) {
    _changed(() {
      for (final id in [c.materialId, ?c.partnerId]) {
        if (!_ids.contains(id)) _ids.add(id);
      }
    });
    showInfo(context, '${c.label} ditambahkan. Tekan “Hitung ulang” untuk melihat hasilnya.');
  }

  /// Change a target from the results, then recompute right away.
  void _adjust(VoidCallback fn) {
    _changed(fn);
    _compute();
  }

  Future<void> _compute() async {
    final req = _request;
    if (req == null) return;
    setState(() {
      _computing = true;
      _error = null;
    });
    try {
      final res = await ConsultantScope.read(context).api.solve(req);
      if (!mounted) return;
      setState(() {
        _result = res;
        _resultFor = req;
      });
      // On one-column layouts the results sit below the inputs: bring them
      // into view so the consultant sees that something happened.
      if (windowSizeOf(context) != WindowSize.expanded) {
        WidgetsBinding.instance.addPostFrameCallback((_) {
          final ctx = _resultsKey.currentContext;
          if (ctx != null && ctx.mounted) {
            Scrollable.ensureVisible(ctx, duration: const Duration(milliseconds: 350), curve: Curves.easeOutCubic);
          }
        });
      }
    } on ApiException catch (e) {
      if (mounted) setState(() => _error = e.message);
    } finally {
      if (mounted) setState(() => _computing = false);
    }
  }

  Future<void> _addMaterials() async {
    final picked = await pickMaterials(context, exclude: {..._ids}, title: 'Tambah bahan ke formula');
    if (picked.isNotEmpty) _changed(() => _ids.addAll(picked));
  }

  Future<void> _save() async {
    final req = _resultFor;
    if (req == null) return;
    final api = ConsultantScope.read(context).api;
    final name = await _askName();
    if (name == null || !mounted) return;
    try {
      final f = await api.createFormulation(req, name: name, consultationId: widget.session?.id);
      if (!mounted) return;
      setState(() => _saved = f);
      showInfo(context, 'Formula “${f.name}” disimpan');
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    }
  }

  Future<String?> _askName() {
    final who = _customer?.name;
    final ctl = TextEditingController(text: '${who ?? 'Formula'}, ${fmtDate(DateTime.now())}');
    return showDialog<String>(
      context: context,
      builder: (context) => AlertDialog(
        title: const Text('Simpan formula'),
        content: TextField(
          controller: ctl,
          autofocus: true,
          decoration: const InputDecoration(labelText: 'Nama formula', border: OutlineInputBorder()),
          onSubmitted: (v) => Navigator.of(context).pop(v.trim().isEmpty ? null : v.trim()),
        ),
        actions: [
          TextButton(onPressed: () => Navigator.of(context).pop(), child: const Text('Batal')),
          FilledButton(
            onPressed: () => Navigator.of(context).pop(ctl.text.trim().isEmpty ? null : ctl.text.trim()),
            child: const Text('Simpan'),
          ),
        ],
      ),
    );
  }

  Future<void> _order() async {
    final f = _saved;
    final customer = _customer;
    if (f == null || customer == null) return;
    final order = await showCreateOrderDialog(
      context,
      customer: customer,
      formulation: f,
      volumeMl: _inGram ? _result?.volumeMl : _amount,
      concentrationPct: _concentration,
    );
    if (order != null && mounted) {
      showInfo(context, 'Order #${order.id} dibuat, lihat di tab Order');
    }
  }

  @override
  Widget build(BuildContext context) {
    final size = windowSizeOf(context);
    final inputs = _Inputs(state: this);
    final results = _ResultsPane(key: _resultsKey, state: this);
    return Scaffold(
      appBar: AppBar(
        backgroundColor: AppTheme.bg,
        title: Text(_customer == null ? 'Susun formula' : 'Formula untuk ${_customer!.name}'),
      ),
      body: size == WindowSize.expanded
          ? Row(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                SizedBox(
                  width: 420,
                  child: ListView(padding: const EdgeInsets.fromLTRB(24, 12, 12, 24), children: [inputs]),
                ),
                const VerticalDivider(width: 1, color: AppTheme.border),
                Expanded(
                  child: ListView(padding: const EdgeInsets.fromLTRB(12, 12, 24, 24), children: [results]),
                ),
              ],
            )
          : PageFrame(
              maxWidth: 760,
              child: ListView(
                padding: const EdgeInsets.symmetric(vertical: 12),
                children: [inputs, const SizedBox(height: 16), results, const SizedBox(height: 24)],
              ),
            ),
    );
  }
}

// ---------------------------------------------------------------- inputs
class _Inputs extends StatelessWidget {
  const _Inputs({required this.state});

  final _FormulaPageState state;

  @override
  Widget build(BuildContext context) {
    final s = state;
    final c = ConsultantScope.of(context);
    final byId = c.materialById;
    final solvents = c.solventMaterials;

    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        SectionCard(
          title: 'Bahan',
          subtitle: '${s._ids.length} bahan, minimal 2',
          trailing: IconButton.filledTonal(
            tooltip: 'Tambah bahan',
            onPressed: s._addMaterials,
            icon: const Icon(Icons.add),
          ),
          padding: const EdgeInsets.fromLTRB(16, 16, 8, 8),
          child: s._ids.isEmpty
              ? const Padding(
                  padding: EdgeInsets.only(bottom: 8, right: 8),
                  child: Text(
                    'Tambahkan bahan dari katalog, atau mulai dari bahan yang disukai pelanggan.',
                    style: TextStyle(color: AppTheme.textSecondary),
                  ),
                )
              : Column(
                  children: [
                    for (final id in s._ids)
                      if (byId[id] case final m?)
                        _IngredientRow(
                          material: m,
                          role: s._roles[id],
                          onRole: (r) => s._changed(() => r == null ? s._roles.remove(id) : s._roles[id] = r),
                          onRemove: () => s._changed(() {
                            s._ids.remove(id);
                            s._roles.remove(id);
                            s._materialWeights.remove(id);
                          }),
                        ),
                  ],
                ),
        ),
        const SizedBox(height: 12),
        SectionCard(
          title: 'Produk',
          child: Column(
            crossAxisAlignment: CrossAxisAlignment.start,
            children: [
              const Text('Konsentrasi', style: TextStyle(color: AppTheme.textSecondary)),
              const SizedBox(height: 8),
              Wrap(
                spacing: 8,
                runSpacing: 8,
                children: [
                  for (final (label, pct) in concentrationPresets)
                    ChoiceChip(
                      label: Text('$label ${fmtNum(pct, digits: 0)}%'),
                      selected: s._concentration == pct,
                      onSelected: (_) => s._changed(() => s._concentration = pct),
                    ),
                ],
              ),
              Row(
                children: [
                  Expanded(
                    child: Slider(
                      value: s._concentration,
                      min: 2,
                      max: 40,
                      divisions: 38,
                      label: fmtPct(s._concentration, digits: 0),
                      onChanged: (v) => s._changed(() => s._concentration = v.roundToDouble()),
                    ),
                  ),
                  SizedBox(
                    width: 48,
                    child: Text(fmtPct(s._concentration, digits: 0), textAlign: TextAlign.end),
                  ),
                ],
              ),
              const SizedBox(height: 8),
              Row(
                children: [
                  const Expanded(child: Text('Jumlah yang dibuat', style: TextStyle(color: AppTheme.textSecondary))),
                  SegmentedButton<bool>(
                    segments: const [
                      ButtonSegment(value: true, label: Text('g')),
                      ButtonSegment(value: false, label: Text('ml')),
                    ],
                    selected: {s._inGram},
                    showSelectedIcon: false,
                    onSelectionChanged: (v) => s._changed(() => s._inGram = v.first),
                  ),
                ],
              ),
              const SizedBox(height: 8),
              Row(
                children: [
                  Expanded(
                    child: Wrap(
                      spacing: 8,
                      runSpacing: 8,
                      children: [
                        for (final v in volumePresets)
                          ChoiceChip(
                            label: Text('${fmtNum(v, digits: 0)} ${s._inGram ? 'g' : 'ml'}'),
                            selected: s._amount == v,
                            onSelected: (_) => s._changed(() {
                              s._amount = v;
                              s._amountCtl.text = fmtNum(v, digits: 0);
                            }),
                          ),
                      ],
                    ),
                  ),
                  SizedBox(
                    width: 96,
                    child: TextField(
                      controller: s._amountCtl,
                      keyboardType: const TextInputType.numberWithOptions(decimal: true),
                      textAlign: TextAlign.end,
                      decoration: InputDecoration(
                        suffixText: s._inGram ? 'g' : 'ml',
                        isDense: true,
                        border: const OutlineInputBorder(),
                      ),
                      onChanged: (t) {
                        final v = double.tryParse(t.replaceAll(',', '.'));
                        if (v != null && v > 0 && v <= 5000) s._changed(() => s._amount = v);
                      },
                    ),
                  ),
                ],
              ),
              if (solvents.length > 1) ...[
                const SizedBox(height: 16),
                const Text('Pelarut', style: TextStyle(color: AppTheme.textSecondary)),
                const SizedBox(height: 8),
                Wrap(
                  spacing: 8,
                  children: [
                    for (final m in solvents)
                      ChoiceChip(
                        label: Text(m.name),
                        selected: s._solventId == m.id,
                        onSelected: (_) => s._changed(() => s._solventId = m.id),
                      ),
                  ],
                ),
              ],
            ],
          ),
        ),
        const SizedBox(height: 12),
        Material(
          color: AppTheme.bgCard,
          shape: RoundedRectangleBorder(
            borderRadius: BorderRadius.circular(AppTheme.radius),
          ),
          clipBehavior: Clip.antiAlias,
          child: Theme(
            data: Theme.of(context).copyWith(dividerColor: Colors.transparent),
            child: ExpansionTile(
              title: const Text('Bobot peran'),
              subtitle: Text(
                'Top ${fmtNum(s._weights[NoteRole.top]!, digits: 1)} : '
                'Heart ${fmtNum(s._weights[NoteRole.heart]!, digits: 1)} : '
                'Base ${fmtNum(s._weights[NoteRole.base]!, digits: 1)}',
                style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary),
              ),
              childrenPadding: const EdgeInsets.fromLTRB(16, 0, 16, 12),
              children: [
                const Text(
                  'Target OV relatif tiap peran. 2 : 1 : 1 artinya top note dibuat dua kali lebih '
                  'tercium daripada heart dan base saat baru disemprot.',
                  style: TextStyle(fontSize: 13, color: AppTheme.textSecondary, height: 1.4),
                ),
                for (final r in NoteRole.values)
                  Row(
                    children: [
                      SizedBox(width: 56, child: Text(r.label, style: TextStyle(color: roleColor(r.api)))),
                      Expanded(
                        child: Slider(
                          value: s._weights[r]!,
                          min: 0.5,
                          max: 4,
                          divisions: 7,
                          label: fmtNum(s._weights[r]!, digits: 1),
                          onChanged: (v) => s._changed(() => s._weights[r] = v),
                        ),
                      ),
                    ],
                  ),
              ],
            ),
          ),
        ),
        const SizedBox(height: 16),
        FilledButton.icon(
          onPressed: s._request == null || s._computing ? null : s._compute,
          icon: s._computing
              ? const SizedBox.square(dimension: 18, child: CircularProgressIndicator(strokeWidth: 2))
              : const Icon(Icons.calculate_outlined),
          label: Text(s._result == null ? 'Hitung komposisi' : 'Hitung ulang'),
          style: FilledButton.styleFrom(minimumSize: const Size.fromHeight(52)),
        ),
      ],
    );
  }
}

class _IngredientRow extends StatelessWidget {
  const _IngredientRow({required this.material, required this.role, required this.onRole, required this.onRemove});

  final Ingredient material;
  final NoteRole? role;
  final ValueChanged<NoteRole?> onRole;
  final VoidCallback onRemove;

  @override
  Widget build(BuildContext context) {
    final effective = role ?? material.effectiveRole;
    return Padding(
      padding: const EdgeInsets.symmetric(vertical: 4),
      child: Row(
        children: [
          FamilyBadge(code: material.abcFamily),
          const SizedBox(width: 10),
          Expanded(
            child: Text(material.name, maxLines: 1, overflow: TextOverflow.ellipsis),
          ),
          // String values: a null item would count as "menu cancelled".
          PopupMenuButton<String>(
            tooltip: 'Peran',
            initialValue: role?.api ?? 'auto',
            onSelected: (v) => onRole(NoteRole.parse(v)),
            itemBuilder: (_) => [
              PopupMenuItem(
                value: 'auto',
                child: Text('Otomatis (${material.effectiveRole.label})'),
              ),
              for (final r in NoteRole.values) PopupMenuItem(value: r.api, child: Text(r.label)),
            ],
            child: Padding(
              padding: const EdgeInsets.symmetric(horizontal: 4, vertical: 6),
              child: RoleChip(role: effective, auto: role == null && material.noteRole == null),
            ),
          ),
          IconButton(
            tooltip: 'Hapus',
            visualDensity: VisualDensity.compact,
            onPressed: onRemove,
            icon: const Icon(Icons.close, size: 18, color: AppTheme.textSecondary),
          ),
        ],
      ),
    );
  }
}

// --------------------------------------------------------------- results
class _ResultsPane extends StatelessWidget {
  const _ResultsPane({super.key, required this.state});

  final _FormulaPageState state;

  @override
  Widget build(BuildContext context) {
    final s = state;
    final r = s._result;
    if (s._error != null) {
      return NoticeBox(text: s._error!, icon: Icons.error_outline, color: AppTheme.danger);
    }
    if (r == null) {
      return const SectionCard(
        child: Padding(
          padding: EdgeInsets.symmetric(vertical: 24),
          child: MessagePanel(
            icon: Icons.science_outlined,
            title: 'Belum dihitung',
            message: 'Pilih bahan, konsentrasi, dan jumlah yang dibuat, lalu tekan “Hitung komposisi”. '
                'Hasilnya resep dalam gram dan ml, keseimbangan bau, dan perkiraan dry-down.',
          ),
        ),
      );
    }
    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        if (s._stale) ...[
          NoticeBox(
            text: 'Input berubah sejak perhitungan terakhir. Tekan “Hitung ulang” agar resep sesuai.',
            icon: Icons.update,
          ),
          const SizedBox(height: 12),
        ],
        _Summary(result: r, inGram: s._resultFor?.batchGram != null),
        const SizedBox(height: 12),
        SafetyCard(alerts: componentSafety(context, r.components)),
        const SizedBox(height: 12),
        for (final w in r.warnings) ...[NoticeBox(text: w), const SizedBox(height: 8)],
        _Recipe(result: r),
        const SizedBox(height: 12),
        _OdourBalance(result: r),
        if (r.headspaceAbc.isNotEmpty) ...[const SizedBox(height: 12), _HeadspaceAbc(result: r)],
        const SizedBox(height: 12),
        _QuickAdjust(state: s),
        const SizedBox(height: 12),
        _Recommendations(state: s),
        if (r.dryDown.isNotEmpty) ...[const SizedBox(height: 12), _DryDown(result: r)],
        const SizedBox(height: 16),
        Wrap(
          spacing: 12,
          runSpacing: 12,
          alignment: WrapAlignment.end,
          children: [
            if (s._saved == null)
              FilledButton.icon(
                onPressed: s._stale ? null : s._save,
                icon: const Icon(Icons.save_outlined),
                label: const Text('Simpan formula'),
              )
            else ...[
              OutlinedButton.icon(
                onPressed: null,
                icon: const Icon(Icons.check),
                label: Text('Tersimpan: ${s._saved!.name}'),
              ),
              FilledButton.icon(
                onPressed: s._customer == null ? null : s._order,
                icon: const Icon(Icons.shopping_bag_outlined),
                label: const Text('Buat order'),
              ),
            ],
          ],
        ),
      ],
    );
  }
}

class _Summary extends StatelessWidget {
  const _Summary({required this.result, required this.inGram});

  final SolveResult result;

  /// The batch was asked for in grams: show grams first.
  final bool inGram;

  @override
  Widget build(BuildContext context) {
    final r = result;
    final tiles = [
      ('Konsentrasi', fmtPct(r.concentrationPct), 'bahan wangi / total berat'),
      inGram
          ? ('Isi', fmtGram(r.batchGram), r.volumeMl == null ? 'volume belum diketahui' : 'sekitar ${fmtMl(r.volumeMl!)}')
          : ('Isi', r.volumeMl == null ? '—' : fmtMl(r.volumeMl!), 'total ${fmtGram(r.batchGram)}'),
      (
        'Densitas campuran',
        r.mixtureDensityGMl == null ? '—' : '${fmtNum(r.mixtureDensityGMl!, digits: 3)} g/mL',
        'perkiraan',
      ),
      (
        'Keseimbangan',
        r.converged ? 'Seimbang' : 'Belum seimbang',
        'skor ${fmtNum(r.ovBalance, digits: 2)} (0 = tepat target)',
      ),
    ];
    return SectionCard(
      child: LayoutBuilder(
      builder: (context, box) {
        final cols = box.maxWidth >= 640 ? 4 : 2;
        final w = (box.maxWidth - (cols - 1) * 20) / cols;
        return Wrap(
          spacing: 20,
          runSpacing: 16,
          children: [
            for (final (label, value, hint) in tiles)
              SizedBox(
                width: w,
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Text(label, style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary)),
                    const SizedBox(height: 4),
                    Text(
                      value,
                      style: TextStyle(
                        fontSize: 24,
                        fontWeight: FontWeight.w600,
                        color: label == 'Keseimbangan' && !r.converged ? AppTheme.warn : AppTheme.textPrimary,
                      ),
                    ),
                    const SizedBox(height: 2),
                    Text(hint, style: const TextStyle(fontSize: 12.5, color: AppTheme.textMuted)),
                  ],
                ),
              ),
          ],
        );
      },
    ),
    );
  }
}

class _Recipe extends StatelessWidget {
  const _Recipe({required this.result});

  final SolveResult result;

  @override
  Widget build(BuildContext context) {
    final rows = [...result.fragrances]..sort((a, b) => b.massGram.compareTo(a.massGram));
    final all = [...rows, ...result.solvents];
    final concentrateG = rows.fold<double>(0, (a, c) => a + c.massGram);
    return SectionCard(
      title: 'Resep',
      subtitle: 'Timbang bahan wangi dulu (konsentrat ${fmtGram(concentrateG)}), lalu tambahkan pelarut',
      padding: const EdgeInsets.fromLTRB(16, 16, 16, 8),
      child: Column(
        children: [
          const Padding(
            padding: EdgeInsets.only(bottom: 6),
            child: Row(
              children: [
                Expanded(child: Text('Bahan', style: TextStyle(fontSize: 13, color: AppTheme.textSecondary))),
                SizedBox(
                  width: 84,
                  child: Text('Gram', textAlign: TextAlign.end, style: TextStyle(fontSize: 13, color: AppTheme.textSecondary)),
                ),
                SizedBox(
                  width: 84,
                  child: Text('ml', textAlign: TextAlign.end, style: TextStyle(fontSize: 13, color: AppTheme.textSecondary)),
                ),
              ],
            ),
          ),
          for (final c in all)
            Container(
              padding: const EdgeInsets.symmetric(vertical: 8),
              decoration: const BoxDecoration(border: Border(top: BorderSide(color: AppTheme.border))),
              child: Row(
                children: [
                  Expanded(
                    child: Wrap(
                      spacing: 8,
                      runSpacing: 4,
                      crossAxisAlignment: WrapCrossAlignment.center,
                      children: [
                        Text(c.name, style: TextStyle(fontWeight: c.isSolvent ? FontWeight.w400 : FontWeight.w600)),
                        if (c.role != null) RoleChip(role: c.role!),
                        if (c.isSolvent)
                          const Text('pelarut', style: TextStyle(fontSize: 13, color: AppTheme.textSecondary)),
                      ],
                    ),
                  ),
                  SizedBox(
                    width: 84,
                    child: Text(
                      fmtGram(c.massGram),
                      textAlign: TextAlign.end,
                      style: const TextStyle(fontFeatures: [FontFeature.tabularFigures()]),
                    ),
                  ),
                  SizedBox(
                    width: 84,
                    child: Text(
                      c.volumeMl != null ? fmtMl(c.volumeMl!) : (c.isSolid ? 'timbang' : '—'),
                      textAlign: TextAlign.end,
                      style: TextStyle(
                        fontFeatures: const [FontFeature.tabularFigures()],
                        color: c.volumeMl == null ? AppTheme.textSecondary : null,
                        fontStyle: c.volumeMl == null ? FontStyle.italic : null,
                      ),
                    ),
                  ),
                ],
              ),
            ),
        ],
      ),
    );
  }
}

/// Odour value per material against its role target, as a share of the
/// strongest one (log scale, because OVs span orders of magnitude).
class _OdourBalance extends StatelessWidget {
  const _OdourBalance({required this.result});

  final SolveResult result;

  @override
  Widget build(BuildContext context) {
    final rows = result.fragrances;
    final weighted = [for (final c in rows) c.odorValue / (c.targetWeight ?? 1)];
    final logs = [for (final v in weighted) math.log(math.max(v, 1e-6))];
    final maxLog = logs.reduce(math.max);
    final minLog = math.min(logs.reduce(math.min), maxLog - 1);
    return SectionCard(
      title: 'Keseimbangan bau saat disemprot',
      subtitle: 'Panjang batang = OV ÷ bobot peran. Sama panjang berarti tepat target.',
      child: Column(
        children: [
          for (var i = 0; i < rows.length; i++)
            Padding(
              padding: const EdgeInsets.symmetric(vertical: 5),
              child: Row(
                children: [
                  SizedBox(
                    width: 140,
                    child: Text(rows[i].name, maxLines: 1, overflow: TextOverflow.ellipsis),
                  ),
                  Expanded(
                    child: ClipRRect(
                      borderRadius: BorderRadius.circular(4),
                      child: LinearProgressIndicator(
                        value: ((logs[i] - minLog) / (maxLog - minLog)).clamp(0.03, 1.0),
                        minHeight: 10,
                        backgroundColor: AppTheme.bgCardHover,
                        color: roleColor(rows[i].role?.api ?? 'heart'),
                      ),
                    ),
                  ),
                  SizedBox(
                    width: 64,
                    child: Text(
                      fmtOv(rows[i].odorValue),
                      textAlign: TextAlign.end,
                      style: TextStyle(
                        fontSize: 13,
                        color: rows[i].odorValue < 1 ? AppTheme.danger : AppTheme.textSecondary,
                      ),
                    ),
                  ),
                ],
              ),
            ),
        ],
      ),
    );
  }
}

/// Which materials lead at each moment of the dry-down.
/// One-tap adjustments: change a target, then recompute.
///
/// * Role buttons move the role weights by one slider step (0.5).
/// * Family buttons scale each material's own target by 1 + 0.25 · share,
///   where share is that family's part of the material's ABC profile, so a
///   material that is 80 % woody moves more than one that is 10 % woody.
class _QuickAdjust extends StatelessWidget {
  const _QuickAdjust({required this.state});

  final _FormulaPageState state;

  static const _step = 0.5, _minRole = 0.5, _maxRole = 4.0;
  static const _minFactor = 0.2, _maxFactor = 5.0;

  @override
  Widget build(BuildContext context) {
    final s = state;
    final r = s._result!;
    final c = ConsultantScope.of(context);
    final materials = [for (final id in s._ids) ?c.materialById[id]];
    final busy = s._computing;

    // Families in the headspace that at least one material can move.
    final families = [
      for (final e in r.headspaceAbc.entries)
        if (materials.any((m) => m.familyShare(e.key) > 0)) e,
    ].take(6).toList();

    void roles(Map<NoteRole, double> delta) => s._adjust(() {
          delta.forEach((role, d) {
            s._weights[role] = (s._weights[role]! + d).clamp(_minRole, _maxRole).toDouble();
          });
        });

    void family(String letter, {required bool more}) => s._adjust(() {
          for (final m in materials) {
            final share = m.familyShare(letter) / 100;
            if (share <= 0) continue;
            final step = 1 + 0.25 * share;
            final f = (s._materialWeights[m.id] ?? 1) * (more ? step : 1 / step);
            s._materialWeights[m.id] = double.parse(f.clamp(_minFactor, _maxFactor).toStringAsFixed(3));
          }
        });

    final top = s._weights[NoteRole.top]!, base = s._weights[NoteRole.base]!;
    final changedMaterials = [
      for (final m in materials)
        if (((s._materialWeights[m.id] ?? 1) - 1).abs() > 1e-9) m,
    ];
    final rolesChanged = NoteRole.values.any((x) => s._weights[x] != _FormulaPageState._defaultWeights[x]);

    return SectionCard(
      title: 'Sesuaikan karakter',
      subtitle: 'Satu ketukan mengubah target bau, lalu komposisi dihitung ulang.',
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          Wrap(
            spacing: 8,
            runSpacing: 8,
            children: [
              OutlinedButton.icon(
                onPressed: busy || top >= _maxRole ? null : () => roles({NoteRole.top: _step}),
                icon: const Icon(Icons.air, size: 18),
                label: const Text('Lebih segar'),
              ),
              OutlinedButton.icon(
                onPressed: busy || base >= _maxRole ? null : () => roles({NoteRole.base: _step}),
                icon: const Icon(Icons.hourglass_bottom, size: 18),
                label: const Text('Lebih tahan lama'),
              ),
              OutlinedButton.icon(
                onPressed: busy || top <= _minRole ? null : () => roles({NoteRole.top: -_step}),
                icon: const Icon(Icons.blur_on, size: 18),
                label: const Text('Pembuka lebih lembut'),
              ),
            ],
          ),
          if (families.isNotEmpty) ...[
            const SizedBox(height: 16),
            Text('Per famili aroma', style: Theme.of(context).textTheme.labelLarge),
            const SizedBox(height: 4),
            for (final e in families)
              Row(
                children: [
                  FamilyBadge(code: e.key, name: null),
                  const SizedBox(width: 10),
                  Expanded(
                    child: Text(
                      '${c.familyByCode[e.key]?.name ?? e.key} ${fmtNum(e.value, digits: 0)} %',
                      overflow: TextOverflow.ellipsis,
                    ),
                  ),
                  IconButton(
                    key: Key('adjust-less-${e.key}'),
                    tooltip: 'Kurangi sisi ${c.familyByCode[e.key]?.name ?? e.key}',
                    onPressed: busy ? null : () => family(e.key, more: false),
                    icon: const Icon(Icons.remove_circle_outline),
                  ),
                  IconButton(
                    key: Key('adjust-more-${e.key}'),
                    tooltip: 'Tambah sisi ${c.familyByCode[e.key]?.name ?? e.key}',
                    onPressed: busy ? null : () => family(e.key, more: true),
                    icon: const Icon(Icons.add_circle_outline),
                  ),
                ],
              ),
          ],
          if (rolesChanged || changedMaterials.isNotEmpty) ...[
            const Divider(height: 24),
            Row(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Expanded(
                  child: Text(
                    [
                      if (rolesChanged)
                        'Bobot peran ${fmtNum(top, digits: 1)} : ${fmtNum(s._weights[NoteRole.heart]!, digits: 1)} : ${fmtNum(base, digits: 1)}',
                      for (final m in changedMaterials) '${m.name} ×${fmtNum(s._materialWeights[m.id]!, digits: 2)}',
                    ].join(', '),
                    style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary, height: 1.4),
                  ),
                ),
                TextButton(
                  onPressed: busy
                      ? null
                      : () => s._adjust(() {
                            s._weights
                              ..clear()
                              ..addAll(_FormulaPageState._defaultWeights);
                            s._materialWeights.clear();
                          }),
                  child: const Text('Reset'),
                ),
              ],
            ),
          ],
        ],
      ),
    );
  }
}

/// Which materials miss their target and what could replace them; also
/// families the brief asks for that are missing, and empty roles.
/// Runs only when the button is pressed (it solves several swaps).
class _Recommendations extends StatelessWidget {
  const _Recommendations({required this.state});

  final _FormulaPageState state;

  static const _statusLabel = {
    'too_weak': 'Terlalu lemah',
    'too_strong': 'Terlalu kuat',
    'off_brief': 'Di luar brief',
  };

  @override
  Widget build(BuildContext context) {
    final s = state;
    final rec = s._rec;
    final brief = s.widget.session?.suggestedFamilies ?? const <String>[];
    return SectionCard(
      title: 'Rekomendasi bahan',
      subtitle: brief.isEmpty
          ? 'Cari bahan yang tidak bisa mencapai targetnya dan calon penggantinya dari katalog.'
          : 'Dicek terhadap target dan famili brief (${brief.join(', ')}).',
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          Align(
            alignment: Alignment.centerLeft,
            child: FilledButton.tonalIcon(
              onPressed: s._recLoading || s._computing ? null : s._recommend,
              icon: s._recLoading
                  ? const SizedBox.square(dimension: 16, child: CircularProgressIndicator(strokeWidth: 2))
                  : const Icon(Icons.lightbulb_outline),
              label: Text(s._recLoading
                  ? 'Mencoba calon pengganti…'
                  : (rec == null ? 'Cari rekomendasi' : 'Cari ulang')),
            ),
          ),
          if (s._recError != null) ...[
            const SizedBox(height: 8),
            Text(s._recError!, style: const TextStyle(color: AppTheme.danger)),
          ],
          if (rec != null) ...[
            const SizedBox(height: 12),
            if (rec.allGood)
              const Text('Semua bahan sudah bisa mencapai targetnya dan sesuai brief.',
                  style: TextStyle(color: AppTheme.brand)),
            for (final a in rec.materials.where((a) => !a.isOk)) ...[
              _AdviceHeader(title: a.name, chip: _statusLabel[a.status] ?? a.status, message: a.message),
              if (a.candidates.isEmpty)
                const Padding(
                  padding: EdgeInsets.only(bottom: 12),
                  child: Text('Belum ada calon yang cocok di katalog.', style: TextStyle(color: AppTheme.textSecondary, fontSize: 13)),
                ),
              for (final c in a.candidates)
                _CandidateRow(
                  candidate: c,
                  current: rec.ovBalance,
                  action: 'Ganti',
                  onPressed: () => s._swap(a.materialId, c),
                ),
              const SizedBox(height: 8),
            ],
            for (final add in rec.additions) ...[
              _AdviceHeader(
                title: add.kind == 'family'
                    ? 'Famili ${add.family}'
                    : 'Peran ${add.role}',
                chip: 'Kurang',
                message: add.message,
              ),
              for (final c in add.candidates)
                _CandidateRow(candidate: c, current: null, action: 'Tambah', onPressed: () => s._add(c)),
              const SizedBox(height: 8),
            ],
          ],
        ],
      ),
    );
  }
}

class _AdviceHeader extends StatelessWidget {
  const _AdviceHeader({required this.title, required this.chip, required this.message});

  final String title;
  final String chip;
  final String message;

  @override
  Widget build(BuildContext context) {
    return Padding(
      padding: const EdgeInsets.only(top: 4, bottom: 6),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Row(
            children: [
              Flexible(child: Text(title, style: const TextStyle(fontWeight: FontWeight.w600, fontSize: 15))),
              const SizedBox(width: 8),
              Container(
                padding: const EdgeInsets.symmetric(horizontal: 8, vertical: 2),
                decoration: BoxDecoration(
                  color: AppTheme.warn.withValues(alpha: 0.15),
                  borderRadius: BorderRadius.circular(AppTheme.radius),
                ),
                child: Text(chip, style: const TextStyle(color: AppTheme.warn, fontSize: 12.5)),
              ),
            ],
          ),
          const SizedBox(height: 2),
          Text(message, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13, height: 1.35)),
        ],
      ),
    );
  }
}

class _CandidateRow extends StatelessWidget {
  const _CandidateRow({required this.candidate, required this.current, required this.action, required this.onPressed});

  final Candidate candidate;

  /// Current balance; null for additions (not checked).
  final double? current;
  final String action;
  final VoidCallback onPressed;

  @override
  Widget build(BuildContext context) {
    final c = candidate;
    final check = c.check;
    return Container(
      margin: const EdgeInsets.only(bottom: 6),
      padding: const EdgeInsets.fromLTRB(12, 8, 8, 8),
      decoration: BoxDecoration(
        color: AppTheme.bgSurface,
        borderRadius: BorderRadius.circular(AppTheme.radius),
        border: Border.all(color: check?.improves == true ? AppTheme.brand : AppTheme.border),
      ),
      child: Row(
        children: [
          Expanded(
            child: Column(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Row(
                  children: [
                    for (final e in (c.abcProfile.entries.toList()..sort((a, b) => b.value.compareTo(a.value))).take(2)) ...[
                      FamilyBadge(code: e.key, name: null),
                      const SizedBox(width: 4),
                    ],
                    const SizedBox(width: 4),
                    Flexible(child: Text(c.label, style: const TextStyle(fontWeight: FontWeight.w600))),
                  ],
                ),
                const SizedBox(height: 2),
                Text(c.reason, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13, height: 1.3)),
                if (check != null) ...[
                  const SizedBox(height: 2),
                  Text(
                    'Setelah ditukar: S ${fmtNum(check.ovBalance)}'
                    '${current == null ? '' : ' (sekarang ${fmtNum(current!)})'}'
                    '${check.converged ? ', konvergen' : ''}'
                    '${check.stuck.isEmpty ? '' : ', mentok: ${check.stuck.join(', ')}'}',
                    style: TextStyle(
                      fontSize: 13,
                      color: check.improves ? AppTheme.brand : AppTheme.textMuted,
                    ),
                  ),
                ],
              ],
            ),
          ),
          const SizedBox(width: 8),
          OutlinedButton(onPressed: onPressed, child: Text(action)),
        ],
      ),
    );
  }
}

/// ABC families in the headspace right after spraying and along the dry-down.
class _HeadspaceAbc extends StatelessWidget {
  const _HeadspaceAbc({required this.result});

  final SolveResult result;

  @override
  Widget build(BuildContext context) {
    final frames = [
      AbcHeadspaceFrame('Saat disemprot', result.headspaceAbc),
      for (final step in result.dryDown)
        if (step.tSeconds > 0 && step.headspaceAbc.isNotEmpty) AbcHeadspaceFrame(step.label, step.headspaceAbc),
    ];
    return AbcHeadspaceCard(
      frames: frames,
      title: 'Profil aroma ABC',
      subtitle: 'Porsi tiap famili di udara di atas parfum (ditimbang dengan odour value, tanpa pelarut). '
          'Pilih waktu untuk melihat perubahan karakter.',
      borderRadius: AppTheme.radius,
      style: const AbcHeadspaceStyle(
        surface: AppTheme.bgCard,
        border: AppTheme.bgCard,
        text: AppTheme.textPrimary,
        muted: AppTheme.textSecondary,
        track: AppTheme.bgCardHover,
        accent: AppTheme.brand,
      ),
    );
  }
}

class _DryDown extends StatelessWidget {
  const _DryDown({required this.result});

  final SolveResult result;

  @override
  Widget build(BuildContext context) {
    final names = {for (final c in result.fragrances) c.name};
    final roleOf = {for (final c in result.fragrances) c.name: c.role};
    return SectionCard(
      title: 'Perkiraan dry-down',
      subtitle: 'Bahan yang paling tercium di kulit/blotter seiring waktu (model penguapan, bukan pengukuran)',
      child: LayoutBuilder(
        builder: (context, box) {
          final horizontal = box.maxWidth >= 620;
          final steps = [
            for (final step in result.dryDown)
              _DryDownStepView(
                step: step,
                fragranceNames: names,
                roleOf: roleOf,
                width: horizontal ? (box.maxWidth - 8 * (result.dryDown.length - 1)) / result.dryDown.length : null,
              ),
          ];
          if (horizontal) {
            return Row(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                for (var i = 0; i < steps.length; i++) ...[if (i > 0) const SizedBox(width: 8), steps[i]],
              ],
            );
          }
          return Column(
            children: [
              for (var i = 0; i < steps.length; i++) ...[if (i > 0) const SizedBox(height: 8), steps[i]],
            ],
          );
        },
      ),
    );
  }
}

class _DryDownStepView extends StatelessWidget {
  const _DryDownStepView({required this.step, required this.fragranceNames, required this.roleOf, this.width});

  final DryDownStep step;
  final Set<String> fragranceNames;
  final Map<String, NoteRole?> roleOf;
  final double? width;

  @override
  Widget build(BuildContext context) {
    final entries = step.odorValues.entries
        .where((e) => fragranceNames.contains(e.key) && e.value >= 1)
        .toList()
      ..sort((a, b) => b.value.compareTo(a.value));
    final top = entries.take(3).toList();
    final total = entries.fold<double>(0, (a, e) => a + e.value);
    final solventLeads = !fragranceNames.contains(step.dominant);
    return Container(
      width: width,
      padding: const EdgeInsets.all(12),
      decoration: BoxDecoration(
        color: AppTheme.bgSurface,
        borderRadius: BorderRadius.circular(AppTheme.radius),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Row(
            children: [
              Text(step.label, style: const TextStyle(fontWeight: FontWeight.w700)),
              const Spacer(),
              Text(
                'sisa ${fmtPct(step.remainingMassPct, digits: 0)}',
                style: const TextStyle(fontSize: 12.5, color: AppTheme.textSecondary),
              ),
            ],
          ),
          const SizedBox(height: 8),
          if (solventLeads)
            Padding(
              padding: const EdgeInsets.only(bottom: 6),
              child: Text(
                '${step.dominant} masih dominan',
                style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary, fontStyle: FontStyle.italic),
              ),
            ),
          if (top.isEmpty)
            const Text('Hampir tidak tercium', style: TextStyle(fontSize: 13, color: AppTheme.textSecondary))
          else
            for (final e in top)
              Padding(
                padding: const EdgeInsets.only(bottom: 6),
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Text(e.key, maxLines: 1, overflow: TextOverflow.ellipsis, style: const TextStyle(fontSize: 13)),
                    const SizedBox(height: 3),
                    ClipRRect(
                      borderRadius: BorderRadius.circular(3),
                      child: LinearProgressIndicator(
                        value: total == 0 ? 0 : e.value / total,
                        minHeight: 6,
                        backgroundColor: AppTheme.bgCardHover,
                        color: roleColor(roleOf[e.key]?.api ?? 'heart'),
                      ),
                    ),
                  ],
                ),
              ),
        ],
      ),
    );
  }
}
