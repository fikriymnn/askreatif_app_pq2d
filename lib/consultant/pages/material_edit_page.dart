import 'package:askreatif_app/abc_profiles.dart' show abcFamily;
import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/group_params.dart' show groupParams;
import 'package:material_ui/material_ui.dart';

import '../api/api_client.dart';
import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../navigation.dart';
import '../theme.dart';
import '../widgets/common.dart';

/// Opens the editor; returns the saved material, or null when nothing was saved.
/// Routes are siblings of the shell, so [pushConsultant] re-applies scope and theme.
Future<Ingredient?> openMaterialEditor(BuildContext context, Ingredient material) =>
    pushConsultant<Ingredient>(context, MaterialEditPage(material: material));

/// Opens an empty form for a new material; returns it once saved.
Future<Ingredient?> openMaterialCreator(BuildContext context) =>
    pushConsultant<Ingredient>(context, const MaterialEditPage());

/// Tolerance between a typed molar mass and the one from its UNIFAC groups
/// (same as the database test of the built-in list).
const double mwTolerance = 0.6;

/// Parses "0,0947", "1.87e-7" or "3,72E-4". Null when empty or not a number.
double? parseNumber(String text) {
  final t = text.trim().replaceAll(' ', '').replaceAll(',', '.');
  if (t.isEmpty) return null;
  return double.tryParse(t);
}

/// Shows a stored value without float noise: 205, 0.0947, 1.87e-7.
String formatEditable(double v) {
  if (v == 0) return '0';
  final a = v.abs();
  var s = (a >= 1e-3 && a < 1e6) ? double.parse(v.toStringAsPrecision(6)).toString() : v.toStringAsExponential(3);
  if (s.contains('e')) {
    final parts = s.split('e');
    var mant = parts[0];
    if (mant.contains('.')) mant = mant.replaceFirst(RegExp(r'\.?0+$'), '');
    s = '${mant}e${parts[1].replaceFirst('+', '')}';
  } else if (s.endsWith('.0')) {
    s = s.substring(0, s.length - 2);
  }
  return s;
}

bool _same(double? a, double? b) {
  if (a == null || b == null) return a == b;
  return (a - b).abs() <= 1e-12 * (a.abs() > b.abs() ? a.abs() : b.abs());
}

bool _sameProfile(Map<String, double> a, Map<String, double> b) {
  double norm(Map<String, double> m) => m.values.fold<double>(0, (x, y) => x + y);
  final ta = norm(a), tb = norm(b);
  if (ta <= 0 || tb <= 0) return ta == tb;
  final keys = {...a.keys, ...b.keys};
  return keys.every((k) => ((a[k] ?? 0) / ta - (b[k] ?? 0) / tb).abs() < 1e-6);
}

/// Edit what the solver and the brief engine use for one material:
/// Psat, odour threshold, density, physical state, ABC family and profile,
/// default role, stock and notes. Every new physical value needs a source.
class MaterialEditPage extends StatefulWidget {
  const MaterialEditPage({super.key, this.material});

  /// Null = a new material.
  final Ingredient? material;

  @override
  State<MaterialEditPage> createState() => _MaterialEditPageState();
}

/// A number plus the citation it comes from.
class _CitedField {
  _CitedField({required this.key, required double? value, required String source})
      : original = value,
        originalSource = source,
        value = TextEditingController(text: value == null ? '' : formatEditable(value)),
        source = TextEditingController(text: source);

  final String key;
  final double? original;
  final String originalSource;
  final TextEditingController value;
  final TextEditingController source;

  double? get parsed => parseNumber(value.text);
  bool get changed => !_same(parsed, original) || (value.text.trim().isEmpty != (original == null));
  bool get sourceChanged => source.text.trim() != originalSource.trim();

  void dispose() {
    value.dispose();
    source.dispose();
  }
}

class _MaterialEditPageState extends State<MaterialEditPage> {
  final _form = GlobalKey<FormState>();
  late final bool _isNew = widget.material == null;
  late final Ingredient m = widget.material ??
      const Ingredient(id: 0, name: '', mw: 0, psatPa: 0, odorThresholdGM3: 0, isSolvent: false, inStock: true, verified: false);

  late final psat = _CitedField(key: 'psat_pa', value: _isNew ? null : m.psatPa, source: m.sources['psat_pa'] ?? '');
  late final threshold = _CitedField(
    key: 'odor_threshold_g_m3',
    value: _isNew ? null : m.odorThresholdGM3,
    source: m.sources['odor_threshold_g_m3'] ?? '',
  );
  // New materials only: name, CAS, solvent flag, UNIFAC groups and molar mass.
  final _name = TextEditingController();
  final _cas = TextEditingController();
  late final mw = _CitedField(key: 'mw', value: null, source: '');
  final Map<String, int> _groups = {};
  bool _isSolvent = false;
  Future<List<UnifacGroup>>? _groupList;
  late final density = _CitedField(key: 'density_g_ml', value: m.densityGMl, source: m.sources['density_g_ml'] ?? '');
  late final _profileSource = TextEditingController(text: m.sources['abc_profile'] ?? '');
  late final _notes = TextEditingController(text: m.notes ?? '');

  late String? _state = m.physicalState;
  late String? _family = m.abcFamily;
  late NoteRole? _role = m.noteRole;
  late bool _inStock = m.inStock;
  late bool _verified = m.verified;
  late final Map<String, double> _profile = {...m.abcProfile};
  bool _profileSourceTouched = false;
  bool _saving = false;
  bool _submitted = false;

  List<_CitedField> get _cited => [psat, threshold, density];

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    if (_isNew) _groupList ??= ConsultantScope.read(context).api.unifacGroups();
  }

  @override
  void dispose() {
    for (final f in _cited) {
      f.dispose();
    }
    mw.dispose();
    _name.dispose();
    _cas.dispose();
    _profileSource.dispose();
    _notes.dispose();
    super.dispose();
  }

  bool get _profileChanged => !_sameProfile(_profile, m.abcProfile);

  /// Only what changed, in the shape PATCH /materials/{id} expects.
  Map<String, dynamic> _changes() {
    final out = <String, dynamic>{};
    final sources = <String, String>{};
    for (final f in _cited) {
      if (f.changed) out[f.key] = f.parsed;
      if (f.changed || f.sourceChanged) sources[f.key] = f.source.text.trim();
    }
    if (_state != m.physicalState) out['physical_state'] = _state;
    if (_family != m.abcFamily) out['abc_family'] = _family;
    if (_role != m.noteRole) out['note_role'] = _role?.api;
    if (_inStock != m.inStock) out['in_stock'] = _inStock;
    if (_verified != m.verified) out['verified'] = _verified;
    final notes = _notes.text.trim();
    if (notes != (m.notes ?? '').trim()) out['notes'] = notes.isEmpty ? null : notes;
    if (_profileChanged) {
      out['abc_profile'] = {
        for (final e in _profile.entries)
          if (e.value > 0) e.key: e.value,
      };
    }
    if (_profileChanged || _profileSource.text.trim() != (m.sources['abc_profile'] ?? '').trim()) {
      sources['abc_profile'] = _profileSource.text.trim();
    }
    if (sources.isNotEmpty) out['sources'] = sources;
    return out;
  }

  bool get _dirty => _isNew
      ? _name.text.trim().isNotEmpty ||
          _groups.isNotEmpty ||
          [..._cited, mw].any((f) => f.value.text.trim().isNotEmpty) ||
          _profile.isNotEmpty
      : _changes().isNotEmpty;

  /// Body for POST /materials.
  Map<String, dynamic> _createBody() {
    final sources = <String, String>{
      for (final f in [mw, ..._cited])
        if (f.parsed != null && f.source.text.trim().isNotEmpty) f.key: f.source.text.trim(),
      if (_profile.isNotEmpty && _profileSource.text.trim().isNotEmpty) 'abc_profile': _profileSource.text.trim(),
    };
    final cas = _cas.text.trim(), notes = _notes.text.trim();
    return {
      'name': _name.text.trim(),
      if (cas.isNotEmpty) 'cas': cas,
      'mw': mw.parsed,
      'psat_pa': psat.parsed,
      'odor_threshold_g_m3': threshold.parsed,
      if (density.parsed != null) 'density_g_ml': density.parsed,
      if (_state != null) 'physical_state': _state,
      'unifac_groups': {..._groups},
      if (_family != null) 'abc_family': _family,
      if (_profile.values.any((v) => v > 0))
        'abc_profile': {
          for (final e in _profile.entries)
            if (e.value > 0) e.key: e.value,
        },
      if (_role != null) 'note_role': _role!.api,
      'is_solvent': _isSolvent,
      'in_stock': _inStock,
      'verified': _verified,
      if (notes.isNotEmpty) 'notes': notes,
      'sources': sources,
    };
  }

  Future<void> _saveNew() async {
    setState(() => _submitted = true);
    final formOk = _form.currentState!.validate();
    if (_groups.isEmpty) {
      showError(context, 'Tambahkan minimal satu gugus UNIFAC.');
      return;
    }
    if (!formOk) return;
    if (!_isSolvent && _profile.values.every((v) => v <= 0)) {
      showError(context, 'Profil ABC butuh minimal satu famili.');
      return;
    }
    setState(() => _saving = true);
    try {
      final created = await ConsultantScope.read(context).createMaterial(_createBody());
      if (!mounted) return;
      Navigator.of(context).pop(created);
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    } finally {
      if (mounted) setState(() => _saving = false);
    }
  }

  void _onValueEdited(_CitedField f) {
    // A new value needs its own citation: clear the old one the first time.
    if (f.changed && !f.sourceChanged && f.source.text.isNotEmpty) f.source.clear();
    if (!f.changed && f.source.text.isEmpty) f.source.text = f.originalSource;
    setState(() {});
  }

  void _onProfileEdited() {
    if (!_profileSourceTouched) {
      final c = ConsultantScope.read(context);
      final who = c.consultantName.isEmpty ? 'konsultan ASKREATIF' : c.consultantName;
      final what = _isNew ? 'Penilaian awal' : 'Penilaian ulang';
      _profileSource.text = _profileChanged ? '$what oleh $who, ${fmtDate(DateTime.now())}' : (m.sources['abc_profile'] ?? '');
    }
    setState(() {});
  }

  Future<void> _save() async {
    if (_isNew) return _saveNew();
    setState(() => _submitted = true);
    if (!_form.currentState!.validate()) return;
    if (_profile.values.every((v) => v <= 0)) {
      showError(context, 'Profil ABC butuh minimal satu famili.');
      return;
    }
    final changes = _changes();
    if (changes.isEmpty) {
      Navigator.of(context).pop();
      return;
    }
    setState(() => _saving = true);
    try {
      final updated = await ConsultantScope.read(context).updateMaterial(m.id, changes);
      if (!mounted) return;
      Navigator.of(context).pop(updated);
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    } finally {
      if (mounted) setState(() => _saving = false);
    }
  }

  Future<bool> _confirmDiscard() async {
    final discard = await showDialog<bool>(
      context: context,
      builder: (context) => AlertDialog(
        title: const Text('Buang perubahan?'),
        content: const Text('Perubahan pada data bahan ini belum disimpan.'),
        actions: [
          TextButton(onPressed: () => Navigator.of(context).pop(false), child: const Text('Lanjut edit')),
          FilledButton(onPressed: () => Navigator.of(context).pop(true), child: const Text('Buang')),
        ],
      ),
    );
    return discard ?? false;
  }

  @override
  Widget build(BuildContext context) {
    final c = ConsultantScope.of(context);
    final role = NoteRole.fromPsat(psat.parsed ?? m.psatPa);
    return PopScope(
      canPop: !_dirty || _saving,
      onPopInvokedWithResult: (didPop, _) async {
        if (didPop) return;
        if (await _confirmDiscard() && context.mounted) Navigator.of(context).pop();
      },
      child: Scaffold(
        appBar: AppBar(
          backgroundColor: AppTheme.bg,
          surfaceTintColor: Colors.transparent,
          title: Text(_isNew ? 'Bahan baru' : 'Edit · ${m.name}'),
          actions: [
            TextButton(
              onPressed: _saving ? null : _save,
              child: const Text('Simpan'),
            ),
            const SizedBox(width: 8),
          ],
        ),
        body: Form(
          key: _form,
          autovalidateMode: _submitted ? AutovalidateMode.onUserInteraction : AutovalidateMode.disabled,
          child: PageFrame(
            maxWidth: 760,
            // Not a lazy ListView: a field scrolled out of view would be
            // disposed and Form.validate() would skip it.
            child: SingleChildScrollView(
              padding: const EdgeInsets.symmetric(vertical: 12),
              child: Column(
              crossAxisAlignment: CrossAxisAlignment.stretch,
              children: [
                if (_isNew) ...[
                  _IdentitySection(
                    name: _name,
                    cas: _cas,
                    isSolvent: _isSolvent,
                    existingNames: {for (final x in c.materials) x.name.toLowerCase()},
                    onSolvent: (v) => setState(() => _isSolvent = v),
                    onChanged: () => setState(() {}),
                  ),
                  const SizedBox(height: 12),
                  _StructureSection(
                    groups: _groups,
                    groupList: _groupList,
                    mw: mw,
                    onChanged: () => setState(() {}),
                    onMwEdited: () => _onValueEdited(mw),
                  ),
                  const SizedBox(height: 12),
                ],
                SectionCard(
                  title: 'Data fisik',
                  subtitle: 'Dipakai solver untuk γ, odour value dan resep. Nilai baru wajib diberi sumber.',
                  child: Column(
                    crossAxisAlignment: CrossAxisAlignment.stretch,
                    children: [
                      _CitedInput(
                        field: psat,
                        label: 'Tekanan uap, Psat (Pa, 25 °C)',
                        helper: 'Peran otomatis: ${role.label}',
                        onChanged: () => _onValueEdited(psat),
                      ),
                      const SizedBox(height: 16),
                      _CitedInput(
                        field: threshold,
                        label: 'Ambang bau di udara (g/m³)',
                        helper: 'Contoh: 2,45e-3 atau 0,00245',
                        onChanged: () => _onValueEdited(threshold),
                      ),
                      const SizedBox(height: 16),
                      _CitedInput(
                        field: density,
                        label: 'Densitas cair (g/mL, 25 °C)',
                        helper: _state == 'solid' ? 'Bahan padat ditimbang; densitas boleh kosong' : null,
                        optional: true,
                        onChanged: () => _onValueEdited(density),
                      ),
                      const SizedBox(height: 16),
                      Text('Wujud pada 25 °C', style: Theme.of(context).textTheme.labelLarge),
                      const SizedBox(height: 8),
                      SegmentedButton<String?>(
                        segments: const [
                          ButtonSegment(value: 'liquid', label: Text('Cair'), icon: Icon(Icons.water_drop_outlined)),
                          ButtonSegment(value: 'solid', label: Text('Padat'), icon: Icon(Icons.grain)),
                        ],
                        selected: _state == null ? const <String?>{} : {_state},
                        emptySelectionAllowed: true,
                        onSelectionChanged: (s) => setState(() => _state = s.isEmpty ? null : s.first),
                      ),
                      if (!_isNew) ...[
                        const SizedBox(height: 16),
                        _ReadOnly(
                          label: 'Massa molar · gugus UNIFAC',
                          value: '${fmtNum(m.mw)} g/mol',
                          note: 'Hanya bisa diubah lewat API, karena massa molar harus cocok dengan gugusnya.',
                        ),
                      ],
                    ],
                  ),
                ),
                const SizedBox(height: 12),
                SectionCard(
                  title: 'Aroma',
                  subtitle: 'Famili utama, peran default dan porsi tiap famili ABC dalam bau bahan ini.',
                  child: Column(
                    crossAxisAlignment: CrossAxisAlignment.stretch,
                    children: [
                      DropdownButtonFormField<String?>(
                        key: const Key('edit-family'),
                        initialValue: c.familyByCode.containsKey(_family) ? _family : null,
                        isExpanded: true,
                        decoration: const InputDecoration(labelText: 'Famili utama', border: OutlineInputBorder()),
                        items: [
                          const DropdownMenuItem<String?>(value: null, child: Text('— belum ada —')),
                          for (final f in c.families)
                            DropdownMenuItem<String?>(value: f.code, child: Text('${f.code} · ${f.name}')),
                        ],
                        onChanged: (v) => setState(() => _family = v),
                      ),
                      const SizedBox(height: 16),
                      Text('Peran default', style: Theme.of(context).textTheme.labelLarge),
                      const SizedBox(height: 8),
                      SegmentedButton<NoteRole?>(
                        segments: [
                          ButtonSegment(value: null, label: Text('Auto (${role.label})')),
                          for (final r in NoteRole.values) ButtonSegment(value: r, label: Text(r.label)),
                        ],
                        selected: {_role},
                        showSelectedIcon: false,
                        onSelectionChanged: (s) => setState(() => _role = s.first),
                      ),
                      const SizedBox(height: 20),
                      _ProfileEditor(
                        profile: _profile,
                        onChanged: _onProfileEdited,
                      ),
                      const SizedBox(height: 12),
                      TextFormField(
                        key: const Key('edit-src-abc_profile'),
                        controller: _profileSource,
                        onChanged: (_) => setState(() => _profileSourceTouched = true),
                        minLines: 1,
                        maxLines: 3,
                        decoration: const InputDecoration(
                          labelText: 'Sumber profil',
                          border: OutlineInputBorder(),
                          isDense: true,
                        ),
                        validator: (v) =>
                            _profileChanged && (v ?? '').trim().isEmpty ? 'Tulis dasar penilaian profil ini' : null,
                      ),
                    ],
                  ),
                ),
                const SizedBox(height: 12),
                SectionCard(
                  title: 'Status',
                  child: Column(
                    children: [
                      SwitchListTile(
                        contentPadding: EdgeInsets.zero,
                        title: const Text('Stok tersedia'),
                        value: _inStock,
                        onChanged: (v) => setState(() => _inStock = v),
                      ),
                      SwitchListTile(
                        contentPadding: EdgeInsets.zero,
                        title: const Text('Terverifikasi'),
                        subtitle: const Text('Psat dan ambang bau sudah dicek ke referensi yang dikutip'),
                        value: _verified,
                        onChanged: (v) => setState(() => _verified = v),
                      ),
                      const SizedBox(height: 8),
                      TextField(
                        controller: _notes,
                        onChanged: (_) => setState(() {}),
                        minLines: 2,
                        maxLines: 5,
                        decoration: const InputDecoration(labelText: 'Catatan', border: OutlineInputBorder()),
                      ),
                    ],
                  ),
                ),
                const SizedBox(height: 16),
                FilledButton.icon(
                  onPressed: _saving || (!_isNew && !_dirty) ? null : _save,
                  icon: _saving
                      ? const SizedBox.square(dimension: 18, child: CircularProgressIndicator(strokeWidth: 2))
                      : const Icon(Icons.save_outlined),
                  label: Text(_isNew ? 'Tambahkan bahan' : (_dirty ? 'Simpan perubahan' : 'Belum ada perubahan')),
                  style: FilledButton.styleFrom(minimumSize: const Size.fromHeight(52)),
                ),
                const SizedBox(height: 24),
              ],
            ),
            ),
          ),
        ),
      ),
    );
  }
}

class _CitedInput extends StatelessWidget {
  const _CitedInput({
    required this.field,
    required this.label,
    required this.onChanged,
    this.helper,
    this.optional = false,
  });

  final _CitedField field;
  final String label;
  final String? helper;
  final bool optional;
  final VoidCallback onChanged;

  @override
  Widget build(BuildContext context) {
    final changed = field.changed;
    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        TextFormField(
          key: Key('edit-${field.key}'),
          controller: field.value,
          onChanged: (_) => onChanged(),
          keyboardType: const TextInputType.numberWithOptions(decimal: true, signed: true),
          decoration: InputDecoration(
            labelText: label,
            helperText: helper,
            border: const OutlineInputBorder(),
            suffixIcon: changed
                ? Tooltip(
                    message: field.original == null ? 'Sebelumnya kosong' : 'Sebelumnya ${formatEditable(field.original!)}',
                    child: const Icon(Icons.edit_note, color: AppTheme.green200),
                  )
                : null,
          ),
          validator: (v) {
            final t = (v ?? '').trim();
            if (t.isEmpty) return optional ? null : 'Wajib diisi';
            final x = parseNumber(t);
            if (x == null) return 'Bukan angka';
            if (x <= 0) return 'Harus lebih dari 0';
            return null;
          },
        ),
        const SizedBox(height: 8),
        TextFormField(
          key: Key('edit-src-${field.key}'),
          controller: field.source,
          minLines: 1,
          maxLines: 3,
          style: const TextStyle(fontSize: 13),
          decoration: InputDecoration(
            labelText: changed ? 'Sumber nilai baru (wajib)' : 'Sumber',
            hintText: changed ? 'Mis. sertifikat pemasok, URL, buku, uji lab' : null,
            border: const OutlineInputBorder(),
            isDense: true,
          ),
          validator: (v) => changed && field.value.text.trim().isNotEmpty && (v ?? '').trim().isEmpty
              ? 'Nilai baru harus diberi sumber'
              : null,
        ),
      ],
    );
  }
}

class _ReadOnly extends StatelessWidget {
  const _ReadOnly({required this.label, required this.value, this.note});

  final String label;
  final String value;
  final String? note;

  @override
  Widget build(BuildContext context) {
    return Column(
      crossAxisAlignment: CrossAxisAlignment.start,
      children: [
        Text(label, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 12)),
        const SizedBox(height: 2),
        Text(value, style: const TextStyle(fontWeight: FontWeight.w600)),
        if (note != null) Text(note!, style: const TextStyle(color: AppTheme.textMuted, fontSize: 11, height: 1.3)),
      ],
    );
  }
}

/// Sliders per ABC family (0–100 in steps of 5) with a live preview of the
/// shares after normalising to 100 %.
class _ProfileEditor extends StatelessWidget {
  const _ProfileEditor({required this.profile, required this.onChanged});

  final Map<String, double> profile;
  final VoidCallback onChanged;

  @override
  Widget build(BuildContext context) {
    final c = ConsultantScope.of(context);
    final total = profile.values.fold<double>(0, (a, b) => a + b);
    final entries = profile.entries.toList()..sort((a, b) => b.value.compareTo(a.value));
    final letters = [
      for (final f in c.families) f.code,
    ];
    final missing = letters.where((l) => !profile.containsKey(l)).toList();

    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        Row(
          children: [
            Expanded(child: Text('Profil aroma ABC', style: Theme.of(context).textTheme.labelLarge)),
            PopupMenuButton<String>(
              key: const Key('edit-add-family'),
              tooltip: 'Tambah famili',
              enabled: missing.isNotEmpty,
              onSelected: (l) {
                profile[l] = 10;
                onChanged();
              },
              itemBuilder: (_) => [
                for (final l in missing)
                  PopupMenuItem(value: l, child: Text('$l · ${c.familyByCode[l]?.name ?? abcFamily(l).name}')),
              ],
              child: const Padding(
                padding: EdgeInsets.symmetric(horizontal: 8, vertical: 6),
                child: Row(
                  mainAxisSize: MainAxisSize.min,
                  children: [
                    Icon(Icons.add, size: 18, color: AppTheme.green200),
                    SizedBox(width: 4),
                    Text('Tambah famili', style: TextStyle(color: AppTheme.green200)),
                  ],
                ),
              ),
            ),
          ],
        ),
        const SizedBox(height: 8),
        // Preview after normalisation
        if (total > 0)
          ClipRRect(
            borderRadius: BorderRadius.circular(5),
            child: SizedBox(
              height: 14,
              child: Row(
                children: [
                  for (final e in entries)
                    if (e.value > 0)
                      Expanded(
                        flex: (e.value * 10).round().clamp(1, 100000),
                        child: Container(color: familyColor(e.key)),
                      ),
                ],
              ),
            ),
          ),
        const SizedBox(height: 4),
        Text(
          total <= 0
              ? 'Belum ada porsi. Tambah minimal satu famili.'
              : (total - 100).abs() < 0.5
                  ? 'Total 100 %'
                  : 'Total ${total.round()} → disimpan setelah dinormalisasi ke 100 %',
          style: TextStyle(color: total <= 0 ? const Color(0xFFE57373) : AppTheme.textMuted, fontSize: 11),
        ),
        const SizedBox(height: 8),
        for (final e in entries)
          _ProfileRow(
            letter: e.key,
            name: c.familyByCode[e.key]?.name ?? abcFamily(e.key).name,
            value: e.value,
            share: total > 0 ? e.value * 100 / total : 0,
            onChanged: (v) {
              profile[e.key] = v;
              onChanged();
            },
            onRemove: () {
              profile.remove(e.key);
              onChanged();
            },
          ),
      ],
    );
  }
}

class _ProfileRow extends StatelessWidget {
  const _ProfileRow({
    required this.letter,
    required this.name,
    required this.value,
    required this.share,
    required this.onChanged,
    required this.onRemove,
  });

  final String letter;
  final String name;
  final double value;
  final double share;
  final ValueChanged<double> onChanged;
  final VoidCallback onRemove;

  @override
  Widget build(BuildContext context) {
    final narrow = MediaQuery.sizeOf(context).width < 480;
    return Row(
      key: Key('profile-row-$letter'),
      children: [
        FamilyBadge(code: letter, name: null),
        const SizedBox(width: 8),
        SizedBox(
          width: narrow ? 64 : 110,
          child: Text(name, maxLines: 1, overflow: TextOverflow.ellipsis),
        ),
        Expanded(
          child: Slider(
            value: value.clamp(0, 100).toDouble(),
            min: 0,
            max: 100,
            divisions: 20,
            label: value.round().toString(),
            activeColor: familyColor(letter),
            onChanged: onChanged,
          ),
        ),
        SizedBox(
          width: 48,
          child: Text(
            '${share.round()} %',
            textAlign: TextAlign.right,
            style: const TextStyle(fontWeight: FontWeight.w600),
          ),
        ),
        IconButton(
          tooltip: 'Hapus $letter',
          visualDensity: VisualDensity.compact,
          onPressed: onRemove,
          icon: const Icon(Icons.close, size: 18),
        ),
      ],
    );
  }
}
/// Name, CAS and whether the material is a solvent (new materials only).
class _IdentitySection extends StatelessWidget {
  const _IdentitySection({
    required this.name,
    required this.cas,
    required this.isSolvent,
    required this.existingNames,
    required this.onSolvent,
    required this.onChanged,
  });

  final TextEditingController name;
  final TextEditingController cas;
  final bool isSolvent;
  final Set<String> existingNames;
  final ValueChanged<bool> onSolvent;
  final VoidCallback onChanged;

  @override
  Widget build(BuildContext context) {
    return SectionCard(
      title: 'Identitas',
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          TextFormField(
            key: const Key('new-name'),
            controller: name,
            onChanged: (_) => onChanged(),
            textCapitalization: TextCapitalization.words,
            decoration: const InputDecoration(labelText: 'Nama bahan', border: OutlineInputBorder()),
            validator: (v) {
              final t = (v ?? '').trim();
              if (t.isEmpty) return 'Wajib diisi';
              if (existingNames.contains(t.toLowerCase())) return 'Nama sudah ada di katalog';
              return null;
            },
          ),
          const SizedBox(height: 12),
          TextFormField(
            key: const Key('new-cas'),
            controller: cas,
            onChanged: (_) => onChanged(),
            decoration: const InputDecoration(
              labelText: 'Nomor CAS (opsional)',
              hintText: 'Mis. 78-70-6',
              border: OutlineInputBorder(),
            ),
            validator: (v) {
              final t = (v ?? '').trim();
              if (t.isEmpty) return null;
              return RegExp(r'^\d{2,7}-\d{2}-\d$').hasMatch(t) ? null : 'Format CAS: 2–7 angka, 2 angka, 1 angka';
            },
          ),
          SwitchListTile(
            contentPadding: EdgeInsets.zero,
            title: const Text('Pelarut'),
            subtitle: const Text('Etanol, DPG, air dan sejenisnya; tidak ikut dipilih sebagai bahan wangi'),
            value: isSolvent,
            onChanged: onSolvent,
          ),
        ],
      ),
    );
  }
}

/// UNIFAC groups with counts, and the molar mass checked against them.
class _StructureSection extends StatelessWidget {
  const _StructureSection({
    required this.groups,
    required this.groupList,
    required this.mw,
    required this.onChanged,
    required this.onMwEdited,
  });

  final Map<String, int> groups;
  final Future<List<UnifacGroup>>? groupList;
  final _CitedField mw;
  final VoidCallback onChanged;
  final VoidCallback onMwEdited;

  @override
  Widget build(BuildContext context) {
    return SectionCard(
      title: 'Struktur (gugus UNIFAC)',
      subtitle: 'Uraikan molekul menjadi gugus UNIFAC original. Massa molar dicek terhadap gugusnya.',
      child: FutureBuilder<List<UnifacGroup>>(
        future: groupList,
        builder: (context, snap) {
          if (snap.hasError) {
            return Text('Daftar gugus tidak bisa dimuat: ${snap.error}', style: const TextStyle(color: Color(0xFFE57373)));
          }
          if (!snap.hasData) return const LinearProgressIndicator();
          final byName = {for (final g in snap.data!) g.name: g};
          double? fromGroups;
          if (groups.isNotEmpty && groups.keys.every((g) => byName[g]?.mw != null)) {
            fromGroups = groups.entries.fold<double>(0, (a, e) => a + e.value * byName[e.key]!.mw!);
          }
          final unsupported = groups.keys.where((g) => !groupParams.containsKey(g)).toList();
          return Column(
            crossAxisAlignment: CrossAxisAlignment.stretch,
            children: [
              if (groups.isEmpty)
                const Padding(
                  padding: EdgeInsets.only(bottom: 8),
                  child: Text('Belum ada gugus.', style: TextStyle(color: AppTheme.textSecondary)),
                ),
              for (final e in groups.entries)
                Row(
                  key: Key('group-row-${e.key}'),
                  children: [
                    Expanded(
                      child: Text.rich(
                        TextSpan(children: [
                          TextSpan(text: e.key, style: const TextStyle(fontWeight: FontWeight.w600)),
                          TextSpan(
                            text: '  ${byName[e.key]?.mainGroup ?? ''}',
                            style: const TextStyle(color: AppTheme.textSecondary, fontSize: 12),
                          ),
                        ]),
                      ),
                    ),
                    IconButton(
                      tooltip: 'Kurangi ${e.key}',
                      onPressed: () {
                        if (e.value <= 1) {
                          groups.remove(e.key);
                        } else {
                          groups[e.key] = e.value - 1;
                        }
                        onChanged();
                      },
                      icon: const Icon(Icons.remove_circle_outline),
                    ),
                    SizedBox(
                      width: 28,
                      child: Text('${e.value}', textAlign: TextAlign.center, style: const TextStyle(fontWeight: FontWeight.w600)),
                    ),
                    IconButton(
                      key: Key('group-plus-${e.key}'),
                      tooltip: 'Tambah ${e.key}',
                      onPressed: () {
                        groups[e.key] = e.value + 1;
                        onChanged();
                      },
                      icon: const Icon(Icons.add_circle_outline),
                    ),
                  ],
                ),
              Align(
                alignment: Alignment.centerLeft,
                child: TextButton.icon(
                  key: const Key('group-add'),
                  onPressed: () async {
                    final g = await showDialog<String>(
                      context: context,
                      builder: (_) => _GroupPickerDialog(groups: snap.data!, taken: groups.keys.toSet()),
                    );
                    if (g != null) {
                      groups[g] = 1;
                      onChanged();
                    }
                  },
                  icon: const Icon(Icons.add),
                  label: const Text('Tambah gugus'),
                ),
              ),
              if (unsupported.isNotEmpty)
                Padding(
                  padding: const EdgeInsets.only(bottom: 8),
                  child: Text(
                    'Gugus ${unsupported.join(', ')} belum didukung kalkulator offline; bahan ini hanya dipakai di mode konsultan.',
                    style: const TextStyle(color: Color(0xFFFFB74D), fontSize: 12, height: 1.35),
                  ),
                ),
              const SizedBox(height: 8),
              TextFormField(
                key: const Key('edit-mw'),
                controller: mw.value,
                onChanged: (_) => onMwEdited(),
                keyboardType: const TextInputType.numberWithOptions(decimal: true),
                decoration: InputDecoration(
                  labelText: 'Massa molar (g/mol)',
                  helperText: fromGroups == null ? null : 'Dari gugus: ${fmtNum(fromGroups)} g/mol',
                  border: const OutlineInputBorder(),
                  suffixIcon: fromGroups == null
                      ? null
                      : TextButton(
                          key: const Key('mw-from-groups'),
                          onPressed: () {
                            mw.value.text = formatEditable(double.parse(fromGroups!.toStringAsFixed(3)));
                            if (mw.source.text.trim().isEmpty) mw.source.text = 'Dihitung dari gugus UNIFAC';
                            onMwEdited();
                          },
                          child: const Text('Pakai'),
                        ),
                ),
                validator: (v) {
                  final x = parseNumber(v ?? '');
                  if (x == null) return (v ?? '').trim().isEmpty ? 'Wajib diisi' : 'Bukan angka';
                  if (x <= 0) return 'Harus lebih dari 0';
                  if (fromGroups != null && (x - fromGroups).abs() > mwTolerance) {
                    return 'Tidak cocok dengan gugusnya (${fmtNum(fromGroups)} g/mol); periksa gugus atau massa molar';
                  }
                  return null;
                },
              ),
              const SizedBox(height: 8),
              TextFormField(
                key: const Key('edit-src-mw'),
                controller: mw.source,
                style: const TextStyle(fontSize: 13),
                decoration: const InputDecoration(labelText: 'Sumber massa molar', border: OutlineInputBorder(), isDense: true),
                validator: (v) => mw.value.text.trim().isNotEmpty && (v ?? '').trim().isEmpty ? 'Nilai baru harus diberi sumber' : null,
              ),
            ],
          );
        },
      ),
    );
  }
}

/// Searchable list of UNIFAC subgroups; returns the name picked.
class _GroupPickerDialog extends StatefulWidget {
  const _GroupPickerDialog({required this.groups, required this.taken});

  final List<UnifacGroup> groups;
  final Set<String> taken;

  @override
  State<_GroupPickerDialog> createState() => _GroupPickerDialogState();
}

class _GroupPickerDialogState extends State<_GroupPickerDialog> {
  var _q = '';

  @override
  Widget build(BuildContext context) {
    final q = _q.trim().toLowerCase();
    final list = widget.groups
        .where((g) => !widget.taken.contains(g.name))
        .where((g) => q.isEmpty || g.name.toLowerCase().contains(q) || g.mainGroup.toLowerCase().contains(q))
        .toList()
      // Groups the offline calculator supports first: they cover common perfume molecules.
      ..sort((a, b) => (groupParams.containsKey(a.name) ? 0 : 1).compareTo(groupParams.containsKey(b.name) ? 0 : 1));
    return AlertDialog(
      title: const Text('Tambah gugus'),
      contentPadding: const EdgeInsets.fromLTRB(16, 12, 16, 0),
      content: SizedBox(
        width: 420,
        height: 440,
        child: Column(
          children: [
            TextField(
              key: const Key('group-search'),
              autofocus: true,
              onChanged: (v) => setState(() => _q = v),
              decoration: const InputDecoration(
                prefixIcon: Icon(Icons.search),
                hintText: 'Cari gugus, mis. CH2COO atau ester',
                border: OutlineInputBorder(),
                isDense: true,
              ),
            ),
            const SizedBox(height: 8),
            Expanded(
              child: ListView.builder(
                itemCount: list.length,
                itemBuilder: (_, i) {
                  final g = list[i];
                  final offline = groupParams.containsKey(g.name);
                  return ListTile(
                    dense: true,
                    title: Text(g.name),
                    subtitle: Text(
                      '${g.mainGroup} · R ${fmtNum(g.r, digits: 3)} · Q ${fmtNum(g.q, digits: 3)}'
                      '${g.mw == null ? '' : ' · ${fmtNum(g.mw!)} g/mol'}'
                      '${offline ? '' : ' · hanya mode konsultan'}',
                    ),
                    onTap: () => Navigator.of(context).pop(g.name),
                  );
                },
              ),
            ),
          ],
        ),
      ),
      actions: [TextButton(onPressed: () => Navigator.of(context).pop(), child: const Text('Batal'))],
    );
  }
}
