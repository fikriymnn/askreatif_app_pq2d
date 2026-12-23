import 'dart:async';

import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/api_client.dart';
import '../api/models.dart';
import '../consultant_scope.dart';
import '../navigation.dart';
import '../theme.dart';
import '../widgets/common.dart';
import 'smelling_page.dart';

/// Step 1 of a consultation: who the customer is, what they asked for in
/// their own words, and which ABC families to start smelling from.
class NewSessionPage extends StatefulWidget {
  const NewSessionPage({super.key});

  @override
  State<NewSessionPage> createState() => _NewSessionPageState();
}

class _NewSessionPageState extends State<NewSessionPage> {
  final _formKey = GlobalKey<FormState>();
  final _brief = TextEditingController();
  final _name = TextEditingController();
  final _phone = TextEditingController();
  final _search = TextEditingController();

  bool _newCustomer = true;
  Customer? _existing;
  List<Customer> _matches = const [];
  bool _searching = false;
  final Set<String> _families = {};
  bool _saving = false;

  // Phase 4: families suggested from the brief. They are applied only until
  // the consultant picks families by hand.
  BriefSuggestions? _suggestions;
  bool _familiesTouched = false;
  bool _suggesting = false;
  Timer? _debounce;
  int _suggestSeq = 0;

  static const _autoPickConfidence = 0.5;
  static const _autoPickMax = 4;

  void _onBriefChanged(String text) {
    _debounce?.cancel();
    if (text.trim().length < 3) {
      setState(() => _suggestions = null);
      if (!_familiesTouched) setState(_families.clear);
      return;
    }
    _debounce = Timer(const Duration(milliseconds: 450), () => _fetchSuggestions(text.trim()));
  }

  Future<void> _fetchSuggestions(String brief) async {
    final seq = ++_suggestSeq;
    setState(() => _suggesting = true);
    try {
      final s = await ConsultantScope.read(context).api.suggestFamilies(brief);
      if (!mounted || seq != _suggestSeq) return;
      setState(() {
        _suggestions = s;
        if (!_familiesTouched) _applySuggestions();
      });
    } on ApiException {
      // Suggestions are a convenience; the consultant can still pick by hand.
    } finally {
      if (mounted && seq == _suggestSeq) setState(() => _suggesting = false);
    }
  }

  void _applySuggestions() {
    _families
      ..clear()
      ..addAll(_suggestions?.families
              .where((f) => f.confidence >= _autoPickConfidence)
              .take(_autoPickMax)
              .map((f) => f.code) ??
          const <String>[]);
  }

  @override
  void dispose() {
    _debounce?.cancel();
    _brief.dispose();
    _name.dispose();
    _phone.dispose();
    _search.dispose();
    super.dispose();
  }

  Future<void> _findCustomers(String q) async {
    if (q.trim().length < 2) {
      setState(() => _matches = const []);
      return;
    }
    setState(() => _searching = true);
    try {
      final list = await ConsultantScope.read(context).api.customers(q: q.trim());
      if (mounted && _search.text.trim() == q.trim()) setState(() => _matches = list);
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    } finally {
      if (mounted) setState(() => _searching = false);
    }
  }

  Future<void> _submit() async {
    if (!_formKey.currentState!.validate()) return;
    if (!_newCustomer && _existing == null) {
      showInfo(context, 'Pilih pelanggan dulu, atau buat pelanggan baru.');
      return;
    }
    final c = ConsultantScope.read(context);
    setState(() => _saving = true);
    try {
      final customer = _newCustomer
          ? await c.api.createCustomer(name: _name.text.trim(), phone: _phone.text.trim())
          : _existing!;
      final session = await c.api.createConsultation(
        customerId: customer.id,
        brief: _brief.text.trim(),
        suggestedFamilies: [..._families]..sort(),
        consultant: c.consultantName,
      );
      if (!mounted) return;
      // Replace this form with the smelling step; back returns to the list.
      await replaceConsultant<void>(context, SmellingPage(session: session));
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    } finally {
      if (mounted) setState(() => _saving = false);
    }
  }

  @override
  Widget build(BuildContext context) {
    final c = ConsultantScope.of(context);
    final used = {for (final m in c.fragranceMaterials) m.abcFamily};
    final families = c.families.where((f) => used.contains(f.code)).toList();
    final compact = windowSizeOf(context) == WindowSize.compact;

    final customerCard = SectionCard(
      title: 'Pelanggan',
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          SegmentedButton<bool>(
            segments: const [
              ButtonSegment(value: true, label: Text('Baru'), icon: Icon(Icons.person_add_alt)),
              ButtonSegment(value: false, label: Text('Sudah pernah'), icon: Icon(Icons.person_search)),
            ],
            selected: {_newCustomer},
            onSelectionChanged: (s) => setState(() => _newCustomer = s.first),
          ),
          const SizedBox(height: 14),
          if (_newCustomer) ...[
            TextFormField(
              key: const Key('session-name'),
              controller: _name,
              textCapitalization: TextCapitalization.words,
              textInputAction: TextInputAction.next,
              decoration: const InputDecoration(labelText: 'Nama', border: OutlineInputBorder()),
              validator: (v) => _newCustomer && (v == null || v.trim().isEmpty) ? 'Nama wajib diisi' : null,
            ),
            const SizedBox(height: 12),
            TextFormField(
              controller: _phone,
              keyboardType: TextInputType.phone,
              textInputAction: TextInputAction.next,
              decoration: const InputDecoration(
                labelText: 'No. WhatsApp (opsional)',
                border: OutlineInputBorder(),
              ),
            ),
          ] else if (_existing != null)
            ListTile(
              contentPadding: EdgeInsets.zero,
              leading: const Icon(Icons.person, color: AppTheme.brand),
              title: Text(_existing!.name),
              subtitle: _existing!.phone == null ? null : Text(_existing!.phone!),
              trailing: TextButton(
                onPressed: () => setState(() => _existing = null),
                child: const Text('Ganti'),
              ),
            )
          else ...[
            TextField(
              controller: _search,
              onChanged: _findCustomers,
              decoration: InputDecoration(
                labelText: 'Cari nama atau nomor',
                border: const OutlineInputBorder(),
                suffixIcon: _searching
                    ? const Padding(
                        padding: EdgeInsets.all(14),
                        child: SizedBox.square(dimension: 16, child: CircularProgressIndicator(strokeWidth: 2)),
                      )
                    : const Icon(Icons.search),
              ),
            ),
            for (final m in _matches)
              ListTile(
                contentPadding: EdgeInsets.zero,
                title: Text(m.name),
                subtitle: m.phone == null ? null : Text(m.phone!),
                onTap: () => setState(() => _existing = m),
              ),
            if (_search.text.trim().length >= 2 && !_searching && _matches.isEmpty)
              const Padding(
                padding: EdgeInsets.only(top: 8),
                child: Text('Tidak ditemukan.', style: TextStyle(color: AppTheme.textSecondary)),
              ),
          ],
        ],
      ),
    );

    final briefCard = SectionCard(
      title: 'Brief',
      subtitle: 'Tulis dengan kata-kata pelanggan sendiri',
      child: TextFormField(
        key: const Key('session-brief'),
        controller: _brief,
        onChanged: _onBriefChanged,
        minLines: 2,
        maxLines: 4,
        textCapitalization: TextCapitalization.sentences,
        decoration: const InputDecoration(
          hintText: 'Contoh: manis dan elegan, untuk acara malam',
          border: OutlineInputBorder(),
        ),
        validator: (v) => v == null || v.trim().isEmpty ? 'Brief wajib diisi' : null,
      ),
    );

    final suggested = {for (final f in _suggestions?.families ?? const <FamilySuggestion>[]) f.code};
    final avoided = {for (final f in _suggestions?.avoid ?? const <FamilySuggestion>[]) f.code};
    final familyCard = SectionCard(
      title: 'Famili ABC untuk dicium',
      subtitle: _families.isEmpty
          ? 'Pilih satu atau lebih famili yang cocok dengan brief'
          : _familiesTouched
              ? '${_families.length} dipilih'
              : '${_families.length} dipilih otomatis dari brief',
      trailing: _familiesTouched && _suggestions != null && _suggestions!.families.isNotEmpty
          ? TextButton.icon(
              onPressed: () => setState(() {
                _familiesTouched = false;
                _applySuggestions();
              }),
              icon: const Icon(Icons.lightbulb_outline, size: 18),
              label: const Text('Pakai saran'),
            )
          : null,
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          if (_suggesting && _suggestions == null)
            const Padding(
              padding: EdgeInsets.only(bottom: 12),
              child: LinearProgressIndicator(minHeight: 2),
            ),
          if (_suggestions != null && !_suggestions!.isEmpty) ...[
            SuggestionPanel(suggestions: _suggestions!),
            const SizedBox(height: 14),
          ] else if (_suggestions != null && _brief.text.trim().length >= 3) ...[
            const Text(
              'Belum ada kata di brief yang dikenali. Pilih famili secara manual.',
              style: TextStyle(color: AppTheme.textSecondary, fontSize: 13),
            ),
            const SizedBox(height: 12),
          ],
          Wrap(
            spacing: 8,
            runSpacing: 8,
            children: [
              for (final f in families)
                Tooltip(
                  message: avoided.contains(f.code) ? '${f.description} (dihindari menurut brief)' : f.description,
                  waitDuration: const Duration(milliseconds: 400),
                  child: FilterChip(
                    avatar: suggested.contains(f.code) && !_families.contains(f.code)
                        ? const Icon(Icons.lightbulb_outline, size: 16, color: AppTheme.brand)
                        : null,
                    label: Text('${f.code} ${f.name}'),
                    selected: _families.contains(f.code),
                    selectedColor: familyColor(f.code).withValues(alpha: 0.25),
                    side: avoided.contains(f.code)
                        ? const BorderSide(color: AppTheme.danger)
                        : null,
                    onSelected: (v) => setState(() {
                      _familiesTouched = true;
                      if (v) {
                        _families.add(f.code);
                      } else {
                        _families.remove(f.code);
                      }
                    }),
                  ),
                ),
            ],
          ),
        ],
      ),
    );

    return Scaffold(
      appBar: AppBar(
        backgroundColor: AppTheme.bg,
        title: const Text('Sesi baru'),
      ),
      body: Form(
        key: _formKey,
        child: PageFrame(
          maxWidth: 1000,
          child: ListView(
            padding: const EdgeInsets.symmetric(vertical: 12),
            children: [
              if (compact) ...[
                customerCard,
                const SizedBox(height: 12),
                briefCard,
              ] else
                Row(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Expanded(child: customerCard),
                    const SizedBox(width: 12),
                    Expanded(child: briefCard),
                  ],
                ),
              const SizedBox(height: 12),
              familyCard,
              const SizedBox(height: 96),
            ],
          ),
        ),
      ),
      bottomNavigationBar: SafeArea(
        child: Padding(
          padding: const EdgeInsets.fromLTRB(16, 8, 16, 12),
          // A Row, not Align: in bottomNavigationBar an Align expands to the
          // full height and leaves the form with no room at all.
          child: Row(
            mainAxisAlignment: MainAxisAlignment.end,
            children: [
              FilledButton.icon(
              onPressed: _saving || !c.hasReferenceData ? null : _submit,
              icon: _saving
                  ? const SizedBox.square(dimension: 18, child: CircularProgressIndicator(strokeWidth: 2))
                  : const Icon(Icons.air),
              label: const Text('Mulai mencium bahan'),
              style: FilledButton.styleFrom(minimumSize: const Size(220, 52)),
            ),
            ],
          ),
        ),
      ),
    );
  }
}

/// Suggested families with a confidence bar and the words behind them.
class SuggestionPanel extends StatelessWidget {
  const SuggestionPanel({super.key, required this.suggestions});

  final BriefSuggestions suggestions;

  @override
  Widget build(BuildContext context) {
    final s = suggestions;
    return Container(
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
              const Icon(Icons.lightbulb_outline, size: 18, color: AppTheme.brand),
              const SizedBox(width: 6),
              const Expanded(
                child: Text('Saran dari brief', style: TextStyle(fontWeight: FontWeight.w600)),
              ),
              if (s.historySessions > 0)
                Text(
                  'belajar dari ${s.historySessions} sesi',
                  style: const TextStyle(fontSize: 12.5, color: AppTheme.textSecondary),
                ),
            ],
          ),
          const SizedBox(height: 10),
          for (final f in s.families)
            Padding(
              padding: const EdgeInsets.only(bottom: 8),
              child: Row(
                crossAxisAlignment: CrossAxisAlignment.start,
                children: [
                  SizedBox(width: 30, child: FamilyBadge(code: f.code)),
                  const SizedBox(width: 8),
                  Expanded(
                    child: Column(
                      crossAxisAlignment: CrossAxisAlignment.start,
                      children: [
                        Row(
                          children: [
                            Expanded(child: Text(f.name, style: const TextStyle(fontWeight: FontWeight.w600))),
                            SizedBox(
                              width: 72,
                              child: ClipRRect(
                                borderRadius: BorderRadius.circular(3),
                                child: LinearProgressIndicator(
                                  value: f.confidence.clamp(0.05, 1.0),
                                  minHeight: 5,
                                  backgroundColor: AppTheme.bgCardHover,
                                  color: familyColor(f.code),
                                ),
                              ),
                            ),
                          ],
                        ),
                        const SizedBox(height: 2),
                        Text(
                          // The server writes '"manis" → V Vanilla'; the family is already named above.
                          'Dari kata ${f.reasons.map((r) => r.split(' → ').first).toSet().join(', ')}',
                          maxLines: 2,
                          overflow: TextOverflow.ellipsis,
                          style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary, height: 1.3),
                        ),
                      ],
                    ),
                  ),
                ],
              ),
            ),
          if (s.avoid.isNotEmpty)
            Text(
              'Dihindari: ${s.avoid.map((f) => '${f.code} ${f.name}').join(', ')}',
              style: const TextStyle(fontSize: 13, color: AppTheme.danger),
            ),
        ],
      ),
    );
  }
}
