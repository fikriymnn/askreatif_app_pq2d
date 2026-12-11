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

  @override
  void dispose() {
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
              leading: const Icon(Icons.person, color: AppTheme.green400),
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

    final familyCard = SectionCard(
      title: 'Famili ABC untuk dicium',
      subtitle: _families.isEmpty
          ? 'Pilih satu atau lebih famili yang cocok dengan brief'
          : '${_families.length} dipilih',
      child: Wrap(
        spacing: 8,
        runSpacing: 8,
        children: [
          for (final f in families)
            Tooltip(
              message: f.description,
              waitDuration: const Duration(milliseconds: 400),
              child: FilterChip(
                label: Text('${f.code} · ${f.name}'),
                selected: _families.contains(f.code),
                selectedColor: familyColor(f.code).withValues(alpha: 0.25),
                checkmarkColor: familyColor(f.code),
                onSelected: (v) => setState(() {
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
    );

    return Scaffold(
      appBar: AppBar(
        backgroundColor: AppTheme.bg,
        surfaceTintColor: Colors.transparent,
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
                  : const Icon(Icons.arrow_forward),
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
