import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/api_client.dart';
import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../safety.dart';
import '../widgets/common.dart';

double? _parse(String t) => double.tryParse(t.trim().replaceAll('.', '').replaceAll(',', '.'));
double? _parseDecimal(String t) => double.tryParse(t.trim().replaceAll(',', '.'));

/// Creates an order for a saved formulation. Returns null when cancelled.
/// Orders are always in ml; a null [volumeMl] leaves the field empty.
Future<Order?> showCreateOrderDialog(
  BuildContext context, {
  required Customer customer,
  required Formulation formulation,
  double? volumeMl = 50,
  double concentrationPct = 18,
}) {
  final api = ConsultantScope.read(context).api;
  final byId = ConsultantScope.read(context).materialById;
  final volume = TextEditingController(
    text: volumeMl == null ? '' : fmtNum(volumeMl, digits: volumeMl == volumeMl.roundToDouble() ? 0 : 1),
  );
  final conc = TextEditingController(text: fmtNum(concentrationPct, digits: 0));
  final price = TextEditingController();
  final formKey = GlobalKey<FormState>();
  var saving = false;

  return showDialog<Order>(
    context: context,
    builder: (context) => StatefulBuilder(
      builder: (context, setDialog) {
        Future<void> submit() async {
          if (!formKey.currentState!.validate()) return;
          setDialog(() => saving = true);
          try {
            final order = await api.createOrder(
              customerId: customer.id,
              formulationId: formulation.id,
              volumeMl: _parseDecimal(volume.text)!,
              concentrationPct: _parseDecimal(conc.text)!,
              price: price.text.trim().isEmpty ? null : _parse(price.text),
            );
            if (context.mounted) Navigator.of(context).pop(order);
          } on ApiException catch (e) {
            if (context.mounted) {
              setDialog(() => saving = false);
              showError(context, e);
            }
          }
        }

        String? positive(String? v, {double max = 1e9}) {
          final d = _parseDecimal(v ?? '');
          return d == null || d <= 0 || d > max ? 'Isi angka yang valid' : null;
        }

        // Follows the concentration typed here, not only the saved formula.
        final risks = safetyOf(formulation.components, byId, concentrationPct: _parseDecimal(conc.text))
            .where((a) => a.severity != AlertSeverity.info);

        return AlertDialog(
          scrollable: true,
          title: const Text('Buat order'),
          content: SizedBox(
            width: 400,
            child: Form(
              key: formKey,
              child: Column(
                mainAxisSize: MainAxisSize.min,
                crossAxisAlignment: CrossAxisAlignment.stretch,
                children: [
                  Text(
                    '${customer.name}, ${formulation.name}',
                    style: const TextStyle(color: AppTheme.textSecondary),
                  ),
                  for (final a in risks) ...[const SizedBox(height: 12), SafetyNotice(alert: a)],
                  const SizedBox(height: 16),
                  Row(
                    children: [
                      Expanded(
                        child: TextFormField(
                          controller: volume,
                          keyboardType: const TextInputType.numberWithOptions(decimal: true),
                          decoration: const InputDecoration(labelText: 'Volume', suffixText: 'ml', border: OutlineInputBorder()),
                          validator: (v) => positive(v, max: 5000),
                        ),
                      ),
                      const SizedBox(width: 12),
                      Expanded(
                        child: TextFormField(
                          controller: conc,
                          onChanged: (_) => setDialog(() {}),
                          keyboardType: const TextInputType.numberWithOptions(decimal: true),
                          decoration: const InputDecoration(labelText: 'Konsentrasi', suffixText: '%', border: OutlineInputBorder()),
                          validator: (v) => positive(v, max: 100),
                        ),
                      ),
                    ],
                  ),
                  const SizedBox(height: 12),
                  TextFormField(
                    controller: price,
                    keyboardType: TextInputType.number,
                    decoration: const InputDecoration(labelText: 'Harga (opsional)', prefixText: 'Rp ', border: OutlineInputBorder()),
                    validator: (v) {
                      if (v == null || v.trim().isEmpty) return null;
                      final d = _parse(v);
                      return d == null || d < 0 ? 'Isi angka yang valid' : null;
                    },
                  ),
                ],
              ),
            ),
          ),
          actions: [
            TextButton(onPressed: saving ? null : () => Navigator.of(context).pop(), child: const Text('Batal')),
            FilledButton(
              onPressed: saving ? null : submit,
              child: saving
                  ? const SizedBox.square(dimension: 18, child: CircularProgressIndicator(strokeWidth: 2))
                  : const Text('Buat order'),
            ),
          ],
        );
      },
    ),
  );
}

/// Asks how long to macerate (default 7 days, the usual for this shop).
Future<int?> askMacerationDays(BuildContext context) {
  var days = 7;
  return showDialog<int>(
    context: context,
    builder: (context) => StatefulBuilder(
      builder: (context, setDialog) => AlertDialog(
        title: const Text('Mulai maserasi'),
        content: Column(
          mainAxisSize: MainAxisSize.min,
          crossAxisAlignment: CrossAxisAlignment.start,
          children: [
            Text('Mulai hari ini, siap ${fmtDate(DateTime.now().add(Duration(days: days)))}.'),
            const SizedBox(height: 12),
            Row(
              children: [
                IconButton.outlined(
                  tooltip: 'Kurangi',
                  onPressed: days > 1 ? () => setDialog(() => days--) : null,
                  icon: const Icon(Icons.remove),
                ),
                Expanded(
                  child: Text(
                    '$days hari',
                    textAlign: TextAlign.center,
                    style: const TextStyle(fontSize: 22, fontWeight: FontWeight.w600),
                  ),
                ),
                IconButton.outlined(
                  tooltip: 'Tambah',
                  onPressed: days < 90 ? () => setDialog(() => days++) : null,
                  icon: const Icon(Icons.add),
                ),
              ],
            ),
          ],
        ),
        actions: [
          TextButton(onPressed: () => Navigator.of(context).pop(), child: const Text('Batal')),
          FilledButton(onPressed: () => Navigator.of(context).pop(days), child: const Text('Mulai')),
        ],
      ),
    ),
  );
}

/// Shows saved feedback, or a form to record it. Returns true when saved.
Future<bool> showFeedbackDialog(BuildContext context, Order order) async {
  final api = ConsultantScope.read(context).api;
  OrderFeedback? existing;
  try {
    existing = await api.feedback(order.id);
  } on ApiException catch (e) {
    if (context.mounted) showError(context, e);
    return false;
  }
  if (!context.mounted) return false;

  int? rating = existing?.rating;
  int? longevity = existing?.longevityRating;
  int? match = existing?.matchesBrief;
  bool? reorder = existing?.wouldReorder;
  final comments = TextEditingController(text: existing?.comments ?? '');
  final readOnly = existing != null;
  var saving = false;

  final saved = await showDialog<bool>(
    context: context,
    builder: (context) => StatefulBuilder(
      builder: (context, setDialog) {
        Widget stars(String label, int? v, ValueChanged<int?> on) => Padding(
              padding: const EdgeInsets.symmetric(vertical: 4),
              child: Row(
                children: [
                  Expanded(child: Text(label)),
                  IgnorePointer(ignoring: readOnly, child: StarRating(value: v, onChanged: on, size: 26)),
                ],
              ),
            );

        Future<void> submit() async {
          setDialog(() => saving = true);
          try {
            await api.addFeedback(
              order.id,
              OrderFeedback(
                rating: rating!,
                longevityRating: longevity,
                matchesBrief: match,
                wouldReorder: reorder,
                comments: comments.text.trim(),
              ),
            );
            if (context.mounted) Navigator.of(context).pop(true);
          } on ApiException catch (e) {
            if (context.mounted) {
              setDialog(() => saving = false);
              showError(context, e);
            }
          }
        }

        return AlertDialog(
          title: Text(readOnly ? 'Feedback pelanggan' : 'Catat feedback'),
          content: SizedBox(
            width: 420,
            child: Column(
              mainAxisSize: MainAxisSize.min,
              children: [
                stars('Kepuasan keseluruhan', rating, (v) => setDialog(() => rating = v)),
                stars('Ketahanan (longevity)', longevity, (v) => setDialog(() => longevity = v)),
                stars('Sesuai brief', match, (v) => setDialog(() => match = v)),
                const SizedBox(height: 8),
                Row(
                  children: [
                    const Expanded(child: Text('Mau pesan lagi?')),
                    SegmentedButton<bool>(
                      emptySelectionAllowed: true,
                      showSelectedIcon: false,
                      segments: const [
                        ButtonSegment(value: true, label: Text('Ya')),
                        ButtonSegment(value: false, label: Text('Tidak')),
                      ],
                      selected: {?reorder},
                      onSelectionChanged: readOnly
                          ? null
                          : (s) => setDialog(() => reorder = s.isEmpty ? null : s.first),
                    ),
                  ],
                ),
                const SizedBox(height: 12),
                TextField(
                  controller: comments,
                  readOnly: readOnly,
                  minLines: 2,
                  maxLines: 4,
                  decoration: const InputDecoration(labelText: 'Komentar', border: OutlineInputBorder()),
                ),
              ],
            ),
          ),
          actions: readOnly
              ? [TextButton(onPressed: () => Navigator.of(context).pop(false), child: const Text('Tutup'))]
              : [
                  TextButton(onPressed: saving ? null : () => Navigator.of(context).pop(false), child: const Text('Batal')),
                  FilledButton(
                    onPressed: saving || rating == null ? null : submit,
                    child: const Text('Simpan'),
                  ),
                ],
        );
      },
    ),
  );
  return saved ?? false;
}
