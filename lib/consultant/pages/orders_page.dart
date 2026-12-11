import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/api_client.dart';
import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../widgets/common.dart';
import 'consultant_shell.dart';
import 'order_actions.dart';

/// Orders with their maceration schedule. Status moves only along the
/// transitions the API allows.
class OrdersPage extends StatefulWidget {
  const OrdersPage({super.key});

  @override
  State<OrdersPage> createState() => _OrdersPageState();
}

typedef _OrdersData = (List<Order>, Map<int, Customer>, Map<int, Formulation>);

class _OrdersPageState extends State<OrdersPage> {
  Future<_OrdersData>? _future;
  String? _loadedFor;
  bool _openOnly = true;
  final Set<int> _busy = {};

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    final url = ConsultantScope.of(context).baseUrl;
    if (_loadedFor != url) {
      _loadedFor = url;
      _future = _load();
    }
  }

  Future<_OrdersData> _load() async {
    final api = ConsultantScope.read(context).api;
    final r = await Future.wait([api.orders(), api.customers(), api.formulations()]);
    return (
      r[0] as List<Order>,
      {for (final c in r[1] as List<Customer>) c.id: c},
      {for (final f in r[2] as List<Formulation>) f.id: f},
    );
  }

  Future<void> _refresh() async {
    final f = _load();
    setState(() {
      _future = f;
    });
    try {
      await f;
    } on ApiException {
      // shown by the FutureBuilder
    }
  }

  Future<void> _advance(Order o, OrderStatus to) async {
    final api = ConsultantScope.read(context).api;
    int? days;
    if (to == OrderStatus.macerating) {
      days = await askMacerationDays(context);
      if (days == null) return;
    } else if (to == OrderStatus.cancelled) {
      final ok = await showDialog<bool>(
        context: context,
        builder: (context) => AlertDialog(
          title: Text('Batalkan order #${o.id}?'),
          content: const Text('Order yang dibatalkan tidak bisa diaktifkan lagi.'),
          actions: [
            TextButton(onPressed: () => Navigator.of(context).pop(false), child: const Text('Tidak')),
            FilledButton(onPressed: () => Navigator.of(context).pop(true), child: const Text('Batalkan order')),
          ],
        ),
      );
      if (ok != true) return;
    }
    setState(() => _busy.add(o.id));
    try {
      await api.changeStatus(o.id, to, macerationDays: days);
      if (mounted) await _refresh();
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    } finally {
      if (mounted) setState(() => _busy.remove(o.id));
    }
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      appBar: TabHeader(
        title: 'Order',
        subtitle: 'Pembayaran, maserasi, penyerahan',
        actions: [
          IconButton(tooltip: 'Muat ulang', onPressed: _refresh, icon: const Icon(Icons.refresh)),
          const SizedBox(width: 8),
        ],
      ),
      body: FutureBuilder(
        future: _future,
        builder: (context, snap) {
          if (snap.connectionState != ConnectionState.done) {
            return const Center(child: CircularProgressIndicator());
          }
          if (snap.hasError) return ErrorPanel(message: '${snap.error}', onRetry: _refresh);
          final (orders, customers, formulas) = snap.data!;
          final shown = _openOnly ? orders.where((o) => o.status.isOpen).toList() : orders;
          // Soonest ready first among active orders.
          if (_openOnly) {
            shown.sort((a, b) {
              final ra = a.readyDate ?? DateTime(9999);
              final rb = b.readyDate ?? DateTime(9999);
              return ra.compareTo(rb);
            });
          }
          return RefreshIndicator(
            onRefresh: _refresh,
            child: PageFrame(
              maxWidth: 900,
              child: ListView(
                padding: const EdgeInsets.fromLTRB(0, 8, 0, 24),
                children: [
                  Align(
                    alignment: Alignment.centerLeft,
                    child: SegmentedButton<bool>(
                      segments: [
                        ButtonSegment(
                          value: true,
                          label: Text('Aktif (${orders.where((o) => o.status.isOpen).length})'),
                        ),
                        ButtonSegment(value: false, label: Text('Semua (${orders.length})')),
                      ],
                      selected: {_openOnly},
                      onSelectionChanged: (s) => setState(() => _openOnly = s.first),
                    ),
                  ),
                  const SizedBox(height: 12),
                  if (shown.isEmpty)
                    MessagePanel(
                      icon: Icons.receipt_long_outlined,
                      title: _openOnly ? 'Tidak ada order aktif' : 'Belum ada order',
                      message: 'Order dibuat dari formula yang sudah disimpan di sesi konsultasi.',
                    )
                  else
                    for (final o in shown) ...[
                      _OrderCard(
                        order: o,
                        customer: customers[o.customerId],
                        formulation: formulas[o.formulationId],
                        busy: _busy.contains(o.id),
                        onAdvance: (to) => _advance(o, to),
                        onFeedback: () => showFeedbackDialog(context, o),
                      ),
                      const SizedBox(height: 10),
                    ],
                ],
              ),
            ),
          );
        },
      ),
    );
  }
}

class _OrderCard extends StatelessWidget {
  const _OrderCard({
    required this.order,
    required this.customer,
    required this.formulation,
    required this.busy,
    required this.onAdvance,
    required this.onFeedback,
  });

  final Order order;
  final Customer? customer;
  final Formulation? formulation;
  final bool busy;
  final ValueChanged<OrderStatus> onAdvance;
  final VoidCallback onFeedback;

  static String _actionLabel(OrderStatus to) => switch (to) {
        OrderStatus.paid => 'Tandai dibayar',
        OrderStatus.macerating => 'Mulai maserasi',
        OrderStatus.ready => 'Tandai siap',
        OrderStatus.delivered => 'Serahkan',
        OrderStatus.cancelled => 'Batalkan',
        OrderStatus.pending => '',
      };

  @override
  Widget build(BuildContext context) {
    final o = order;
    final start = o.macerationStart;
    final ready = o.readyDate;
    double? progress;
    if (start != null && ready != null && o.status == OrderStatus.macerating) {
      final total = ready.difference(start).inDays;
      final done = DateTime.now().difference(start).inDays;
      progress = total <= 0 ? 1.0 : (done / total).clamp(0.0, 1.0);
    }
    final readyNow = o.status == OrderStatus.macerating && ready != null && !ready.isAfter(DateTime.now());

    return SectionCard(
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          Row(
            crossAxisAlignment: CrossAxisAlignment.start,
            children: [
              Expanded(
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Text(
                      customer?.name ?? 'Pelanggan #${o.customerId}',
                      style: const TextStyle(fontWeight: FontWeight.w600, fontSize: 16),
                    ),
                    const SizedBox(height: 2),
                    Text(
                      [
                        '#${o.id}',
                        formulation?.name ?? 'Formula #${o.formulationId}',
                      ].join(' · '),
                      style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13),
                    ),
                  ],
                ),
              ),
              StatusChip(status: o.status),
            ],
          ),
          const SizedBox(height: 10),
          Wrap(
            spacing: 16,
            runSpacing: 4,
            children: [
              _Fact(icon: Icons.water_drop_outlined, text: fmtMl(o.volumeMl)),
              _Fact(icon: Icons.percent, text: '${fmtNum(o.concentrationPct, digits: 0)}% konsentrasi'),
              if (o.price != null) _Fact(icon: Icons.payments_outlined, text: fmtRupiah(o.price!)),
              _Fact(icon: Icons.event_outlined, text: 'dipesan ${fmtDate(o.createdAt.toLocal())}'),
            ],
          ),
          if (ready != null && o.status != OrderStatus.cancelled) ...[
            const SizedBox(height: 12),
            Row(
              children: [
                Icon(
                  readyNow ? Icons.notifications_active_outlined : Icons.hourglass_bottom,
                  size: 16,
                  color: readyNow ? AppTheme.green400 : AppTheme.textSecondary,
                ),
                const SizedBox(width: 6),
                Expanded(
                  child: Text(
                    readyNow
                        ? 'Maserasi selesai (${fmtDate(ready)}) — tandai siap dan kabari pelanggan'
                        : 'Siap ${fmtDate(ready)} · ${fmtRelativeDay(ready)}',
                    style: TextStyle(color: readyNow ? AppTheme.green400 : null),
                  ),
                ),
              ],
            ),
            if (progress != null) ...[
              const SizedBox(height: 8),
              ClipRRect(
                borderRadius: BorderRadius.circular(4),
                child: LinearProgressIndicator(
                  value: progress,
                  minHeight: 6,
                  backgroundColor: AppTheme.bgCardHover,
                ),
              ),
            ],
          ],
          if (o.status.next.isNotEmpty || o.status == OrderStatus.delivered) ...[
            const SizedBox(height: 12),
            Wrap(
              spacing: 8,
              runSpacing: 8,
              alignment: WrapAlignment.end,
              children: [
                if (busy)
                  const Padding(
                    padding: EdgeInsets.all(8),
                    child: SizedBox.square(dimension: 20, child: CircularProgressIndicator(strokeWidth: 2)),
                  )
                else ...[
                  for (final to in o.status.next)
                    to == OrderStatus.cancelled
                        ? TextButton(onPressed: () => onAdvance(to), child: Text(_actionLabel(to)))
                        : FilledButton.tonal(onPressed: () => onAdvance(to), child: Text(_actionLabel(to))),
                  if (o.status == OrderStatus.delivered)
                    OutlinedButton.icon(
                      onPressed: onFeedback,
                      icon: const Icon(Icons.rate_review_outlined),
                      label: const Text('Feedback'),
                    ),
                ],
              ],
            ),
          ],
        ],
      ),
    );
  }
}

class _Fact extends StatelessWidget {
  const _Fact({required this.icon, required this.text});

  final IconData icon;
  final String text;

  @override
  Widget build(BuildContext context) {
    return Row(
      mainAxisSize: MainAxisSize.min,
      children: [
        Icon(icon, size: 15, color: AppTheme.textSecondary),
        const SizedBox(width: 5),
        Text(text, style: const TextStyle(fontSize: 13)),
      ],
    );
  }
}
