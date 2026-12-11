import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../theme.dart';
import '../widgets/common.dart';
import 'consultant_shell.dart';

/// Phase 4 dashboard: what customers ask for, what they like, how orders
/// and feedback are going.
class StatsPage extends StatefulWidget {
  const StatsPage({super.key});

  @override
  State<StatsPage> createState() => _StatsPageState();
}

class _StatsPageState extends State<StatsPage> {
  Future<Stats>? _future;
  String? _loadedFor;

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    final url = ConsultantScope.of(context).baseUrl;
    if (_loadedFor != url) {
      _loadedFor = url;
      _future = ConsultantScope.read(context).api.stats();
    }
  }

  Future<void> _refresh() async {
    final f = ConsultantScope.read(context).api.stats();
    setState(() {
      _future = f;
    });
    try {
      await f;
    } on Exception {
      // shown by the FutureBuilder
    }
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      appBar: TabHeader(
        title: 'Data',
        subtitle: 'Ringkasan konsultasi, order dan selera pelanggan',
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
          final s = snap.data!;
          if (s.consultations == 0) {
            return const MessagePanel(
              icon: Icons.insights_outlined,
              title: 'Belum ada data',
              message: 'Angka di sini terisi setelah ada sesi konsultasi, penilaian bahan, dan order.',
            );
          }
          return RefreshIndicator(
            onRefresh: _refresh,
            child: PageFrame(
              child: ListView(
                padding: const EdgeInsets.symmetric(vertical: 12),
                children: [
                  _Kpis(stats: s),
                  const SizedBox(height: 12),
                  _TwoColumns(
                    children: [
                      _TopMaterials(stats: s),
                      _FamiliesLiked(stats: s),
                      _OrdersByStatus(stats: s),
                      _FeedbackCard(stats: s),
                      _BriefTerms(stats: s),
                    ],
                  ),
                ],
              ),
            ),
          );
        },
      ),
    );
  }
}

/// Cards side by side on wide screens, stacked on phones.
class _TwoColumns extends StatelessWidget {
  const _TwoColumns({required this.children});

  final List<Widget> children;

  @override
  Widget build(BuildContext context) {
    return LayoutBuilder(
      builder: (context, box) {
        final two = box.maxWidth >= 760;
        final w = two ? (box.maxWidth - 12) / 2 : box.maxWidth;
        return Wrap(
          spacing: 12,
          runSpacing: 12,
          children: [for (final c in children) SizedBox(width: w, child: c)],
        );
      },
    );
  }
}

class _Kpis extends StatelessWidget {
  const _Kpis({required this.stats});

  final Stats stats;

  @override
  Widget build(BuildContext context) {
    final s = stats;
    final tiles = [
      ('Konsultasi', '${s.consultations}', '${s.consultations30d} dalam 30 hari', Icons.forum_outlined),
      ('Pelanggan', '${s.customers}', '${s.formulations} formula tersimpan', Icons.people_outline),
      ('Order aktif', '${s.openOrders}', '${s.ordersTotal} total · ${s.orders30d} dalam 30 hari', Icons.receipt_long_outlined),
      ('Pendapatan', fmtRupiah(s.revenue), 'order yang sudah dibayar', Icons.payments_outlined),
    ];
    return LayoutBuilder(
      builder: (context, box) {
        final cols = box.maxWidth >= 760 ? 4 : 2;
        final w = (box.maxWidth - (cols - 1) * 10) / cols;
        return Wrap(
          spacing: 10,
          runSpacing: 10,
          children: [
            for (final (label, value, hint, icon) in tiles)
              Container(
                width: w,
                padding: const EdgeInsets.all(14),
                decoration: BoxDecoration(
                  color: AppTheme.bgCard,
                  borderRadius: BorderRadius.circular(12),
                  border: Border.all(color: AppTheme.border),
                ),
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Row(
                      children: [
                        Icon(icon, size: 16, color: AppTheme.textSecondary),
                        const SizedBox(width: 6),
                        Expanded(
                          child: Text(label, style: const TextStyle(fontSize: 12, color: AppTheme.textSecondary)),
                        ),
                      ],
                    ),
                    const SizedBox(height: 6),
                    FittedBox(
                      fit: BoxFit.scaleDown,
                      alignment: Alignment.centerLeft,
                      child: Text(value, style: const TextStyle(fontSize: 22, fontWeight: FontWeight.w600)),
                    ),
                    const SizedBox(height: 2),
                    Text(hint, style: const TextStyle(fontSize: 11, color: AppTheme.textMuted)),
                  ],
                ),
              ),
          ],
        );
      },
    );
  }
}

/// One labelled horizontal bar.
class _Bar extends StatelessWidget {
  const _Bar({
    required this.label,
    required this.value,
    required this.max,
    required this.color,
    this.trailing,
    this.labelWidth = 150,
  });

  final Widget label;
  final num value;
  final num max;
  final Color color;
  final String? trailing;
  final double labelWidth;

  @override
  Widget build(BuildContext context) {
    return Padding(
      padding: const EdgeInsets.symmetric(vertical: 5),
      child: Row(
        children: [
          SizedBox(width: labelWidth, child: label),
          Expanded(
            child: ClipRRect(
              borderRadius: BorderRadius.circular(4),
              child: LinearProgressIndicator(
                value: max == 0 ? 0 : (value / max).clamp(0.0, 1.0).toDouble(),
                minHeight: 10,
                backgroundColor: AppTheme.bgCardHover,
                color: color,
              ),
            ),
          ),
          SizedBox(
            width: 56,
            child: Text(trailing ?? '$value', textAlign: TextAlign.end, style: const TextStyle(fontSize: 12)),
          ),
        ],
      ),
    );
  }
}

class _TopMaterials extends StatelessWidget {
  const _TopMaterials({required this.stats});

  final Stats stats;

  @override
  Widget build(BuildContext context) {
    final rows = stats.topMaterials.where((m) => m.rated > 0).toList();
    final max = rows.fold<int>(0, (a, m) => m.liked > a ? m.liked : a);
    return SectionCard(
      title: 'Bahan paling disukai',
      subtitle: 'Jumlah sesi yang menyukai, dari semua yang mencium',
      child: rows.isEmpty
          ? const Text('Belum ada penilaian bahan.', style: TextStyle(color: AppTheme.textSecondary))
          : Column(
              children: [
                for (final m in rows)
                  _Bar(
                    label: Row(
                      children: [
                        FamilyBadge(code: m.abcFamily),
                        const SizedBox(width: 8),
                        Expanded(child: Text(m.name, maxLines: 1, overflow: TextOverflow.ellipsis)),
                      ],
                    ),
                    value: m.liked,
                    max: max,
                    color: familyColor(m.abcFamily),
                    trailing: '${m.liked}/${m.rated}',
                  ),
              ],
            ),
    );
  }
}

class _FamiliesLiked extends StatelessWidget {
  const _FamiliesLiked({required this.stats});

  final Stats stats;

  @override
  Widget build(BuildContext context) {
    final rows = stats.familiesLiked;
    final max = rows.isEmpty ? 0 : rows.first.count;
    return SectionCard(
      title: 'Famili favorit',
      subtitle: 'Bahan disukai per famili ABC',
      child: rows.isEmpty
          ? const Text('Belum ada bahan yang disukai.', style: TextStyle(color: AppTheme.textSecondary))
          : Column(
              children: [
                for (final f in rows.take(8))
                  _Bar(
                    label: Row(
                      children: [
                        FamilyBadge(code: f.key),
                        const SizedBox(width: 8),
                        Expanded(child: Text(f.label, maxLines: 1, overflow: TextOverflow.ellipsis)),
                      ],
                    ),
                    value: f.count,
                    max: max,
                    color: familyColor(f.key),
                  ),
              ],
            ),
    );
  }
}

class _OrdersByStatus extends StatelessWidget {
  const _OrdersByStatus({required this.stats});

  final Stats stats;

  @override
  Widget build(BuildContext context) {
    final by = stats.ordersByStatus;
    final max = by.values.fold<int>(0, (a, v) => v > a ? v : a);
    return SectionCard(
      title: 'Order per status',
      subtitle: '${stats.ordersTotal} order',
      child: stats.ordersTotal == 0
          ? const Text('Belum ada order.', style: TextStyle(color: AppTheme.textSecondary))
          : Column(
              children: [
                for (final st in OrderStatus.values)
                  _Bar(
                    // scaleDown: long labels ("Menunggu bayar") shrink instead of overflowing
                    label: FittedBox(
                      fit: BoxFit.scaleDown,
                      alignment: Alignment.centerLeft,
                      child: StatusChip(status: st),
                    ),
                    labelWidth: 170,
                    value: by[st] ?? 0,
                    max: max,
                    color: st == OrderStatus.cancelled ? const Color(0xFFE57373) : AppTheme.green400,
                  ),
              ],
            ),
    );
  }
}

class _FeedbackCard extends StatelessWidget {
  const _FeedbackCard({required this.stats});

  final Stats stats;

  @override
  Widget build(BuildContext context) {
    final s = stats;
    String stars(double? v) => v == null ? '—' : '${fmtNum(v, digits: 1)} / 5';
    return SectionCard(
      title: 'Feedback pelanggan',
      subtitle: s.feedbackCount == 0 ? 'Belum ada feedback' : 'Dari ${s.feedbackCount} order yang diserahkan',
      child: s.feedbackCount == 0
          ? const Text(
              'Catat feedback dari tab Order setelah parfum diserahkan. Data ini dipakai untuk '
              'menilai formula mana yang berhasil.',
              style: TextStyle(color: AppTheme.textSecondary, height: 1.4),
            )
          : Column(
              children: [
                _Line('Kepuasan', stars(s.avgRating)),
                _Line('Ketahanan', stars(s.avgLongevity)),
                _Line('Sesuai brief', stars(s.avgMatchesBrief)),
                _Line('Mau pesan lagi', s.wouldReorderPct == null ? '—' : fmtPct(s.wouldReorderPct!, digits: 0)),
              ],
            ),
    );
  }
}

class _Line extends StatelessWidget {
  const _Line(this.label, this.value);

  final String label;
  final String value;

  @override
  Widget build(BuildContext context) {
    return Padding(
      padding: const EdgeInsets.symmetric(vertical: 5),
      child: Row(
        children: [
          Expanded(child: Text(label, style: const TextStyle(color: AppTheme.textSecondary))),
          Text(value, style: const TextStyle(fontWeight: FontWeight.w600)),
        ],
      ),
    );
  }
}

class _BriefTerms extends StatelessWidget {
  const _BriefTerms({required this.stats});

  final Stats stats;

  @override
  Widget build(BuildContext context) {
    final terms = stats.briefTerms;
    return SectionCard(
      title: 'Kata yang sering diminta',
      subtitle: 'Dari brief pelanggan',
      child: terms.isEmpty
          ? const Text('Belum ada brief.', style: TextStyle(color: AppTheme.textSecondary))
          : Wrap(
              spacing: 8,
              runSpacing: 8,
              children: [
                for (final t in terms)
                  Chip(
                    label: Text('${t.label} · ${t.count}'),
                    visualDensity: VisualDensity.compact,
                  ),
              ],
            ),
    );
  }
}
