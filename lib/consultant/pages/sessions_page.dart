import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/ifra_safety.dart' show isProhibitedMaterial;
import 'package:material_ui/material_ui.dart';

import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../navigation.dart';
import '../widgets/common.dart';
import 'consultant_shell.dart';
import 'formula_page.dart';
import 'new_session_page.dart';
import 'order_actions.dart';
import 'smelling_page.dart';

/// Consultation sessions, newest first.
class SessionsPage extends StatefulWidget {
  const SessionsPage({super.key, this.onOpenOrders});

  final VoidCallback? onOpenOrders;

  @override
  State<SessionsPage> createState() => _SessionsPageState();
}

class _SessionsPageState extends State<SessionsPage> {
  Future<(List<Consultation>, Map<int, Customer>)>? _future;
  String? _loadedFor;

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    final url = ConsultantScope.of(context).baseUrl;
    if (_loadedFor != url) {
      _loadedFor = url;
      _future = _load();
    }
  }

  Future<(List<Consultation>, Map<int, Customer>)> _load() async {
    final api = ConsultantScope.read(context).api;
    final r = await Future.wait([api.consultations(), api.customers()]);
    return (
      r[0] as List<Consultation>,
      {for (final c in r[1] as List<Customer>) c.id: c},
    );
  }

  Future<void> _refresh() async {
    final f = _load();
    setState(() {
      _future = f;
    });
    await f.catchError((_) => (const <Consultation>[], const <int, Customer>{}));
  }

  Future<void> _newSession() async {
    await pushConsultant<void>(context, const NewSessionPage());
    if (mounted) await _refresh();
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      appBar: const TabHeader(title: 'Sesi konsultasi', subtitle: 'Dari brief pelanggan, cium bahan, sampai jadi formula'),
      // The empty state already has this button.
      floatingActionButton: FutureBuilder(
        future: _future,
        builder: (context, snap) => snap.data?.$1.isNotEmpty ?? false
            ? FloatingActionButton.extended(
                onPressed: _newSession,
                icon: const Icon(Icons.add),
                label: const Text('Sesi baru'),
              )
            : const SizedBox.shrink(),
      ),
      body: FutureBuilder(
        future: _future,
        builder: (context, snap) {
          if (snap.connectionState != ConnectionState.done) {
            return const Center(child: CircularProgressIndicator());
          }
          if (snap.hasError) {
            return ErrorPanel(message: '${snap.error}', onRetry: _refresh);
          }
          final (sessions, customers) = snap.data!;
          if (sessions.isEmpty) {
            return MessagePanel(
              icon: Icons.forum_outlined,
              title: 'Belum ada sesi',
              message: 'Mulai dengan mencatat brief pelanggan, misalnya “manis dan elegan”.',
              action: FilledButton.icon(
                onPressed: _newSession,
                icon: const Icon(Icons.add),
                label: const Text('Sesi baru'),
              ),
            );
          }
          return RefreshIndicator(
            onRefresh: _refresh,
            child: PageFrame(
              maxWidth: 900,
              child: ListView.separated(
                padding: const EdgeInsets.fromLTRB(0, 8, 0, 96),
                itemCount: sessions.length,
                separatorBuilder: (_, _) => const SizedBox(height: 8),
                itemBuilder: (context, i) => _SessionTile(
                  session: sessions[i],
                  customer: customers[sessions[i].customerId],
                  onTap: () async {
                    await pushConsultant<void>(
                      context,
                      SessionDetailPage(sessionId: sessions[i].id, onOpenOrders: widget.onOpenOrders),
                    );
                    if (mounted) await _refresh();
                  },
                ),
              ),
            ),
          );
        },
      ),
    );
  }
}

class _SessionTile extends StatelessWidget {
  const _SessionTile({required this.session, required this.customer, required this.onTap});

  final Consultation session;
  final Customer? customer;
  final VoidCallback onTap;

  @override
  Widget build(BuildContext context) {
    final liked = session.ratings.where((r) => r.liked).length;
    return Material(
      color: AppTheme.bgCard,
      borderRadius: BorderRadius.circular(AppTheme.radius),
      child: InkWell(
        borderRadius: BorderRadius.circular(AppTheme.radius),
        onTap: onTap,
        child: Padding(
          padding: const EdgeInsets.all(14),
          child: Row(
            children: [
              Expanded(
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Text(
                      customer?.name ?? 'Pelanggan #${session.customerId}',
                      style: const TextStyle(fontWeight: FontWeight.w600, fontSize: 15),
                    ),
                    const SizedBox(height: 2),
                    Text(
                      '“${session.brief}”',
                      maxLines: 2,
                      overflow: TextOverflow.ellipsis,
                      style: const TextStyle(color: AppTheme.textSecondary, fontStyle: FontStyle.italic),
                    ),
                    const SizedBox(height: 8),
                    Wrap(
                      spacing: 6,
                      runSpacing: 4,
                      crossAxisAlignment: WrapCrossAlignment.center,
                      children: [
                        for (final f in session.suggestedFamilies) FamilyBadge(code: f),
                        Text(
                          '${fmtDate(session.createdAt.toLocal())}, '
                          '${session.ratings.isEmpty ? 'belum mencium bahan' : '$liked disukai dari ${session.ratings.length}'}',
                          style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary),
                        ),
                      ],
                    ),
                  ],
                ),
              ),
              const Icon(Icons.chevron_right, color: AppTheme.textMuted),
            ],
          ),
        ),
      ),
    );
  }
}

/// One session: brief, families, what the customer liked, saved formulas.
class SessionDetailPage extends StatefulWidget {
  const SessionDetailPage({super.key, required this.sessionId, this.onOpenOrders});

  final int sessionId;
  final VoidCallback? onOpenOrders;

  @override
  State<SessionDetailPage> createState() => _SessionDetailPageState();
}

class _SessionDetailPageState extends State<SessionDetailPage> {
  late Future<(Consultation, Customer, List<Formulation>)> _future = _load();

  Future<(Consultation, Customer, List<Formulation>)> _load() async {
    final api = ConsultantScope.read(context).api;
    final s = await api.consultation(widget.sessionId);
    final r = await Future.wait([api.customer(s.customerId), api.formulations(consultationId: s.id)]);
    return (s, r[0] as Customer, r[1] as List<Formulation>);
  }

  void _reload() => setState(() {
      _future = _load();
    });

  @override
  Widget build(BuildContext context) {
    return FutureBuilder(
      future: _future,
      builder: (context, snap) {
        final data = snap.data;
        return Scaffold(
          appBar: AppBar(
            backgroundColor: AppTheme.bg,
            title: Text(data == null ? 'Sesi' : data.$2.name),
          ),
          body: switch (snap.connectionState) {
            ConnectionState.done when snap.hasError =>
              ErrorPanel(message: '${snap.error}', onRetry: _reload),
            ConnectionState.done => _body(context, data!.$1, data.$2, data.$3),
            _ => const Center(child: CircularProgressIndicator()),
          },
        );
      },
    );
  }

  Widget _body(BuildContext context, Consultation s, Customer customer, List<Formulation> formulas) {
    final c = ConsultantScope.of(context);
    final byId = c.materialById;
    final rated = [...s.ratings]..sort((a, b) => (b.score ?? 0).compareTo(a.score ?? 0));
    final liked = rated.where((r) => r.liked).toList();
    final disliked = rated.where((r) => !r.liked).toList();
    bool blocked(Rating r) {
      final m = byId[r.materialId];
      return m != null && isProhibitedMaterial(cas: m.cas, name: m.name);
    }

    final usable = liked.where((r) => !blocked(r)).toList();

    Future<void> smell() async {
      await pushConsultant<void>(context, SmellingPage(session: s));
      if (mounted) _reload();
    }

    Future<void> formula() async {
      await pushConsultant<void>(
        context,
        FormulaPage(
          session: s,
          customer: customer,
          initialMaterialIds: [for (final r in usable) r.materialId],
        ),
      );
      if (mounted) _reload();
    }

    return PageFrame(
      maxWidth: 900,
      child: ListView(
        padding: const EdgeInsets.symmetric(vertical: 12),
        children: [
          SectionCard(
            title: 'Brief',
            subtitle: [
              fmtDate(s.createdAt.toLocal()),
              if (s.consultant != null) 'konsultan ${s.consultant}',
              if (customer.phone != null) customer.phone!,
            ].join(', '),
            child: Column(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Text('“${s.brief}”', style: const TextStyle(fontSize: 18, fontStyle: FontStyle.italic)),
                if (s.suggestedFamilies.isNotEmpty) ...[
                  const SizedBox(height: 12),
                  Wrap(
                    spacing: 8,
                    runSpacing: 6,
                    children: [
                      for (final f in s.suggestedFamilies) FamilyBadge(code: f, name: c.familyByCode[f]?.name),
                    ],
                  ),
                ],
              ],
            ),
          ),
          const SizedBox(height: 12),
          SectionCard(
            title: 'Hasil mencium',
            subtitle: s.ratings.isEmpty
                ? 'Belum ada bahan yang dicium'
                : '${liked.length} disukai, ${disliked.length} tidak',
            trailing: TextButton.icon(
              onPressed: smell,
              icon: const Icon(Icons.air),
              label: Text(s.ratings.isEmpty ? 'Mulai' : 'Tambah'),
            ),
            child: s.ratings.isEmpty
                ? const Text(
                    'Ajak pelanggan mencium bahan dari famili yang dipilih, lalu catat suka/tidak dan nilainya.',
                    style: TextStyle(color: AppTheme.textSecondary),
                  )
                : Column(
                    children: [
                      for (final r in [...liked, ...disliked])
                        ListTile(
                          contentPadding: EdgeInsets.zero,
                          dense: true,
                          leading: Icon(
                            r.liked ? Icons.thumb_up_alt : Icons.thumb_down_alt_outlined,
                            color: r.liked ? AppTheme.brand : AppTheme.textMuted,
                          ),
                          title: Text(byId[r.materialId]?.name ?? 'Bahan #${r.materialId}'),
                          subtitle: blocked(r)
                              ? const Text('Dilarang, tidak dimasukkan ke formula baru')
                              : (r.note == null ? null : Text(r.note!)),
                          trailing: r.score == null
                              ? null
                              : Text('★' * r.score!, style: const TextStyle(color: AppTheme.star)),
                        ),
                    ],
                  ),
          ),
          const SizedBox(height: 12),
          SectionCard(
            title: 'Formula',
            subtitle: formulas.isEmpty ? 'Belum ada formula tersimpan' : '${formulas.length} tersimpan',
            trailing: FilledButton.tonalIcon(
              onPressed: formula,
              icon: const Icon(Icons.science_outlined),
              label: const Text('Susun'),
            ),
            child: formulas.isEmpty
                ? Text(
                    usable.isEmpty
                        ? 'Setelah mencium bahan, bahan yang disukai otomatis masuk ke formula.'
                        : '${usable.length} bahan yang disukai siap disusun menjadi formula.',
                    style: const TextStyle(color: AppTheme.textSecondary),
                  )
                : Column(
                    children: [
                      for (final f in formulas)
                        ListTile(
                          contentPadding: EdgeInsets.zero,
                          leading: const Icon(Icons.science_outlined, color: AppTheme.brand),
                          title: Text(f.name),
                          subtitle: Text(
                            '${f.components.where((x) => !x.isSolvent).length} bahan, '
                            '${fmtDate(f.createdAt.toLocal())}, engine ${f.engineVersion}',
                          ),
                          trailing: OutlinedButton(
                            onPressed: () async {
                              final order = await showCreateOrderDialog(
                                context,
                                customer: customer,
                                formulation: f,
                              );
                              if (order != null && context.mounted) {
                                showInfo(
                                  context,
                                  'Order #${order.id} dibuat',
                                  action: widget.onOpenOrders == null
                                      ? null
                                      : SnackBarAction(
                                          label: 'Lihat',
                                          onPressed: () {
                                            // back to the shell, then switch to the Order tab
                                            if (context.mounted) Navigator.of(context).pop();
                                            widget.onOpenOrders!();
                                          },
                                        ),
                                );
                              }
                            },
                            child: const Text('Buat order'),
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
