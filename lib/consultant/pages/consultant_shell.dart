import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../consultant_scope.dart';
import '../controller.dart';
import '../theme.dart';
import 'catalog_page.dart';
import 'orders_page.dart';
import 'sessions_page.dart';
import 'settings_page.dart';
import 'stats_page.dart';

/// Entry point of the consultant module: sessions, catalogue, orders and
/// settings. Bottom navigation on phones, a side rail on tablets/desktop.
class ConsultantShell extends StatefulWidget {
  const ConsultantShell({super.key, this.controller});

  /// Injected in tests; otherwise the shell creates and owns one.
  final ConsultantController? controller;

  @override
  State<ConsultantShell> createState() => _ConsultantShellState();
}

class _ConsultantShellState extends State<ConsultantShell> {
  late final ConsultantController _controller = widget.controller ?? ConsultantController();
  int _index = 0;

  static const _destinations = [
    (Icons.forum_outlined, Icons.forum, 'Sesi'),
    (Icons.local_florist_outlined, Icons.local_florist, 'Katalog'),
    (Icons.receipt_long_outlined, Icons.receipt_long, 'Order'),
    (Icons.insights_outlined, Icons.insights, 'Data'),
    (Icons.tune_outlined, Icons.tune, 'Pengaturan'),
  ];

  @override
  void initState() {
    super.initState();
    _start();
  }

  Future<void> _start() async {
    if (widget.controller == null) await _controller.loadSettings();
    if (!_controller.hasReferenceData) await _controller.loadReferenceData();
  }

  @override
  void dispose() {
    if (widget.controller == null) _controller.dispose();
    super.dispose();
  }

  void _select(int i) => setState(() => _index = i);

  @override
  Widget build(BuildContext context) {
    final size = windowSizeOf(context);
    final pages = [
      SessionsPage(onOpenOrders: () => _select(2)),
      const CatalogPage(),
      const OrdersPage(),
      const StatsPage(),
      const SettingsPage(),
    ];
    final body = IndexedStack(index: _index, children: pages);

    return ConsultantScope(
      controller: _controller,
      child: Theme(
        data: consultantTheme(),
        child: Builder(
          builder: (context) {
            if (size == WindowSize.compact) {
              return Scaffold(
                body: body,
                bottomNavigationBar: NavigationBar(
                  selectedIndex: _index,
                  onDestinationSelected: _select,
                  backgroundColor: AppTheme.bgSurface,
                  destinations: [
                    for (final d in _destinations)
                      NavigationDestination(icon: Icon(d.$1), selectedIcon: Icon(d.$2), label: d.$3),
                  ],
                ),
              );
            }
            return Scaffold(
              body: SafeArea(
                child: Row(
                  children: [
                    NavigationRail(
                      selectedIndex: _index,
                      onDestinationSelected: _select,
                      extended: MediaQuery.sizeOf(context).width >= 1200,
                      backgroundColor: AppTheme.bgSurface,
                      labelType: MediaQuery.sizeOf(context).width >= 1200
                          ? NavigationRailLabelType.none
                          : NavigationRailLabelType.all,
                      leading: Padding(
                        padding: const EdgeInsets.symmetric(vertical: 8),
                        child: IconButton(
                          tooltip: 'Kembali ke beranda',
                          icon: const Icon(Icons.arrow_back),
                          onPressed: () => Navigator.of(context).maybePop(),
                        ),
                      ),
                      destinations: [
                        for (final d in _destinations)
                          NavigationRailDestination(
                            icon: Icon(d.$1),
                            selectedIcon: Icon(d.$2),
                            label: Text(d.$3),
                          ),
                      ],
                    ),
                    const VerticalDivider(width: 1, color: AppTheme.border),
                    Expanded(child: body),
                  ],
                ),
              ),
            );
          },
        ),
      ),
    );
  }
}

/// App bar used by every tab: title, optional subtitle, back to the
/// welcome page on phones (the rail has its own back button).
class TabHeader extends StatelessWidget implements PreferredSizeWidget {
  const TabHeader({super.key, required this.title, this.subtitle, this.actions});

  final String title;
  final String? subtitle;
  final List<Widget>? actions;

  @override
  Size get preferredSize => Size.fromHeight(subtitle == null ? kToolbarHeight : 68);

  @override
  Widget build(BuildContext context) {
    final compact = windowSizeOf(context) == WindowSize.compact;
    return AppBar(
      backgroundColor: AppTheme.bg,
      surfaceTintColor: Colors.transparent,
      automaticallyImplyLeading: false,
      leading: compact && Navigator.of(context).canPop()
          ? IconButton(
              tooltip: 'Kembali ke beranda',
              icon: const Icon(Icons.arrow_back),
              onPressed: () => Navigator.of(context).maybePop(),
            )
          : null,
      toolbarHeight: preferredSize.height,
      titleSpacing: compact ? 4 : 24,
      title: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Text(title, style: const TextStyle(fontFamily: AppTheme.fontSerif, fontSize: 22)),
          if (subtitle != null)
            Text(
              subtitle!,
              style: const TextStyle(fontSize: 12, color: AppTheme.textSecondary),
            ),
        ],
      ),
      actions: actions,
    );
  }
}

/// Shown on tabs that need the catalogue while it loads or failed.
class ReferenceDataGate extends StatelessWidget {
  const ReferenceDataGate({super.key, required this.child});

  final Widget child;

  @override
  Widget build(BuildContext context) {
    final c = ConsultantScope.of(context);
    if (c.hasReferenceData) return child;
    if (c.loading) return const Center(child: CircularProgressIndicator());
    if (c.error != null) {
      return Center(
        child: Column(
          mainAxisSize: MainAxisSize.min,
          children: [
            Text(
              'Server: ${c.baseUrl}',
              style: const TextStyle(color: AppTheme.textSecondary, fontSize: 12),
            ),
            _Retry(message: c.error!.message, onRetry: c.loadReferenceData),
          ],
        ),
      );
    }
    return const SizedBox.shrink();
  }
}

class _Retry extends StatelessWidget {
  const _Retry({required this.message, required this.onRetry});

  final String message;
  final Future<void> Function() onRetry;

  @override
  Widget build(BuildContext context) {
    return Padding(
      padding: const EdgeInsets.all(24),
      child: Column(
        mainAxisSize: MainAxisSize.min,
        children: [
          const Icon(Icons.cloud_off_outlined, size: 44, color: Color(0xFFE57373)),
          const SizedBox(height: 12),
          ConstrainedBox(
            constraints: const BoxConstraints(maxWidth: 420),
            child: Text(message, textAlign: TextAlign.center),
          ),
          const SizedBox(height: 16),
          OutlinedButton.icon(
            onPressed: onRetry,
            icon: const Icon(Icons.refresh),
            label: const Text('Coba lagi'),
          ),
          const SizedBox(height: 8),
          const Text(
            'Alamat server bisa diubah di tab Pengaturan.',
            style: TextStyle(color: AppTheme.textSecondary, fontSize: 12),
          ),
        ],
      ),
    );
  }
}
