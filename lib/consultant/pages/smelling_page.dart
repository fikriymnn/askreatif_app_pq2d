import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/api_client.dart';
import '../api/models.dart';
import '../consultant_scope.dart';
import '../navigation.dart';
import '../theme.dart';
import '../widgets/common.dart';
import 'catalog_page.dart';
import 'formula_page.dart';

/// Step 2: the customer smells materials from the chosen families; the
/// consultant records like / dislike and a 1–5 score.
class SmellingPage extends StatefulWidget {
  const SmellingPage({super.key, required this.session});

  final Consultation session;

  @override
  State<SmellingPage> createState() => _SmellingPageState();
}

class _Mark {
  _Mark({this.liked, this.score});
  bool? liked;
  int? score;
}

class _SmellingPageState extends State<SmellingPage> {
  final Map<int, _Mark> _marks = {};
  final Set<int> _extra = {};
  late final Map<int, Rating> _previous = {for (final r in widget.session.ratings) r.materialId: r};
  bool _saving = false;

  /// How earlier customers rated each material (phase 4). Empty until loaded
  /// or when the server is unreachable; the page works without it.
  Map<int, MaterialRank> _history = const {};

  @override
  void initState() {
    super.initState();
    for (final r in widget.session.ratings) {
      _marks[r.materialId] = _Mark(liked: r.liked, score: r.score);
    }
    _loadHistory();
  }

  Future<void> _loadHistory() async {
    try {
      final ranks = await ConsultantScope.read(context).api.suggestMaterials();
      if (mounted) setState(() => _history = {for (final r in ranks) r.materialId: r});
    } on ApiException {
      // ordering by history is optional
    }
  }

  _Mark _mark(int id) => _marks.putIfAbsent(id, _Mark.new);

  /// Only new or changed marks are sent (the API appends ratings).
  List<Rating> get _changes => [
        for (final e in _marks.entries)
          if (e.value.liked != null &&
              (_previous[e.key]?.liked != e.value.liked || _previous[e.key]?.score != e.value.score))
            Rating(materialId: e.key, liked: e.value.liked!, score: e.value.score),
      ];

  List<int> get _likedIds {
    final ok = {for (final m in ConsultantScope.read(context).selectableMaterials) m.id};
    final liked = _marks.entries.where((e) => e.value.liked == true && ok.contains(e.key)).toList()
      ..sort((a, b) => (b.value.score ?? 0).compareTo(a.value.score ?? 0));
    return [for (final e in liked) e.key];
  }

  Future<void> _save({required bool toFormula}) async {
    final api = ConsultantScope.read(context).api;
    setState(() => _saving = true);
    try {
      final changes = _changes;
      if (changes.isNotEmpty) await api.addRatings(widget.session.id, changes);
      if (!mounted) return;
      if (toFormula) {
        await replaceConsultant<void>(
          context,
          FormulaPage(session: widget.session, initialMaterialIds: _likedIds),
        );
      } else {
        Navigator.of(context).pop();
      }
    } on ApiException catch (e) {
      if (mounted) showError(context, e);
    } finally {
      if (mounted) setState(() => _saving = false);
    }
  }

  Future<void> _addFromCatalog() async {
    final c = ConsultantScope.read(context);
    final picked = await pickMaterials(
      context,
      exclude: {..._visibleIds(c.selectableMaterials)},
      title: 'Tambah bahan untuk dicium',
    );
    if (picked.isNotEmpty) setState(() => _extra.addAll(picked));
  }

  Set<int> _visibleIds(List<Ingredient> all) => {
        for (final m in all)
          if (widget.session.suggestedFamilies.contains(m.abcFamily) ||
              _extra.contains(m.id) ||
              _previous.containsKey(m.id))
            m.id,
      };

  @override
  Widget build(BuildContext context) {
    final c = ConsultantScope.of(context);
    final visible = _visibleIds(c.selectableMaterials);
    final mats = c.selectableMaterials.where((m) => visible.contains(m.id)).toList();
    final groups = <String, List<Ingredient>>{};
    for (final m in mats) {
      groups.putIfAbsent(m.abcFamily ?? '?', () => []).add(m);
    }
    // Most-liked first within each family; unrated materials keep A–Z order.
    for (final list in groups.values) {
      list.sort((a, b) {
        final ra = _history[a.id]?.rank ?? 0.5;
        final rb = _history[b.id]?.rank ?? 0.5;
        return ra != rb ? rb.compareTo(ra) : a.name.compareTo(b.name);
      });
    }
    final order = [
      ...widget.session.suggestedFamilies.where(groups.containsKey),
      ...(groups.keys.where((k) => !widget.session.suggestedFamilies.contains(k)).toList()..sort()),
    ];
    final likedCount = _likedIds.length;
    final wide = windowSizeOf(context) != WindowSize.compact;

    return Scaffold(
      appBar: AppBar(
        backgroundColor: AppTheme.bg,
        title: const Text('Cium bahan'),
        actions: [
          TextButton.icon(
            onPressed: _addFromCatalog,
            icon: const Icon(Icons.add),
            label: const Text('Bahan lain'),
          ),
          const SizedBox(width: 8),
        ],
      ),
      body: PageFrame(
        child: CustomScrollView(
          slivers: [
            SliverToBoxAdapter(
              child: Padding(
                padding: const EdgeInsets.symmetric(vertical: 12),
                child: NoticeBox(
                  icon: Icons.format_quote,
                  color: AppTheme.brand,
                  text: '“${widget.session.brief}”. Cium satu per satu di blotter, '
                      'catat suka/tidak dan beri nilai. Bahan yang disukai otomatis masuk formula.',
                ),
              ),
            ),
            if (mats.isEmpty)
              SliverFillRemaining(
                hasScrollBody: false,
                child: MessagePanel(
                  icon: Icons.local_florist_outlined,
                  title: 'Belum ada bahan',
                  message: 'Famili yang dipilih belum punya bahan di katalog. Tambahkan bahan lain.',
                  action: OutlinedButton.icon(
                    onPressed: _addFromCatalog,
                    icon: const Icon(Icons.add),
                    label: const Text('Pilih dari katalog'),
                  ),
                ),
              ),
            for (final code in order) ...[
              SliverToBoxAdapter(
                child: Padding(
                  padding: const EdgeInsets.only(top: 8, bottom: 8),
                  child: Row(
                    children: [
                      FamilyBadge(code: code, name: c.familyByCode[code]?.name),
                      const SizedBox(width: 8),
                      Text(
                        '${groups[code]!.length} bahan',
                        style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13),
                      ),
                    ],
                  ),
                ),
              ),
              SliverGrid(
                gridDelegate: SliverGridDelegateWithMaxCrossAxisExtent(
                  maxCrossAxisExtent: wide ? 420 : 640,
                  mainAxisExtent: 132,
                  mainAxisSpacing: 10,
                  crossAxisSpacing: 10,
                ),
                delegate: SliverChildBuilderDelegate(
                  (context, i) {
                    final m = groups[code]![i];
                    final mark = _mark(m.id);
                    return _SmellCard(
                      material: m,
                      history: _history[m.id],
                      liked: mark.liked,
                      score: mark.score,
                      onLiked: (v) => setState(() {
                        mark.liked = mark.liked == v ? null : v;
                        if (mark.liked == null) mark.score = null;
                      }),
                      onScore: (v) => setState(() {
                        mark.score = v;
                        if (v != null) mark.liked ??= v >= 3;
                      }),
                    );
                  },
                  childCount: groups[code]!.length,
                ),
              ),
            ],
            const SliverToBoxAdapter(child: SizedBox(height: 24)),
          ],
        ),
      ),
      bottomNavigationBar: SafeArea(
        child: Container(
          decoration: const BoxDecoration(
            color: AppTheme.bgSurface,
            border: Border(top: BorderSide(color: AppTheme.border)),
          ),
          padding: const EdgeInsets.fromLTRB(16, 10, 16, 10),
          child: Row(
            children: [
              Expanded(
                child: Text(
                  likedCount == 0 ? 'Belum ada yang disukai' : '$likedCount bahan disukai',
                  style: const TextStyle(fontWeight: FontWeight.w600),
                ),
              ),
              TextButton(
                onPressed: _saving ? null : () => _save(toFormula: false),
                child: const Text('Simpan'),
              ),
              const SizedBox(width: 8),
              FilledButton.icon(
                onPressed: _saving || likedCount < 2 ? null : () => _save(toFormula: true),
                icon: _saving
                    ? const SizedBox.square(dimension: 18, child: CircularProgressIndicator(strokeWidth: 2))
                    : const Icon(Icons.science_outlined),
                label: Text(likedCount < 2 ? 'Min. 2 bahan' : 'Susun formula'),
              ),
            ],
          ),
        ),
      ),
    );
  }
}

class _SmellCard extends StatelessWidget {
  const _SmellCard({
    required this.material,
    this.history,
    required this.liked,
    required this.score,
    required this.onLiked,
    required this.onScore,
  });

  final Ingredient material;
  final MaterialRank? history;
  final bool? liked;
  final int? score;
  final ValueChanged<bool> onLiked;
  final ValueChanged<int?> onScore;

  @override
  Widget build(BuildContext context) {
    final border = switch (liked) {
      true => AppTheme.brand,
      false => AppTheme.textMuted,
      null => AppTheme.border,
    };
    return AnimatedContainer(
      duration: const Duration(milliseconds: 180),
      decoration: BoxDecoration(
        color: liked == true ? AppTheme.brandTint.withValues(alpha: 0.35) : AppTheme.bgCard,
        borderRadius: BorderRadius.circular(AppTheme.radius),
        border: Border.all(color: border, width: liked == null ? 1 : 1.5),
      ),
      padding: const EdgeInsets.fromLTRB(14, 10, 8, 8),
      // transparent Material so star/thumb ink shows above the card colour
      child: Material(
        type: MaterialType.transparency,
        child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Row(
            children: [
              Expanded(
                child: Text(
                  material.name,
                  maxLines: 1,
                  overflow: TextOverflow.ellipsis,
                  style: const TextStyle(fontWeight: FontWeight.w600, fontSize: 15),
                ),
              ),
              IconButton(
                tooltip: 'Detail bahan',
                visualDensity: VisualDensity.compact,
                icon: const Icon(Icons.info_outline, size: 20, color: AppTheme.textSecondary),
                onPressed: () => showMaterialDetail(context, material),
              ),
            ],
          ),
          Row(
            children: [
              RoleChip(role: material.effectiveRole, auto: material.noteRole == null),
              if (history != null && history!.rated > 0) ...[
                const SizedBox(width: 8),
                Flexible(
                  child: Text(
                    'disukai ${history!.liked} dari ${history!.rated} sesi',
                    maxLines: 1,
                    overflow: TextOverflow.ellipsis,
                    style: const TextStyle(fontSize: 12.5, color: AppTheme.textSecondary),
                  ),
                ),
              ],
            ],
          ),
          const Spacer(),
          Row(
            children: [
              StarRating(value: score, onChanged: onScore, size: 24),
              const Spacer(),
              _ToggleIcon(
                icon: Icons.thumb_down_alt_outlined,
                activeIcon: Icons.thumb_down_alt,
                tooltip: 'Tidak suka',
                active: liked == false,
                color: AppTheme.textSecondary,
                onTap: () => onLiked(false),
              ),
              _ToggleIcon(
                icon: Icons.thumb_up_alt_outlined,
                activeIcon: Icons.thumb_up_alt,
                tooltip: 'Suka',
                active: liked == true,
                color: AppTheme.brand,
                onTap: () => onLiked(true),
              ),
            ],
          ),
        ],
        ),
      ),
    );
  }
}

class _ToggleIcon extends StatelessWidget {
  const _ToggleIcon({
    required this.icon,
    required this.activeIcon,
    required this.tooltip,
    required this.active,
    required this.color,
    required this.onTap,
  });

  final IconData icon;
  final IconData activeIcon;
  final String tooltip;
  final bool active;
  final Color color;
  final VoidCallback onTap;

  @override
  Widget build(BuildContext context) {
    return IconButton(
      tooltip: tooltip,
      isSelected: active,
      onPressed: onTap,
      icon: Icon(icon, color: AppTheme.textSecondary),
      selectedIcon: Icon(activeIcon, color: color),
    );
  }
}

/// Multi-select picker over the catalogue (fragrance materials that may be used).
Future<Set<int>> pickMaterials(
  BuildContext context, {
  Set<int> exclude = const {},
  String title = 'Pilih bahan',
}) async {
  final c = ConsultantScope.read(context);
  final selected = <int>{};
  var query = '';
  String? family; // ABC letter, null = all
  final families = {for (final m in c.selectableMaterials) ...m.abcShares.keys};
  final result = await showModalBottomSheet<Set<int>>(
    context: context,
    isScrollControlled: true,
    useSafeArea: true,
    showDragHandle: true,
    backgroundColor: AppTheme.bgSurface,
    constraints: const BoxConstraints(maxWidth: 640),
    // The sheet is a route of its own, outside the page's scope; the tiles need it.
    builder: (context) => ConsultantScope(
      controller: c,
      child: StatefulBuilder(
      builder: (context, setSheet) => DraggableScrollableSheet(
        expand: false,
        initialChildSize: 0.85,
        maxChildSize: 0.95,
        builder: (context, scroll) {
          final q = query.toLowerCase();
          final list = c.selectableMaterials
              .where((m) =>
                  !exclude.contains(m.id) &&
                  (q.isEmpty || m.name.toLowerCase().contains(q)) &&
                  (family == null || m.familyShare(family!) > 0))
              .toList();
          if (family != null) {
            list.sort((a, b) => b.familyShare(family!).compareTo(a.familyShare(family!)));
          }
          return Column(
            children: [
              Padding(
                padding: const EdgeInsets.fromLTRB(16, 0, 16, 8),
                child: Row(
                  children: [
                    Expanded(child: Text(title, style: Theme.of(context).textTheme.titleMedium)),
                    FilledButton(
                      onPressed: selected.isEmpty ? null : () => Navigator.of(context).pop(selected),
                      child: Text(selected.isEmpty ? 'Tambah' : 'Tambah ${selected.length}'),
                    ),
                  ],
                ),
              ),
              Padding(
                padding: const EdgeInsets.fromLTRB(16, 0, 16, 8),
                child: TextField(
                  autofocus: windowSizeOf(context) != WindowSize.compact,
                  onChanged: (v) => setSheet(() => query = v),
                  decoration: const InputDecoration(
                    prefixIcon: Icon(Icons.search),
                    hintText: 'Cari bahan',
                    border: OutlineInputBorder(),
                  ),
                ),
              ),
              SizedBox(
                height: 40,
                child: ListView(
                  scrollDirection: Axis.horizontal,
                  padding: const EdgeInsets.fromLTRB(16, 0, 16, 8),
                  children: [
                    Padding(
                      padding: const EdgeInsets.only(right: 8),
                      child: ChoiceChip(
                        label: const Text('Semua famili'),
                        selected: family == null,
                        onSelected: (_) => setSheet(() => family = null),
                      ),
                    ),
                    for (final f in c.families.where((f) => families.contains(f.code)))
                      Padding(
                        padding: const EdgeInsets.only(right: 8),
                        child: ChoiceChip(
                          label: Text('${f.code} ${f.name}'),
                          selected: family == f.code,
                          selectedColor: familyColor(f.code).withValues(alpha: 0.25),
                          onSelected: (v) => setSheet(() => family = v ? f.code : null),
                        ),
                      ),
                  ],
                ),
              ),
              Expanded(
                child: ListView.separated(
                  controller: scroll,
                  padding: const EdgeInsets.fromLTRB(16, 0, 16, 16),
                  itemCount: list.length,
                  separatorBuilder: (_, _) => const SizedBox(height: 6),
                  itemBuilder: (context, i) {
                    final m = list[i];
                    final on = selected.contains(m.id);
                    void toggle() => setSheet(() => on ? selected.remove(m.id) : selected.add(m.id));
                    return MaterialTile(
                      material: m,
                      onTap: toggle,
                      trailing: Checkbox(value: on, onChanged: (_) => toggle()),
                    );
                  },
                ),
              ),
            ],
          );
        },
      ),
      ),
    ),
  );
  return result ?? const {};
}
