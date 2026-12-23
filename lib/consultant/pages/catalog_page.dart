import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/ifra_safety.dart' show isProhibitedMaterial;
import 'package:material_ui/material_ui.dart';

import '../api/models.dart';
import '../consultant_scope.dart';
import '../format.dart';
import '../theme.dart';
import '../widgets/common.dart';
import 'consultant_shell.dart';
import 'material_edit_page.dart';

/// Material catalogue: search, ABC family filter, and a detail sheet that
/// shows every value with its cited source.
class CatalogPage extends StatefulWidget {
  const CatalogPage({super.key});

  @override
  State<CatalogPage> createState() => _CatalogPageState();
}

class _CatalogPageState extends State<CatalogPage> {
  final _search = TextEditingController();
  String? _family;
  bool _showSolvents = false;

  @override
  void dispose() {
    _search.dispose();
    super.dispose();
  }

  @override
  Widget build(BuildContext context) {
    final c = ConsultantScope.of(context);
    return Scaffold(
      appBar: TabHeader(
        title: 'Katalog bahan',
        subtitle: c.hasReferenceData
            ? '${c.fragranceMaterials.length} bahan, ${c.families.length} famili ABC'
            : null,
        actions: [
          IconButton(
            tooltip: 'Muat ulang',
            onPressed: c.loading ? null : c.loadReferenceData,
            icon: const Icon(Icons.refresh),
          ),
          const SizedBox(width: 8),
        ],
      ),
      body: ReferenceDataGate(child: _body(context)),
    );
  }

  Widget _body(BuildContext context) {
    final c = ConsultantScope.of(context);
    final q = _search.text.trim().toLowerCase();
    final list = c.materials.where((m) {
      if (m.isSolvent != _showSolvents) return false;
      if (_family != null && m.familyShare(_family!) <= 0) return false;
      if (q.isEmpty) return true;
      return m.name.toLowerCase().contains(q) || (m.cas ?? '').contains(q);
    }).toList();
    // With a family chosen: largest share of that family first (secondary facets count too).
    if (_family != null) {
      list.sort((a, b) => b.familyShare(_family!).compareTo(a.familyShare(_family!)));
    }
    final usedFamilies = {for (final m in c.fragranceMaterials) ...m.abcShares.keys};
    final fam = _family == null ? null : c.familyByCode[_family];
    final wide = windowSizeOf(context) != WindowSize.compact;

    return PageFrame(
      child: CustomScrollView(
        slivers: [
          SliverToBoxAdapter(
            child: Padding(
              padding: const EdgeInsets.only(top: 8, bottom: 12),
              child: Column(
                crossAxisAlignment: CrossAxisAlignment.stretch,
                children: [
                  Row(
                    children: [
                      Expanded(
                        child: TextField(
                    controller: _search,
                    onChanged: (_) => setState(() {}),
                    decoration: InputDecoration(
                      prefixIcon: const Icon(Icons.search),
                      hintText: 'Cari nama atau CAS',
                      filled: true,
                      fillColor: AppTheme.bgCard,
                      border: OutlineInputBorder(
                        borderRadius: BorderRadius.circular(AppTheme.radius),
                        borderSide: BorderSide.none,
                      ),
                      suffixIcon: _search.text.isEmpty
                          ? null
                          : IconButton(
                              tooltip: 'Hapus pencarian',
                              icon: const Icon(Icons.close),
                              onPressed: () => setState(_search.clear),
                            ),
                    ),
                  ),
                      ),
                      const SizedBox(width: 8),
                      _AddMaterialButton(wide: wide),
                    ],
                  ),
                  const SizedBox(height: 12),
                  SizedBox(
                    height: 40,
                    child: ListView(
                      scrollDirection: Axis.horizontal,
                      children: [
                        Padding(
                          padding: const EdgeInsets.only(right: 8),
                          child: FilterChip(
                            label: const Text('Pelarut'),
                            avatar: const Icon(Icons.water_drop_outlined, size: 16),
                            selected: _showSolvents,
                            onSelected: (v) => setState(() {
                              _showSolvents = v;
                              _family = null;
                            }),
                          ),
                        ),
                        if (!_showSolvents)
                          for (final f in c.families.where((f) => usedFamilies.contains(f.code)))
                            Padding(
                              padding: const EdgeInsets.only(right: 8),
                              child: ChoiceChip(
                                label: Text('${f.code} ${f.name}'),
                                selected: _family == f.code,
                                selectedColor: familyColor(f.code).withValues(alpha: 0.25),
                                onSelected: (v) => setState(() => _family = v ? f.code : null),
                              ),
                            ),
                      ],
                    ),
                  ),
                  if (fam != null) ...[
                    const SizedBox(height: 12),
                    _FamilyNote(family: fam),
                  ],
                ],
              ),
            ),
          ),
          if (list.isEmpty)
            const SliverFillRemaining(
              hasScrollBody: false,
              child: MessagePanel(
                icon: Icons.search_off,
                title: 'Tidak ada bahan yang cocok',
                message: 'Coba kata kunci lain atau hapus filter famili.',
              ),
            )
          else if (wide)
            SliverGrid(
              gridDelegate: const SliverGridDelegateWithMaxCrossAxisExtent(
                maxCrossAxisExtent: 360,
                mainAxisExtent: 112,
                mainAxisSpacing: 10,
                crossAxisSpacing: 10,
              ),
              delegate: SliverChildBuilderDelegate(
                (context, i) => MaterialTile(material: list[i]),
                childCount: list.length,
              ),
            )
          else
            SliverList.separated(
              itemCount: list.length,
              separatorBuilder: (_, _) => const SizedBox(height: 8),
              itemBuilder: (context, i) => MaterialTile(material: list[i]),
            ),
          const SliverToBoxAdapter(child: SizedBox(height: 24)),
        ],
      ),
    );
  }
}

class _FamilyNote extends StatelessWidget {
  const _FamilyNote({required this.family});

  final AbcFamily family;

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: const EdgeInsets.all(12),
      decoration: BoxDecoration(
        color: familyColor(family.code).withValues(alpha: 0.08),
        borderRadius: BorderRadius.circular(AppTheme.radius),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Text(family.description, style: const TextStyle(height: 1.35)),
          const SizedBox(height: 6),
          Text(
            'Sumber: ${family.source}',
            style: const TextStyle(fontSize: 12.5, color: AppTheme.textSecondary),
          ),
        ],
      ),
    );
  }
}

/// Card for one material; tap opens the detail sheet. [trailing] replaces
/// the default chevron (used by pickers).
class MaterialTile extends StatelessWidget {
  const MaterialTile({super.key, required this.material, this.trailing, this.onTap});

  final Ingredient material;
  final Widget? trailing;
  final VoidCallback? onTap;

  @override
  Widget build(BuildContext context) {
    final m = material;
    final fam = ConsultantScope.of(context).familyByCode[m.abcFamily];
    return Material(
      color: AppTheme.bgCard,
      borderRadius: BorderRadius.circular(AppTheme.radius),
      child: InkWell(
        borderRadius: BorderRadius.circular(AppTheme.radius),
        onTap: onTap ?? () => showMaterialDetail(context, m),
        child: Padding(
          padding: const EdgeInsets.fromLTRB(14, 12, 8, 12),
          child: Row(
            children: [
              FamilyBadge(code: m.abcFamily, name: null),
              const SizedBox(width: 12),
              Expanded(
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  mainAxisAlignment: MainAxisAlignment.center,
                  children: [
                    Text(
                      m.name,
                      maxLines: 1,
                      overflow: TextOverflow.ellipsis,
                      style: const TextStyle(fontWeight: FontWeight.w600, fontSize: 15),
                    ),
                    if (fam != null)
                      Text(
                        fam.name,
                        maxLines: 1,
                        overflow: TextOverflow.ellipsis,
                        style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13),
                      ),
                    const SizedBox(height: 6),
                    Wrap(
                      spacing: 6,
                      runSpacing: 4,
                      crossAxisAlignment: WrapCrossAlignment.center,
                      children: [
                        if (!m.isSolvent) RoleChip(role: m.effectiveRole, auto: m.noteRole == null),
                        if (m.isSolid) const _MiniTag(icon: Icons.grain, text: 'Padat'),
                        if (isProhibitedMaterial(cas: m.cas, name: m.name))
                          const _MiniTag(icon: Icons.block, text: 'Dilarang'),
                        if (!m.inStock) const _MiniTag(icon: Icons.remove_shopping_cart_outlined, text: 'Habis'),
                      ],
                    ),
                  ],
                ),
              ),
              trailing ?? const Icon(Icons.chevron_right, color: AppTheme.textMuted),
            ],
          ),
        ),
      ),
    );
  }
}

class _MiniTag extends StatelessWidget {
  const _MiniTag({required this.icon, required this.text});

  final IconData icon;
  final String text;

  @override
  Widget build(BuildContext context) {
    return Row(
      mainAxisSize: MainAxisSize.min,
      children: [
        Icon(icon, size: 13, color: AppTheme.textSecondary),
        const SizedBox(width: 3),
        Text(text, style: const TextStyle(fontSize: 13, color: AppTheme.textSecondary)),
      ],
    );
  }
}

Future<void> showMaterialDetail(BuildContext context, Ingredient m) {
  final host = context;
  final fam = ConsultantScope.read(context).familyByCode[m.abcFamily];
  return showModalBottomSheet<void>(
    context: context,
    isScrollControlled: true,
    useSafeArea: true,
    showDragHandle: true,
    backgroundColor: AppTheme.bgSurface,
    constraints: const BoxConstraints(maxWidth: 640),
    builder: (context) => DraggableScrollableSheet(
      expand: false,
      initialChildSize: 0.7,
      maxChildSize: 0.95,
      builder: (context, scroll) => ListView(
        controller: scroll,
        padding: const EdgeInsets.fromLTRB(20, 0, 20, 24),
        children: [
          Row(
            children: [
              Expanded(
                child: Text(
                  m.name,
                  style: const TextStyle(fontSize: 24, fontWeight: FontWeight.w600),
                ),
              ),
              if (m.verified)
                const Tooltip(
                  message: 'Psat dan ambang bau dari referensi yang dikutip',
                  child: Icon(Icons.verified_outlined, color: AppTheme.brand),
                ),
            ],
          ),
          const SizedBox(height: 8),
          Wrap(
            spacing: 8,
            runSpacing: 6,
            children: [
              if (m.abcFamily != null) FamilyBadge(code: m.abcFamily, name: fam?.name),
              if (!m.isSolvent) RoleChip(role: m.effectiveRole, auto: m.noteRole == null),
            ],
          ),
          const SizedBox(height: 12),
          Align(
            alignment: Alignment.centerLeft,
            child: OutlinedButton.icon(
              onPressed: () async {
                Navigator.of(context).pop();
                final saved = await openMaterialEditor(host, m);
                if (saved != null && host.mounted) showInfo(host, 'Data ${saved.name} disimpan');
              },
              icon: const Icon(Icons.edit_outlined, size: 18),
              label: const Text('Edit data'),
            ),
          ),
          const SizedBox(height: 8),
          _Prop('CAS', m.cas ?? '—', m.sources['cas']),
          _Prop('Wujud (25 °C)', switch (m.physicalState) {
            'solid' => 'Padat, ditimbang',
            'liquid' => 'Cair',
            _ => '—',
          }, m.sources['physical_state']),
          _Prop('Densitas', m.densityGMl == null ? '—' : '${fmtNum(m.densityGMl!, digits: 3)} g/mL', m.sources['density_g_ml']),
          _Prop('Massa molar', '${fmtNum(m.mw)} g/mol', m.sources['mw']),
          _Prop('Tekanan uap (Psat)', '${fmtOv(m.psatPa)} Pa', m.sources['psat_pa']),
          _Prop('Ambang bau', '${m.odorThresholdGM3.toStringAsExponential(2)} g/m³', m.sources['odor_threshold_g_m3']),
          if (m.abcFamily != null) _Prop('Famili ABC', '${m.abcFamily} ${fam?.name ?? ''}', m.sources['abc_family']),
          if (m.abcShares.isNotEmpty) _Prop('Profil aroma ABC', m.profileLabel, m.sources['abc_profile']),
          if (m.notes != null && m.notes!.isNotEmpty) _Prop('Catatan', m.notes!, null),
        ],
      ),
    ),
  );
}

class _Prop extends StatelessWidget {
  const _Prop(this.label, this.value, this.source);

  final String label;
  final String value;
  final String? source;

  @override
  Widget build(BuildContext context) {
    return Padding(
      padding: const EdgeInsets.symmetric(vertical: 8),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Row(
            crossAxisAlignment: CrossAxisAlignment.start,
            children: [
              SizedBox(
                width: 150,
                child: Text(label, style: const TextStyle(color: AppTheme.textSecondary)),
              ),
              Expanded(child: SelectableText(value, style: const TextStyle(fontWeight: FontWeight.w600))),
            ],
          ),
          if (source != null && source!.isNotEmpty)
            Padding(
              padding: const EdgeInsets.only(left: 150, top: 2),
              child: SelectableText(
                source!,
                style: const TextStyle(fontSize: 12.5, color: AppTheme.textMuted, height: 1.3),
              ),
            ),
        ],
      ),
    );
  }
}

/// Opens the form for a new material; reports when it was added.
class _AddMaterialButton extends StatelessWidget {
  const _AddMaterialButton({required this.wide});

  final bool wide;

  Future<void> _add(BuildContext context) async {
    final created = await openMaterialCreator(context);
    if (created != null && context.mounted) showInfo(context, 'Bahan ${created.name} ditambahkan');
  }

  @override
  Widget build(BuildContext context) {
    if (wide) {
      return FilledButton.icon(
        key: const Key('catalog-add'),
        onPressed: () => _add(context),
        icon: const Icon(Icons.add),
        label: const Text('Tambah bahan'),
        style: FilledButton.styleFrom(minimumSize: const Size(0, 52)),
      );
    }
    return IconButton.filled(
      key: const Key('catalog-add'),
      tooltip: 'Tambah bahan',
      onPressed: () => _add(context),
      icon: const Icon(Icons.add),
    );
  }
}
