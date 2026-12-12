// Compound picker for the calculator: browse by ABC family, search by name,
// pick several at once.

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/compound.dart';
import 'package:material_ui/material_ui.dart';

/// Solvents are chosen in the solvent panel, never here.
const Set<String> calculatorSolventNames = {'Water', 'Ethanol', 'DPG'};

/// Rough note role from vapour pressure, as in the backend (notes.py).
String roleFromPsat(double psatPa) =>
    psatPa > 1 ? 'top' : (psatPa > 0.01 ? 'heart' : 'base');

/// Opens the picker. Returns the names chosen (in pick order), or null when
/// cancelled. [alreadySelected] are shown but cannot be picked again;
/// [maxNew] limits how many can be added in this round.
Future<List<String>?> showAbcCompoundPicker(
  BuildContext context, {
  required Set<String> alreadySelected,
  required int maxNew,
}) {
  return showDialog<List<String>>(
    context: context,
    builder: (_) => _AbcCompoundPicker(alreadySelected: alreadySelected, maxNew: maxNew),
  );
}

class _AbcCompoundPicker extends StatefulWidget {
  final Set<String> alreadySelected;
  final int maxNew;
  const _AbcCompoundPicker({required this.alreadySelected, required this.maxNew});

  @override
  State<_AbcCompoundPicker> createState() => _AbcCompoundPickerState();
}

class _AbcCompoundPickerState extends State<_AbcCompoundPicker> {
  final TextEditingController _search = TextEditingController();
  String? _family; // null = all families
  final List<String> _picked = [];

  // Read on every build: the catalogue can be refreshed from the server.
  List<Compound> get _fragrances =>
      compounds.where((c) => !calculatorSolventNames.contains(c.name)).toList();

  @override
  void dispose() {
    _search.dispose();
    super.dispose();
  }

  Map<String, int> get _familyCounts {
    final counts = <String, int>{};
    for (final c in _fragrances) {
      for (final letter in abcProfileOf(c.name).keys) {
        counts[letter] = (counts[letter] ?? 0) + 1;
      }
    }
    return counts;
  }

  List<Compound> get _visible {
    final q = _search.text.trim().toLowerCase();
    final list = _fragrances.where((c) {
      if (q.isNotEmpty && !c.name.toLowerCase().contains(q)) return false;
      if (_family != null && abcShare(c.name, _family!) <= 0) return false;
      return true;
    }).toList();
    list.sort((a, b) {
      if (_family != null) {
        final byShare = abcShare(b.name, _family!).compareTo(abcShare(a.name, _family!));
        if (byShare != 0) return byShare;
      }
      return a.name.toLowerCase().compareTo(b.name.toLowerCase());
    });
    return list;
  }

  void _toggle(String name) {
    setState(() {
      if (_picked.contains(name)) {
        _picked.remove(name);
      } else if (_picked.length < widget.maxNew) {
        _picked.add(name);
      }
    });
  }

  @override
  Widget build(BuildContext context) {
    final size = MediaQuery.sizeOf(context);
    final narrow = size.width < 600;
    final counts = _familyCounts;
    final visible = _visible;
    final full = _picked.length >= widget.maxNew;

    return Dialog(
      backgroundColor: AppTheme.bgSurface,
      insetPadding: EdgeInsets.symmetric(horizontal: narrow ? 12 : 40, vertical: narrow ? 16 : 32),
      shape: RoundedRectangleBorder(
        borderRadius: BorderRadius.circular(8),
        side: BorderSide(color: AppTheme.border),
      ),
      child: ConstrainedBox(
        constraints: BoxConstraints(maxWidth: 760, maxHeight: size.height * 0.88),
        child: Column(
          mainAxisSize: MainAxisSize.min,
          crossAxisAlignment: CrossAxisAlignment.stretch,
          children: [
            // Header
            Padding(
              padding: EdgeInsets.fromLTRB(20, 16, 8, 8),
              child: Row(
                children: [
                  Expanded(
                    child: Column(
                      crossAxisAlignment: CrossAxisAlignment.start,
                      children: [
                        Text(
                          'Tambah senyawa',
                          style: TextStyle(
                            fontFamily: AppTheme.fontSerif,
                            color: AppTheme.textPrimary,
                            fontSize: 18,
                          ),
                        ),
                        SizedBox(height: 2),
                        Text(
                          'Pilih famili aroma, lalu centang senyawa yang ingin dipakai.',
                          style: TextStyle(color: AppTheme.textSecondary, fontSize: 12),
                        ),
                      ],
                    ),
                  ),
                  IconButton(
                    tooltip: 'Tutup',
                    icon: Icon(Icons.close, color: AppTheme.textSecondary),
                    onPressed: () => Navigator.of(context).pop(),
                  ),
                ],
              ),
            ),

            // Search
            Padding(
              padding: EdgeInsets.symmetric(horizontal: 20),
              child: TextField(
                controller: _search,
                onChanged: (_) => setState(() {}),
                style: TextStyle(color: AppTheme.textPrimary, fontSize: 13),
                cursorColor: AppTheme.green400,
                decoration: InputDecoration(
                  isDense: true,
                  hintText: 'Cari nama senyawa…',
                  hintStyle: TextStyle(color: AppTheme.textMuted, fontSize: 13),
                  prefixIcon: Icon(Icons.search, color: AppTheme.textSecondary, size: 18),
                  suffixIcon:
                      _search.text.isEmpty
                          ? null
                          : IconButton(
                            tooltip: 'Hapus pencarian',
                            icon: Icon(Icons.clear, color: AppTheme.textSecondary, size: 16),
                            onPressed: () => setState(_search.clear),
                          ),
                  filled: true,
                  fillColor: AppTheme.bgCard,
                  contentPadding: EdgeInsets.symmetric(vertical: 10),
                  enabledBorder: OutlineInputBorder(
                    borderRadius: BorderRadius.circular(6),
                    borderSide: BorderSide(color: AppTheme.border),
                  ),
                  focusedBorder: OutlineInputBorder(
                    borderRadius: BorderRadius.circular(6),
                    borderSide: BorderSide(color: AppTheme.green600),
                  ),
                ),
              ),
            ),
            SizedBox(height: 12),

            // Family chips
            Padding(
              padding: EdgeInsets.symmetric(horizontal: 20),
              child: Wrap(
                spacing: 6,
                runSpacing: 6,
                children: [
                  _FamilyChip(
                    label: 'Semua',
                    count: _fragrances.length,
                    color: AppTheme.green400,
                    selected: _family == null,
                    onTap: () => setState(() => _family = null),
                  ),
                  for (final f in abcFamilies)
                    if ((counts[f.code] ?? 0) > 0)
                      _FamilyChip(
                        label: '${f.code} · ${f.name}',
                        count: counts[f.code]!,
                        color: f.color,
                        selected: _family == f.code,
                        tooltip: f.description,
                        onTap:
                            () => setState(
                              () => _family = _family == f.code ? null : f.code,
                            ),
                      ),
                ],
              ),
            ),
            if (_family != null)
              Padding(
                padding: EdgeInsets.fromLTRB(20, 10, 20, 0),
                child: Text(
                  'Diurutkan dari porsi ${abcFamily(_family!).name} terbesar. '
                  'Senyawa dengan sisi ${abcFamily(_family!).name} kecil tetap ikut tampil.',
                  style: TextStyle(color: AppTheme.textMuted, fontSize: 11),
                ),
              ),
            SizedBox(height: 10),
            Divider(color: AppTheme.border, height: 1),

            // List
            Flexible(
              child:
                  visible.isEmpty
                      ? Padding(
                        padding: EdgeInsets.all(32),
                        child: Center(
                          child: Text(
                            'Tidak ada senyawa yang cocok.',
                            style: TextStyle(color: AppTheme.textSecondary, fontSize: 13),
                          ),
                        ),
                      )
                      : ListView.separated(
                        shrinkWrap: true,
                        padding: EdgeInsets.symmetric(vertical: 4),
                        itemCount: visible.length,
                        separatorBuilder: (_, _) => Divider(color: AppTheme.border, height: 1),
                        itemBuilder: (_, i) {
                          final c = visible[i];
                          final taken = widget.alreadySelected.contains(c.name);
                          final picked = _picked.contains(c.name);
                          return _CompoundRow(
                            compound: c,
                            family: _family,
                            taken: taken,
                            picked: picked,
                            disabled: taken || (full && !picked),
                            onTap: () => _toggle(c.name),
                          );
                        },
                      ),
            ),

            // Footer
            Divider(color: AppTheme.border, height: 1),
            Padding(
              padding: EdgeInsets.fromLTRB(20, 10, 16, 12),
              child: Row(
                children: [
                  Expanded(
                    child: Text(
                      full
                          ? '${_picked.length} dipilih · batas tercapai'
                          : '${_picked.length} dipilih · sisa ${widget.maxNew - _picked.length}',
                      style: TextStyle(
                        color: full ? AppTheme.green200 : AppTheme.textSecondary,
                        fontSize: 12,
                      ),
                    ),
                  ),
                  TextButton(
                    onPressed: () => Navigator.of(context).pop(),
                    child: Text('Batal', style: TextStyle(color: AppTheme.textSecondary)),
                  ),
                  SizedBox(width: 8),
                  FilledButton.icon(
                    style: FilledButton.styleFrom(
                      backgroundColor: AppTheme.green800,
                      disabledBackgroundColor: AppTheme.bgCard,
                      foregroundColor: Colors.white,
                    ),
                    onPressed:
                        _picked.isEmpty
                            ? null
                            : () => Navigator.of(context).pop(List<String>.of(_picked)),
                    icon: Icon(Icons.add, size: 18),
                    label: Text(_picked.isEmpty ? 'Tambahkan' : 'Tambahkan (${_picked.length})'),
                  ),
                ],
              ),
            ),
          ],
        ),
      ),
    );
  }
}

class _FamilyChip extends StatelessWidget {
  final String label;
  final int count;
  final Color color;
  final bool selected;
  final String? tooltip;
  final VoidCallback onTap;

  const _FamilyChip({
    required this.label,
    required this.count,
    required this.color,
    required this.selected,
    required this.onTap,
    this.tooltip,
  });

  @override
  Widget build(BuildContext context) {
    final chip = Material(
      color: selected ? color.withValues(alpha: 0.22) : AppTheme.bgCard,
      shape: StadiumBorder(
        side: BorderSide(color: selected ? color : AppTheme.border),
      ),
      child: InkWell(
        customBorder: StadiumBorder(),
        onTap: onTap,
        child: Padding(
          padding: EdgeInsets.symmetric(horizontal: 10, vertical: 6),
          child: Row(
            mainAxisSize: MainAxisSize.min,
            children: [
              Container(
                width: 8,
                height: 8,
                decoration: BoxDecoration(color: color, shape: BoxShape.circle),
              ),
              SizedBox(width: 6),
              Text(
                label,
                style: TextStyle(
                  color: selected ? AppTheme.textPrimary : AppTheme.textSecondary,
                  fontSize: 12,
                  fontWeight: selected ? FontWeight.w600 : FontWeight.w400,
                ),
              ),
              SizedBox(width: 6),
              Text('$count', style: TextStyle(color: AppTheme.textMuted, fontSize: 11)),
            ],
          ),
        ),
      ),
    );
    return tooltip == null ? chip : Tooltip(message: tooltip!, child: chip);
  }
}

class _CompoundRow extends StatelessWidget {
  final Compound compound;
  final String? family;
  final bool taken;
  final bool picked;
  final bool disabled;
  final VoidCallback onTap;

  const _CompoundRow({
    required this.compound,
    required this.family,
    required this.taken,
    required this.picked,
    required this.disabled,
    required this.onTap,
  });

  @override
  Widget build(BuildContext context) {
    final main = mainAbcFamily(compound.name);
    final share = family == null ? null : abcShare(compound.name, family!);
    final role = roleFromPsat(compound.psat);
    return InkWell(
      onTap: disabled ? null : onTap,
      child: Opacity(
        opacity: disabled && !picked ? 0.45 : 1,
        child: Padding(
          padding: EdgeInsets.symmetric(horizontal: 12, vertical: 8),
          child: Row(
            children: [
              Checkbox(
                value: picked || taken,
                onChanged: disabled ? null : (_) => onTap(),
                activeColor: taken ? AppTheme.textMuted : AppTheme.green600,
                side: BorderSide(color: AppTheme.borderLight),
              ),
              if (main != null) ...[
                AbcLetterBadge(letter: main),
                SizedBox(width: 10),
              ],
              Expanded(
                child: Column(
                  crossAxisAlignment: CrossAxisAlignment.start,
                  children: [
                    Text(
                      compound.name,
                      style: TextStyle(color: AppTheme.textPrimary, fontSize: 13.5),
                      overflow: TextOverflow.ellipsis,
                    ),
                    SizedBox(height: 2),
                    Text(
                      taken
                          ? 'Sudah ada di formula'
                          : '${abcProfileLabel(compound.name)}  ·  $role note',
                      style: TextStyle(color: AppTheme.textSecondary, fontSize: 11),
                      overflow: TextOverflow.ellipsis,
                    ),
                  ],
                ),
              ),
              if (share != null) ...[
                SizedBox(width: 8),
                Container(
                  padding: EdgeInsets.symmetric(horizontal: 8, vertical: 3),
                  decoration: BoxDecoration(
                    color: abcFamily(family!).color.withValues(alpha: 0.18),
                    borderRadius: BorderRadius.circular(10),
                  ),
                  child: Text(
                    '$family ${share.round()}%',
                    style: TextStyle(color: AppTheme.textPrimary, fontSize: 11),
                  ),
                ),
              ],
            ],
          ),
        ),
      ),
    );
  }
}

/// Small coloured square with the ABC letter, used in lists.
class AbcLetterBadge extends StatelessWidget {
  final String letter;
  final double size;
  const AbcLetterBadge({super.key, required this.letter, this.size = 26});

  @override
  Widget build(BuildContext context) {
    final f = abcFamily(letter);
    return Tooltip(
      message: '${f.code} · ${f.name}: ${f.description}',
      child: Container(
        width: size,
        height: size,
        alignment: Alignment.center,
        decoration: BoxDecoration(
          color: f.color.withValues(alpha: 0.22),
          borderRadius: BorderRadius.circular(5),
          border: Border.all(color: f.color.withValues(alpha: 0.7)),
        ),
        child: Text(
          letter,
          style: TextStyle(
            color: AppTheme.textPrimary,
            fontWeight: FontWeight.w700,
            fontSize: size * 0.48,
          ),
        ),
      ),
    );
  }
}
