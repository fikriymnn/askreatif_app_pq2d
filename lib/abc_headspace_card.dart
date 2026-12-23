// "Profil aroma ABC": what share of the headspace each ABC family has, and
// how that shifts while the perfume dries down. Used by the calculator and by
// consultant mode, so all colours come in through [AbcHeadspaceStyle].

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

/// One moment in time: a label ("0 menit", "1 jam") and letter → %.
class AbcHeadspaceFrame {
  final String label;
  final Map<String, double> shares;
  const AbcHeadspaceFrame(this.label, this.shares);
}

class AbcHeadspaceStyle {
  final Color surface;
  final Color border;
  final Color text;
  final Color muted;
  final Color track;
  final Color accent;
  const AbcHeadspaceStyle({
    required this.surface,
    required this.border,
    required this.text,
    required this.muted,
    required this.track,
    required this.accent,
  });

  factory AbcHeadspaceStyle.of(BuildContext context) {
    final cs = Theme.of(context).colorScheme;
    return AbcHeadspaceStyle(
      surface: cs.surface,
      border: cs.outlineVariant,
      text: cs.onSurface,
      muted: cs.onSurfaceVariant,
      track: cs.surfaceContainerHighest,
      accent: cs.primary,
    );
  }
}

class AbcHeadspaceCard extends StatefulWidget {
  final List<AbcHeadspaceFrame> frames;
  final AbcHeadspaceStyle? style;
  final String title;
  final String? subtitle;

  /// Families below this share are folded into "lainnya".
  final double minShare;
  final double borderRadius;

  const AbcHeadspaceCard({
    super.key,
    required this.frames,
    this.style,
    this.title = 'Profil aroma ABC',
    this.subtitle,
    this.minShare = 2,
    this.borderRadius = 8,
  });

  @override
  State<AbcHeadspaceCard> createState() => _AbcHeadspaceCardState();
}

class _AbcHeadspaceCardState extends State<AbcHeadspaceCard> {
  int _index = 0;

  @override
  void didUpdateWidget(covariant AbcHeadspaceCard old) {
    super.didUpdateWidget(old);
    if (_index >= widget.frames.length) _index = 0;
  }

  @override
  Widget build(BuildContext context) {
    final st = widget.style ?? AbcHeadspaceStyle.of(context);
    final frames = widget.frames.where((f) => f.shares.isNotEmpty).toList();
    if (frames.isEmpty) return const SizedBox.shrink();
    final i = _index.clamp(0, frames.length - 1);
    final frame = frames[i];

    final main = <MapEntry<String, double>>[];
    double rest = 0;
    for (final e in frame.shares.entries) {
      if (e.value >= widget.minShare) {
        main.add(e);
      } else {
        rest += e.value;
      }
    }

    return Container(
      padding: const EdgeInsets.all(20),
      decoration: BoxDecoration(
        color: st.surface,
        borderRadius: BorderRadius.circular(widget.borderRadius),
        border: Border.all(color: st.border),
      ),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Text(
            widget.title,
            style: TextStyle(color: st.text, fontSize: 18, fontWeight: FontWeight.w600),
          ),
          const SizedBox(height: 2),
          Text(
            widget.subtitle ??
                'Porsi tiap famili di udara di atas parfum, ditimbang dengan odour value. '
                    'Pelarut tidak dihitung.',
            style: TextStyle(color: st.muted, fontSize: 13, height: 1.45),
          ),
          const SizedBox(height: 14),
          if (frames.length > 1) ...[
            _TimePicker(
              frames: frames,
              index: i,
              style: st,
              onChanged: (v) => setState(() => _index = v),
            ),
            const SizedBox(height: 14),
          ],
          // Stacked bar
          ClipRRect(
            borderRadius: BorderRadius.zero,
            child: SizedBox(
              height: 34,
              child: Row(
                children: [
                  for (final e in main)
                    Expanded(
                      flex: (e.value * 10).round().clamp(1, 1000),
                      child: Tooltip(
                        message: '${abcFamily(e.key).name}: ${e.value.toStringAsFixed(1)} %',
                        child: AnimatedContainer(
                          duration: const Duration(milliseconds: 250),
                          color: abcFamily(e.key).color,
                          alignment: Alignment.center,
                          child:
                              e.value >= 8
                                  ? Text(
                                    e.key,
                                    style: TextStyle(
                                      color: abcFamily(e.key).color.computeLuminance() < 0.2
                                          ? Colors.white
                                          : AppTheme.textPrimary,
                                      fontSize: 13,
                                      fontWeight: FontWeight.w700,
                                    ),
                                  )
                                  : null,
                        ),
                      ),
                    ),
                  if (rest > 0.5)
                    Expanded(
                      flex: (rest * 10).round().clamp(1, 1000),
                      child: Container(color: st.track),
                    ),
                ],
              ),
            ),
          ),
          const SizedBox(height: 14),
          // Legend rows
          for (final e in main)
            _LegendRow(letter: e.key, share: e.value, style: st),
          if (rest > 0.5)
            Padding(
              padding: const EdgeInsets.only(top: 4),
              child: Text(
                'Famili lain di bawah ${widget.minShare.toStringAsFixed(0)} %: ${rest.toStringAsFixed(1)} %',
                style: TextStyle(color: st.muted, fontSize: 13),
              ),
            ),
        ],
      ),
    );
  }
}

class _TimePicker extends StatelessWidget {
  final List<AbcHeadspaceFrame> frames;
  final int index;
  final AbcHeadspaceStyle style;
  final ValueChanged<int> onChanged;

  const _TimePicker({
    required this.frames,
    required this.index,
    required this.style,
    required this.onChanged,
  });

  @override
  Widget build(BuildContext context) {
    if (frames.length <= 6) {
      return Wrap(
        spacing: 6,
        runSpacing: 6,
        children: [
          for (var k = 0; k < frames.length; k++)
            ChoiceChip(
              label: Text(frames[k].label),
              selected: k == index,
              onSelected: (_) => onChanged(k),
              labelStyle: TextStyle(
                color: k == index ? style.text : style.muted,
                fontSize: 13,
                fontWeight: k == index ? FontWeight.w600 : FontWeight.w400,
              ),
              selectedColor: style.accent.withValues(alpha: 0.22),
              backgroundColor: style.surface,
              side: BorderSide(color: k == index ? style.accent : style.border),
              showCheckmark: false,
              visualDensity: VisualDensity.compact,
            ),
        ],
      );
    }
    return Row(
      children: [
        Icon(Icons.schedule, size: 16, color: style.muted),
        const SizedBox(width: 6),
        SizedBox(
          width: 86,
          child: Text(
            frames[index].label,
            style: TextStyle(color: style.text, fontSize: 13, fontWeight: FontWeight.w600),
          ),
        ),
        Expanded(
          child: SliderTheme(
            data: SliderThemeData(
              trackHeight: 2,
              activeTrackColor: style.accent,
              inactiveTrackColor: style.track,
              thumbColor: style.accent,
              overlayColor: style.accent.withValues(alpha: 0.12),
              thumbShape: const RoundSliderThumbShape(enabledThumbRadius: 7, elevation: 0, pressedElevation: 0),
            ),
            child: Slider(
              value: index.toDouble(),
              min: 0,
              max: (frames.length - 1).toDouble(),
              divisions: frames.length - 1,
              label: frames[index].label,
              onChanged: (v) => onChanged(v.round()),
            ),
          ),
        ),
      ],
    );
  }
}

class _LegendRow extends StatelessWidget {
  final String letter;
  final double share;
  final AbcHeadspaceStyle style;
  const _LegendRow({required this.letter, required this.share, required this.style});

  @override
  Widget build(BuildContext context) {
    final f = abcFamily(letter);
    return Padding(
      padding: const EdgeInsets.symmetric(vertical: 4),
      child: LayoutBuilder(
        builder: (context, box) {
          final labelWidth = box.maxWidth < 420 ? 120.0 : 260.0;
          return Row(
            children: [
              Container(
                width: 10,
                height: 10,
                decoration: BoxDecoration(color: f.color, borderRadius: BorderRadius.zero),
              ),
              const SizedBox(width: 8),
              SizedBox(
                width: labelWidth,
                child: Text.rich(
                  TextSpan(
                    children: [
                      TextSpan(
                        text: '${f.code}  ${f.name}',
                        style: TextStyle(color: style.text, fontSize: 14, fontWeight: FontWeight.w600),
                      ),
                      if (box.maxWidth >= 420)
                        TextSpan(
                          text: '  ${f.description}',
                          style: TextStyle(color: style.muted, fontSize: 13),
                        ),
                    ],
                  ),
                  maxLines: 1,
                  overflow: TextOverflow.ellipsis,
                ),
              ),
              const SizedBox(width: 8),
              Expanded(
                child: ClipRRect(
                  borderRadius: BorderRadius.zero,
                  child: LinearProgressIndicator(
                    value: (share / 100).clamp(0.0, 1.0),
                    minHeight: 8,
                    backgroundColor: style.track,
                    color: f.color,
                  ),
                ),
              ),
              const SizedBox(width: 8),
              SizedBox(
                width: 52,
                child: Text(
                  '${share.toStringAsFixed(share >= 10 ? 0 : 1)} %',
                  textAlign: TextAlign.right,
                  style: TextStyle(color: style.text, fontSize: 13),
                ),
              ),
            ],
          );
        },
      ),
    );
  }
}

/// Label for a time in hours: "0 menit", "45 menit", "1,5 jam".
String abcTimeLabel(double hours) {
  if (hours < 1) return '${(hours * 60).round()} menit';
  final h = hours == hours.roundToDouble() ? hours.toStringAsFixed(0) : hours.toStringAsFixed(1);
  return '${h.replaceAll('.', ',')} jam';
}
