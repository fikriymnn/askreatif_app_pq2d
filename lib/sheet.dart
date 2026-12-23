// Building blocks shared by the calculator's result page and the home page.

import 'package:material_ui/material_ui.dart';

import 'abc_profiles.dart';
import 'color_theme.dart';
import 'note_role.dart';

/// Numbers in tables and charts.
TextStyle figures({double size = 13, Color color = AppTheme.textPrimary, FontWeight? weight}) =>
    TextStyle(fontFamily: AppTheme.figureFont, fontSize: size, color: color, fontWeight: weight);

/// The engraved "ask" logo, redrawn in one colour from the original artwork
/// (white lines on green): brightness becomes opacity.
class AskLogo extends StatelessWidget {
  const AskLogo({super.key, required this.height, this.color = Colors.white});

  final double height;
  final Color color;

  @override
  Widget build(BuildContext context) {
    final r = color.r * 255, g = color.g * 255, b = color.b * 255;
    return Semantics(
      image: true,
      label: 'Logo ask',
      child: ClipRect(
        // The artwork has scan marks along its edges.
        child: Align(
          widthFactor: 0.92,
          heightFactor: 0.93,
          alignment: const Alignment(0, 0.6),
          child: ColorFiltered(
            colorFilter: ColorFilter.matrix([
              0, 0, 0, 0, r, //
              0, 0, 0, 0, g,
              0, 0, 0, 0, b,
              1.6, 0, 0, 0, -150,
            ]),
            child: Image.asset(
              'assets/asklogo2.png',
              height: height,
              filterQuality: FilterQuality.medium,
              excludeFromSemantics: true,
            ),
          ),
        ),
      ),
    );
  }
}

/// A white sheet with an optional heading.
class Sheet extends StatelessWidget {
  const Sheet({
    super.key,
    this.title,
    this.note,
    this.trailing,
    required this.child,
    this.padding = const EdgeInsets.all(20),
  });

  final String? title;

  /// What the sheet shows, in one or two sentences.
  final String? note;
  final Widget? trailing;
  final Widget child;
  final EdgeInsets padding;

  @override
  Widget build(BuildContext context) {
    return Container(
      width: double.infinity,
      padding: padding,
      decoration: BoxDecoration(color: AppTheme.bgCard, borderRadius: BorderRadius.circular(AppTheme.radius)),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          if (title != null) ...[
            SizedBox(
              width: double.infinity,
              child: Wrap(
                alignment: WrapAlignment.spaceBetween,
                crossAxisAlignment: WrapCrossAlignment.center,
                spacing: 16,
                runSpacing: 8,
                children: [
                  Text(
                    title!,
                    style: const TextStyle(color: AppTheme.textPrimary, fontSize: 18, fontWeight: FontWeight.w600),
                  ),
                  ?trailing,
                ],
              ),
            ),
            if (note != null)
              Padding(
                padding: const EdgeInsets.only(top: 4),
                child: ConstrainedBox(
                  constraints: const BoxConstraints(maxWidth: 620),
                  child: Text(note!, style: const TextStyle(color: AppTheme.textMuted, fontSize: 13, height: 1.45)),
                ),
              ),
            const SizedBox(height: 16),
          ],
          child,
        ],
      ),
    );
  }
}

/// A smelling strip (blotter) dipped in the family's colour.
class Blotter extends StatelessWidget {
  const Blotter({super.key, required this.color, this.height = 26});

  final Color color;
  final double height;

  @override
  Widget build(BuildContext context) {
    return SizedBox(width: height * 0.27, height: height, child: CustomPaint(painter: _BlotterPainter(color)));
  }
}

class _BlotterPainter extends CustomPainter {
  const _BlotterPainter(this.color);

  final Color color;

  @override
  void paint(Canvas canvas, Size size) => paintBlotter(canvas, Offset.zero & size, color);

  @override
  bool shouldRepaint(_BlotterPainter old) => old.color != color;
}

/// Paper strip filling [r]; the lower part is soaked, with a slanted edge.
void paintBlotter(Canvas canvas, Rect r, Color color, {bool tipUp = false}) {
  final slant = r.width * 0.45;
  final dip = r.height * 0.42;
  canvas.drawRect(r, Paint()..color = const Color(0xFFFBFCF9));
  final tip = Path();
  if (tipUp) {
    tip
      ..moveTo(r.left, r.top)
      ..lineTo(r.right, r.top)
      ..lineTo(r.right, r.top + dip)
      ..lineTo(r.left, r.top + dip - slant);
  } else {
    tip
      ..moveTo(r.left, r.bottom)
      ..lineTo(r.right, r.bottom)
      ..lineTo(r.right, r.bottom - dip)
      ..lineTo(r.left, r.bottom - dip + slant);
  }
  canvas.drawPath(tip..close(), Paint()..color = color);
  canvas.drawRect(
    r.deflate(0.4),
    Paint()
      ..color = AppTheme.borderLight
      ..style = PaintingStyle.stroke
      ..strokeWidth = 0.8,
  );
}

/// Strip plus letter of a material's main ABC family.
class FamilyMark extends StatelessWidget {
  const FamilyMark({super.key, required this.letter, this.height = 26});

  final String letter;
  final double height;

  @override
  Widget build(BuildContext context) {
    final f = abcFamily(letter);
    return Tooltip(
      message: '${f.name}: ${f.description}',
      child: Row(
        mainAxisSize: MainAxisSize.min,
        children: [
          Blotter(color: f.color, height: height),
          SizedBox(
            width: 20,
            child: Text(
              letter,
              textAlign: TextAlign.center,
              style: const TextStyle(color: AppTheme.textPrimary, fontSize: 13, fontWeight: FontWeight.w700),
            ),
          ),
        ],
      ),
    );
  }
}

/// Flat horizontal bar, 0..1.
class MeterBar extends StatelessWidget {
  const MeterBar({super.key, required this.value, this.color = AppTheme.brand, this.height = 8});

  final double value;
  final Color color;
  final double height;

  @override
  Widget build(BuildContext context) {
    final v = value.isFinite ? value.clamp(0.0, 1.0) : 0.0;
    return SizedBox(
      height: height,
      child: Stack(
        fit: StackFit.expand,
        children: [
          const ColoredBox(color: AppTheme.bgCardHover),
          FractionallySizedBox(
            alignment: Alignment.centerLeft,
            widthFactor: v,
            child: ColoredBox(color: color),
          ),
        ],
      ),
    );
  }
}

class ColorKey extends StatelessWidget {
  const ColorKey({super.key, required this.color, required this.label});

  final Color color;
  final String label;

  @override
  Widget build(BuildContext context) {
    return Row(
      mainAxisSize: MainAxisSize.min,
      children: [
        Container(width: 14, height: 4, color: color),
        const SizedBox(width: 6),
        Text(label, style: const TextStyle(color: AppTheme.textSecondary, fontSize: 12.5)),
      ],
    );
  }
}

Color psatRoleColor(PsatRole r) => switch (r) {
      PsatRole.top => AppTheme.roleTop,
      PsatRole.heart => AppTheme.roleHeart,
      PsatRole.base => AppTheme.roleBase,
    };

String psatRoleLabel(PsatRole r) => switch (r) {
      PsatRole.top => 'Top',
      PsatRole.heart => 'Heart',
      PsatRole.base => 'Base',
    };

/// Column of a [DataSheet]. The first column takes the remaining width.
class DataColumnSpec {
  const DataColumnSpec(this.label, {this.width = 84, this.tooltip});

  final String label;
  final double width;
  final String? tooltip;
}

/// Table with a flexible first column and right-aligned number columns.
class DataSheet extends StatelessWidget {
  const DataSheet({super.key, required this.columns, required this.rows});

  final List<DataColumnSpec> columns;
  final List<DataSheetRow> rows;

  /// Width at which the first column still has [first] px.
  static double minWidthOf(List<DataColumnSpec> columns, {double first = 176}) =>
      columns.skip(1).fold(first, (w, c) => w + c.width);

  @override
  Widget build(BuildContext context) {
    Widget line(List<Widget> cells, {Color? color, bool strong = false}) => Container(
          color: color,
          padding: const EdgeInsets.symmetric(vertical: 9),
          child: Row(
            children: [
              for (var i = 0; i < cells.length; i++)
                if (i == 0)
                  Expanded(child: cells[0])
                else
                  SizedBox(width: columns[i].width, child: Align(alignment: Alignment.centerRight, child: cells[i])),
            ],
          ),
        );
    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        line([
          for (final (i, c) in columns.indexed)
            Tooltip(
              message: c.tooltip ?? '',
              child: Text(
                c.label,
                textAlign: i == 0 ? TextAlign.left : TextAlign.right,
                style: const TextStyle(color: AppTheme.textMuted, fontSize: 12.5, fontWeight: FontWeight.w500),
              ),
            ),
        ]),
        for (final r in rows) ...[
          Container(height: r.strong ? 1.5 : 1, color: r.strong ? AppTheme.textPrimary : AppTheme.border),
          line(r.cells),
        ],
      ],
    );
  }
}

class DataSheetRow {
  const DataSheetRow(this.cells, {this.strong = false});

  final List<Widget> cells;

  /// Totals: heavier rule above.
  final bool strong;
}

/// Material cell of a table: strip of its odour family, name, and a small line.
class MaterialName extends StatelessWidget {
  const MaterialName({super.key, required this.name, this.sub, this.subColor = AppTheme.textMuted, this.isSolvent = false});

  final String name;
  final String? sub;
  final Color subColor;
  final bool isSolvent;

  @override
  Widget build(BuildContext context) {
    final letter = isSolvent ? null : mainAbcFamily(name);
    return Row(
      children: [
        SizedBox(width: 34, child: letter == null ? null : FamilyMark(letter: letter)),
        Expanded(
          child: Column(
            crossAxisAlignment: CrossAxisAlignment.start,
            children: [
              Text(
                name,
                maxLines: 2,
                overflow: TextOverflow.ellipsis,
                style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, height: 1.2),
              ),
              if (sub != null) Text(sub!, style: TextStyle(color: subColor, fontSize: 12.5)),
            ],
          ),
        ),
      ],
    );
  }
}

/// Message with an icon on a tinted ground.
class Notice extends StatelessWidget {
  const Notice({super.key, required this.text, required this.icon, required this.color, required this.tint});

  final String text;
  final IconData icon;
  final Color color;
  final Color tint;

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: const EdgeInsets.all(14),
      decoration: BoxDecoration(color: tint, borderRadius: BorderRadius.circular(AppTheme.radius)),
      child: Row(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Icon(icon, size: 20, color: color),
          const SizedBox(width: 10),
          Expanded(
            child: Text(text, style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, height: 1.4)),
          ),
        ],
      ),
    );
  }
}
