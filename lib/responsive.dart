import 'dart:math';

import 'package:material_ui/material_ui.dart';

import 'color_theme.dart';

/// Equal-width children, as many per row as fit at [minChildWidth]; the rest
/// wrap to the next row.
class ResponsiveGrid extends StatelessWidget {
  final List<Widget> children;
  final double minChildWidth;
  final double gap;

  const ResponsiveGrid({super.key, required this.children, required this.minChildWidth, this.gap = 12});

  @override
  Widget build(BuildContext context) {
    if (children.isEmpty) return const SizedBox.shrink();
    return LayoutBuilder(
      builder: (context, box) {
        final fit = ((box.maxWidth + gap) / (minChildWidth + gap)).floor();
        final perRow = max(1, min(children.length, fit));
        // Floored so rounding never pushes the last child to a new row.
        final width = ((box.maxWidth - gap * (perRow - 1)) / perRow).floorToDouble();
        return Wrap(
          spacing: gap,
          runSpacing: gap,
          children: [for (final c in children) SizedBox(width: width, child: c)],
        );
      },
    );
  }
}

/// Fills the available width, but never gets narrower than [minWidth]: below
/// that the child scrolls sideways. For tables whose columns must stay readable.
class MinWidthScroll extends StatefulWidget {
  final double minWidth;
  final Widget child;

  const MinWidthScroll({super.key, required this.minWidth, required this.child});

  @override
  State<MinWidthScroll> createState() => _MinWidthScrollState();
}

class _MinWidthScrollState extends State<MinWidthScroll> {
  final _controller = ScrollController();

  @override
  void dispose() {
    _controller.dispose();
    super.dispose();
  }

  @override
  Widget build(BuildContext context) {
    return LayoutBuilder(
      builder: (context, box) {
        if (box.maxWidth >= widget.minWidth) return widget.child;
        // Always visible: it shows there are more columns, and a mouse can
        // drag it.
        return RawScrollbar(
          controller: _controller,
          thumbVisibility: true,
          interactive: true,
          thickness: 6,
          radius: const Radius.circular(3),
          thumbColor: AppTheme.borderLight,
          child: SingleChildScrollView(
            controller: _controller,
            scrollDirection: Axis.horizontal,
            padding: const EdgeInsets.only(bottom: 12),
            child: SizedBox(width: widget.minWidth, child: widget.child),
          ),
        );
      },
    );
  }
}
