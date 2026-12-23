import 'dart:math';

import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/consultant/pages/consultant_shell.dart';
import 'package:askreatif_app/sheet.dart';
import 'package:askreatif_app/solver_page.dart';
import 'package:material_ui/material_ui.dart';

/// Home: the logo, a fan of smelling strips (one per ABC family), and the two
/// ways into the app.
class WelcomePage extends StatelessWidget {
  const WelcomePage({super.key});

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      body: LayoutBuilder(
        builder: (context, box) {
          if (box.maxWidth >= 900) {
            return const Row(
              children: [
                Expanded(flex: 6, child: ColoredBox(color: AppTheme.brand, child: SafeArea(child: _Brand(wide: true)))),
                Expanded(
                  flex: 5,
                  child: SafeArea(
                    child: Center(
                      child: SingleChildScrollView(
                        padding: EdgeInsets.all(48),
                        child: SizedBox(width: 440, child: _Entries()),
                      ),
                    ),
                  ),
                ),
              ],
            );
          }
          return SingleChildScrollView(
            child: Column(
              children: [
                ColoredBox(
                  color: AppTheme.brand,
                  child: SafeArea(
                    bottom: false,
                    child: SizedBox(
                      width: double.infinity,
                      height: (box.maxHeight * 0.58).clamp(380.0, 560.0),
                      child: const _Brand(wide: false),
                    ),
                  ),
                ),
                SafeArea(
                  top: false,
                  child: Padding(
                    padding: const EdgeInsets.fromLTRB(20, 24, 20, 24),
                    child: ConstrainedBox(constraints: const BoxConstraints(maxWidth: 560), child: const _Entries()),
                  ),
                ),
              ],
            ),
          );
        },
      ),
    );
  }
}

class _Brand extends StatefulWidget {
  const _Brand({required this.wide});

  final bool wide;

  @override
  State<_Brand> createState() => _BrandState();
}

class _BrandState extends State<_Brand> with SingleTickerProviderStateMixin {
  late final AnimationController _open;
  AbcFamilyInfo? _picked;

  @override
  void initState() {
    super.initState();
    _open = AnimationController(vsync: this, duration: const Duration(milliseconds: 900));
  }

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    // The fan opens once; with reduced motion it is simply open.
    if (MediaQuery.disableAnimationsOf(context)) {
      _open.value = 1;
    } else if (_open.status == AnimationStatus.dismissed) {
      _open.forward();
    }
  }

  @override
  void dispose() {
    _open.dispose();
    super.dispose();
  }

  @override
  Widget build(BuildContext context) {
    final pad = widget.wide ? 48.0 : 20.0;
    final f = _picked;
    return Padding(
      padding: EdgeInsets.fromLTRB(pad, widget.wide ? 40 : 20, pad, widget.wide ? 40 : 20),
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          AskLogo(height: widget.wide ? 104 : 72),
          const SizedBox(height: 10),
          const Text(
            'ASKREATIF Essential Oil',
            style: TextStyle(color: Colors.white, fontSize: 16, fontWeight: FontWeight.w500),
          ),
          Expanded(
            child: Padding(
              padding: const EdgeInsets.only(top: 12, bottom: 14),
              child: BlotterFan(
                open: CurvedAnimation(parent: _open, curve: Curves.easeOutCubic),
                picked: f?.code,
                onPick: (v) => setState(() => _picked = v),
              ),
            ),
          ),
          SizedBox(
            height: 48,
            child: Align(
              alignment: Alignment.topCenter,
              child: Text.rich(
                f == null
                    ? const TextSpan(text: 'Ketuk satu strip untuk mengenal famili aromanya.')
                    : TextSpan(
                        children: [
                          TextSpan(
                            text: '${f.name}\n',
                            style: const TextStyle(fontSize: 18, fontWeight: FontWeight.w600, color: Colors.white),
                          ),
                          TextSpan(text: f.description),
                        ],
                      ),
                textAlign: TextAlign.center,
                style: const TextStyle(color: Color(0xFFCFE0D6), fontSize: 14, height: 1.3),
              ),
            ),
          ),
        ],
      ),
    );
  }
}

/// Smelling strips spread like a hand of cards, one per ABC odour family.
class BlotterFan extends StatelessWidget {
  const BlotterFan({super.key, required this.open, required this.picked, required this.onPick});

  final Animation<double> open;
  final String? picked;
  final ValueChanged<AbcFamilyInfo?> onPick;

  /// Every family that has a smell of its own (Z is solvent).
  static final List<AbcFamilyInfo> strips = [for (final f in abcFamilies) if (f.code != 'Z') f];

  static const double _spread = 124 * pi / 180;

  static (Offset, double) _geometry(Size s) {
    final reach = min(s.height, s.width / 2 / sin(_spread / 2 + 0.05)) * 0.96;
    // Vertically centred: the fan is shorter than its box on tall screens.
    return (Offset(s.width / 2, s.height / 2 + reach / 2), reach);
  }

  void _tap(Offset p, Size s) {
    final (pivot, reach) = _geometry(s);
    final v = p - pivot;
    if (v.distance < reach * 0.25 || v.distance > reach * 1.12) return onPick(null);
    final angle = atan2(v.dx, -v.dy);
    final i = ((angle / _spread + 0.5) * (strips.length - 1)).round();
    if (i < 0 || i >= strips.length) return onPick(null);
    onPick(strips[i].code == picked ? null : strips[i]);
  }

  @override
  Widget build(BuildContext context) {
    return LayoutBuilder(
      builder: (context, box) {
        final size = box.biggest;
        return Semantics(
          label: 'Kipas kertas cium, satu strip untuk tiap famili aroma',
          child: MouseRegion(
            cursor: SystemMouseCursors.click,
            child: GestureDetector(
              behavior: HitTestBehavior.opaque,
              onTapUp: (d) => _tap(d.localPosition, size),
              child: CustomPaint(size: size, painter: _FanPainter(open: open, picked: picked)),
            ),
          ),
        );
      },
    );
  }
}

class _FanPainter extends CustomPainter {
  _FanPainter({required this.open, required this.picked}) : super(repaint: open);

  final Animation<double> open;
  final String? picked;

  @override
  void paint(Canvas canvas, Size size) {
    final strips = BlotterFan.strips;
    final (pivot, reach) = BlotterFan._geometry(size);
    final step = BlotterFan._spread / (strips.length - 1);
    final width = reach * step * 0.86;
    for (var i = 0; i < strips.length; i++) {
      final f = strips[i];
      final angle = (i * step - BlotterFan._spread / 2) * open.value;
      final out = f.code == picked ? reach * 0.05 : 0.0;
      canvas
        ..save()
        ..translate(pivot.dx, pivot.dy)
        ..rotate(angle);
      final r = Rect.fromLTRB(-width / 2, -reach * 0.95 - out, width / 2, -reach * 0.22 - out);
      paintBlotter(canvas, r, f.color, tipUp: true);
      final letter = TextPainter(
        text: TextSpan(
          text: f.code,
          style: TextStyle(
            fontFamily: AppTheme.font,
            fontSize: width * 0.62,
            fontWeight: FontWeight.w700,
            color: AppTheme.brand,
          ),
        ),
        textDirection: TextDirection.ltr,
      )..layout();
      letter.paint(canvas, Offset(-letter.width / 2, r.top + r.height * 0.47));
      canvas.restore();
    }
  }

  @override
  bool shouldRepaint(_FanPainter old) => old.picked != picked;
}

class _Entries extends StatelessWidget {
  const _Entries();

  void _go(BuildContext context, Widget page) {
    // push (not replace) so both modes can come back here.
    Navigator.of(context).push(MaterialPageRoute<void>(builder: (_) => page));
  }

  @override
  Widget build(BuildContext context) {
    return Column(
      crossAxisAlignment: CrossAxisAlignment.stretch,
      children: [
        const Text(
          'Mau buat parfum apa hari ini?',
          style: TextStyle(color: AppTheme.textPrimary, fontSize: 28, fontWeight: FontWeight.w600, height: 1.15),
        ),
        const SizedBox(height: 20),
        _Entry(
          title: 'Kalkulator formula',
          text: 'Pilih 2 sampai 12 bahan, lalu dapatkan takaran gram atau ml yang baunya seimbang.',
          filled: true,
          onTap: () => _go(context, const SolverPage()),
        ),
        const SizedBox(height: 12),
        _Entry(
          title: 'Mode konsultan',
          text: 'Catat brief pelanggan, bahan yang disukai, formula, dan ordernya.',
          filled: false,
          onTap: () => _go(context, const ConsultantShell()),
        ),
        const SizedBox(height: 24),
        const Text(
          'Versi 2.0. Perhitungan memakai UNIFAC dan Perfumery Octonary System.',
          style: TextStyle(color: AppTheme.textMuted, fontSize: 12.5, height: 1.4),
        ),
      ],
    );
  }
}

class _Entry extends StatelessWidget {
  const _Entry({required this.title, required this.text, required this.filled, required this.onTap});

  final String title;
  final String text;
  final bool filled;
  final VoidCallback onTap;

  @override
  Widget build(BuildContext context) {
    final ink = filled ? Colors.white : AppTheme.textPrimary;
    return Material(
      color: filled ? AppTheme.brand : AppTheme.bgCard,
      borderRadius: BorderRadius.circular(AppTheme.radius),
      child: InkWell(
        borderRadius: BorderRadius.circular(AppTheme.radius),
        onTap: onTap,
        child: Semantics(
          button: true,
          child: Padding(
            padding: const EdgeInsets.fromLTRB(20, 18, 20, 20),
            child: Column(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Text(title, style: TextStyle(color: ink, fontSize: 20, fontWeight: FontWeight.w600)),
                const SizedBox(height: 4),
                Text(
                  text,
                  style: TextStyle(
                    color: filled ? const Color(0xFFD9E7DF) : AppTheme.textSecondary,
                    fontSize: 14,
                    height: 1.45,
                  ),
                ),
              ],
            ),
          ),
        ),
      ),
    );
  }
}
