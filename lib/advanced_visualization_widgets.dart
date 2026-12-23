// Charts of the calculator's result page:
// EvolutionChartWidget (odour value over time), AccordRadarWidget, and
// SafetyAlertsPanel (IFRA/EU alerts).

import 'dart:math';

import 'package:askreatif_app/accord_intelligence.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/evaporation.dart';
import 'package:askreatif_app/sheet.dart';
import 'package:material_ui/material_ui.dart';

import 'ifra_safety.dart';

/// Odour value of every material while the perfume dries down; the slider
/// reads the values at one moment.
class EvolutionChartWidget extends StatefulWidget {
  final List<EvaporationPoint> trajectory;
  final List<Compound> compounds;

  const EvolutionChartWidget({super.key, required this.trajectory, required this.compounds});

  @override
  State<EvolutionChartWidget> createState() => _EvolutionChartWidgetState();
}

class _EvolutionChartWidgetState extends State<EvolutionChartWidget> {
  double _sliderT = 0.0; // hours

  @override
  Widget build(BuildContext context) {
    final maxT = widget.trajectory.last.time;
    return Sheet(
      title: 'Perubahan aroma',
      note: 'Kekuatan bau tiap bahan selama parfum mengering, pada skala log. '
          'Angkanya untuk membandingkan bahan dan waktu, bukan OV pada tabel hasil.',
      trailing: Text(
        'Jam ke-${_sliderT.toStringAsFixed(1).replaceAll('.', ',')}',
        style: const TextStyle(color: AppTheme.textPrimary, fontSize: 15, fontWeight: FontWeight.w600),
      ),
      child: Column(
        children: [
          SizedBox(
            height: 220,
            // Without a width a childless CustomPaint is 0 wide in this column.
            width: double.infinity,
            child: CustomPaint(
              painter: _EvolutionCurvePainter(
                trajectory: widget.trajectory,
                compounds: widget.compounds,
                palette: AppTheme.series,
                currentT: _sliderT,
              ),
            ),
          ),
          Slider(
            value: _sliderT,
            max: maxT,
            // The thumb travels exactly under the chart.
            padding: const EdgeInsets.symmetric(vertical: 14),
            onChanged: (v) => setState(() => _sliderT = v),
          ),
          _OvSnapshotBars(snap: _snapshotAt(_sliderT), compounds: widget.compounds),
        ],
      ),
    );
  }

  EvaporationPoint _snapshotAt(double t) {
    if (widget.trajectory.isEmpty) {
      return EvaporationPoint(
        time: t,
        moleFractions: [],
        headspaceConc: [],
        odorValues: [],
        noteLabels: [],
      );
    }
    EvaporationPoint best = widget.trajectory.first;
    for (final p in widget.trajectory) {
      if ((p.time - t).abs() < (best.time - t).abs()) best = p;
    }
    return best;
  }
}

// ── Custom painter for OV curves ──────────────────────────
class _EvolutionCurvePainter extends CustomPainter {
  final List<EvaporationPoint> trajectory;
  final List<Compound> compounds;
  final List<Color> palette;
  final double currentT;

  _EvolutionCurvePainter({
    required this.trajectory,
    required this.compounds,
    required this.palette,
    required this.currentT,
  });

  @override
  void paint(Canvas canvas, Size size) {
    if (trajectory.isEmpty || compounds.isEmpty) return;

    final double maxT = trajectory.last.time;
    final int n = compounds.length;

    // Compute max OV across all time/compounds (for y scaling)
    double maxOV = 1e-10;
    for (final p in trajectory) {
      for (final ov in p.odorValues) {
        if (ov > maxOV) maxOV = ov;
      }
    }

    double tx(double t) => t / maxT * size.width;
    double ty(double ov) =>
        size.height - (log(max(ov, 1e-20)) / log(max(maxOV, 1e-10))) * size.height * 0.9;

    // Below OV 1 the log scale would leave the chart.
    canvas.clipRect(Offset.zero & size);

    // Grid lines
    final Paint gridPaint = Paint()
      ..color = AppTheme.border
      ..strokeWidth = 1;
    for (int h in [2, 4, 8, 12, 24]) {
      final double x = tx(h.toDouble());
      if (x > size.width) break;
      canvas.drawLine(Offset(x, 0), Offset(x, size.height), gridPaint);
      final TextPainter label = TextPainter(
        text: TextSpan(
          text: '$h jam',
          style: const TextStyle(fontFamily: AppTheme.font, fontSize: 12, color: AppTheme.textMuted),
        ),
        textDirection: TextDirection.ltr,
      )..layout();
      label.paint(canvas, Offset(x - label.width - 4, 2));
    }

    // Curves
    for (int i = 0; i < n; i++) {
      final Color c = palette[i % palette.length];
      final Paint paint = Paint()
        ..color = c
        ..strokeWidth = 2
        ..strokeJoin = StrokeJoin.round
        ..style = PaintingStyle.stroke;

      final Path path = Path();
      bool started = false;
      for (final p in trajectory) {
        if (i >= p.odorValues.length) continue;
        final double x = tx(p.time);
        final double y = ty(p.odorValues[i]);
        if (!started) {
          path.moveTo(x, y);
          started = true;
        } else {
          path.lineTo(x, y);
        }
      }
      canvas.drawPath(path, paint);
    }

    // Current-time vertical line
    final Paint tLine = Paint()
      ..color = AppTheme.textPrimary
      ..strokeWidth = 1.0
      ..style = PaintingStyle.stroke;
    final double cx = tx(currentT);
    canvas.drawLine(Offset(cx, 0), Offset(cx, size.height), tLine);
  }

  @override
  bool shouldRepaint(covariant _EvolutionCurvePainter old) =>
      old.currentT != currentT || old.trajectory != trajectory;
}

/// Odour value at the chosen moment; also the legend of the curves.
class _OvSnapshotBars extends StatelessWidget {
  final EvaporationPoint snap;
  final List<Compound> compounds;

  const _OvSnapshotBars({required this.snap, required this.compounds});

  @override
  Widget build(BuildContext context) {
    if (snap.odorValues.isEmpty) return const SizedBox.shrink();
    final maxOV = snap.odorValues.reduce(max);
    return Column(
      children: [
        for (var i = 0; i < compounds.length && i < snap.odorValues.length; i++)
          Padding(
            padding: const EdgeInsets.symmetric(vertical: 5),
            child: Row(
              children: [
                Expanded(
                  flex: 5,
                  child: Text(
                    compounds[i].name,
                    style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, height: 1.2),
                  ),
                ),
                const SizedBox(width: 10),
                Expanded(
                  flex: 6,
                  child: MeterBar(
                    value: maxOV > 0 ? snap.odorValues[i] / maxOV : 0,
                    color: AppTheme.series[i % AppTheme.series.length],
                  ),
                ),
                SizedBox(
                  width: 76,
                  child: Text(
                    snap.odorValues[i] >= 1e5
                        ? snap.odorValues[i].toStringAsExponential(2)
                        : snap.odorValues[i].toStringAsFixed(2),
                    textAlign: TextAlign.right,
                    style: figures(),
                  ),
                ),
              ],
            ),
          ),
      ],
    );
  }
}

class AccordRadarWidget extends StatelessWidget {
  final List<AccordScore> scores;

  const AccordRadarWidget({super.key, required this.scores});

  @override
  Widget build(BuildContext context) {
    final top = scores.take(6).toList();
    return Sheet(
      title: 'Profil accord',
      note: 'Enam accord terkuat menurut gugus kimia dan bahan kunci dalam campuran.',
      child: Column(
        children: [
          SizedBox(
            height: 250,
            width: double.infinity,
            child: CustomPaint(painter: _RadarPainter(scores: top)),
          ),
          const SizedBox(height: 12),
          Wrap(
            alignment: WrapAlignment.center,
            spacing: 20,
            runSpacing: 6,
            children: [
              for (final s in top)
                Text(
                  '${s.accord.name} ${(s.score * 100).toStringAsFixed(0)} %',
                  style: const TextStyle(color: AppTheme.textSecondary, fontSize: 13.5),
                ),
            ],
          ),
        ],
      ),
    );
  }
}

class _RadarPainter extends CustomPainter {
  final List<AccordScore> scores;
  _RadarPainter({required this.scores});

  @override
  void paint(Canvas canvas, Size size) {
    if (scores.isEmpty) return;
    final int n = scores.length;
    final Offset center = Offset(size.width / 2, size.height / 2);
    final double radius = min(size.width, size.height) / 2 - 26;
    final double angleStep = 2 * pi / n;

    // Grid rings
    final Paint gridPaint = Paint()
      ..color = AppTheme.border
      ..style = PaintingStyle.stroke
      ..strokeWidth = 1;
    for (int r = 1; r <= 4; r++) {
      final Path ring = Path();
      for (int k = 0; k < n; k++) {
        final double angle = -pi / 2 + k * angleStep;
        final double rr = radius * r / 4;
        final Offset pt = center + Offset(rr * cos(angle), rr * sin(angle));
        k == 0 ? ring.moveTo(pt.dx, pt.dy) : ring.lineTo(pt.dx, pt.dy);
      }
      ring.close();
      canvas.drawPath(ring, gridPaint);
    }

    // Axes
    for (int k = 0; k < n; k++) {
      final double angle = -pi / 2 + k * angleStep;
      canvas.drawLine(
        center,
        center + Offset(radius * cos(angle), radius * sin(angle)),
        gridPaint,
      );
    }

    // Data polygon
    final Paint fillPaint = Paint()
      ..color = AppTheme.brand.withValues(alpha: 0.15)
      ..style = PaintingStyle.fill;
    final Paint strokePaint = Paint()
      ..color = AppTheme.brand
      ..style = PaintingStyle.stroke
      ..strokeWidth = 2;

    final Path dataPath = Path();
    for (int k = 0; k < n; k++) {
      final double angle = -pi / 2 + k * angleStep;
      final double rr = radius * scores[k].score;
      final Offset pt = center + Offset(rr * cos(angle), rr * sin(angle));
      k == 0 ? dataPath.moveTo(pt.dx, pt.dy) : dataPath.lineTo(pt.dx, pt.dy);
    }
    dataPath.close();
    canvas.drawPath(dataPath, fillPaint);
    canvas.drawPath(dataPath, strokePaint);

    // Labels
    for (int k = 0; k < n; k++) {
      final double angle = -pi / 2 + k * angleStep;
      final Offset labelPos = center +
          Offset((radius + 14) * cos(angle), (radius + 14) * sin(angle));
      final TextPainter tp = TextPainter(
        text: TextSpan(
          text: scores[k].accord.name.split(' ').first,
          style: TextStyle(
              color: AppTheme.textSecondary, fontFamily: AppTheme.font, fontSize: 12.5),
        ),
        textDirection: TextDirection.ltr,
      )..layout();
      // Side labels start outside the grid.
      tp.paint(canvas, labelPos - Offset(tp.width / 2 * (1 - cos(angle)), tp.height / 2));
    }
  }

  @override
  bool shouldRepaint(covariant _RadarPainter old) => old.scores != scores;
}

class SafetyAlertsPanel extends StatelessWidget {
  final List<SafetyAlert> alerts;

  const SafetyAlertsPanel({super.key, required this.alerts});

  @override
  Widget build(BuildContext context) {
    return Sheet(
      title: 'Keamanan bahan',
      child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        children: [
          if (alerts.isEmpty)
            const Text(
              'Belum ada bahan yang diperiksa.',
              style: TextStyle(color: AppTheme.textSecondary, fontSize: 14),
            )
          else ...[
            for (final a in alerts)
              Padding(padding: const EdgeInsets.only(bottom: 8), child: _alert(a)),
            const SizedBox(height: 4),
            const Text(safetyDisclaimer, style: TextStyle(color: AppTheme.textMuted, fontSize: 13, height: 1.45)),
          ],
        ],
      ),
    );
  }

  Widget _alert(SafetyAlert a) => switch (a.severity) {
        AlertSeverity.critical => Notice(
            text: a.message,
            icon: Icons.error_outline,
            color: AppTheme.danger,
            tint: AppTheme.dangerTint,
          ),
        AlertSeverity.warning => Notice(
            text: a.message,
            icon: Icons.warning_amber_outlined,
            color: AppTheme.warn,
            tint: AppTheme.warnTint,
          ),
        // Only problems get a tinted ground.
        AlertSeverity.info => Text(
            a.message,
            style: const TextStyle(color: AppTheme.textPrimary, fontSize: 14, height: 1.45),
          ),
      };
}
