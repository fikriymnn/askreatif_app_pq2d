import 'dart:math';

import 'color_theme.dart';
import 'package:material_ui/material_ui.dart';

class OctonaryPainter extends CustomPainter {
  final List<String> labels;
  final List<double> values; // normalized 0..1
  final List<Color> colors;
  final List<double> rawValues; // nilai asli untuk label

  /// Nilai OV di bawah tiap label; di layar sempit nilainya ada di daftar.
  final bool showValues;

  static const double _labelGap = 18;

  OctonaryPainter({
    required this.labels,
    required this.values,
    required this.colors,
    required this.rawValues,
    this.showValues = true,
  });

  @override
  void paint(Canvas canvas, Size size) {
    final int n = labels.length; // 8
    final Offset center = Offset(size.width / 2, size.height / 2);

    // Label nama + OV diukur dulu, supaya yang di sisi kiri/kanan tetap di
    // dalam kanvas pada layar sempit.
    final names = <TextPainter>[];
    final ovs = <TextPainter>[];
    for (int i = 0; i < n; i++) {
      names.add(
        TextPainter(
          text: TextSpan(
            text: labels[i],
            style: TextStyle(
              fontFamily: AppTheme.font,
              fontSize: 13,
              height: 1.15,
              fontWeight: FontWeight.w600,
              color: colors[i],
            ),
          ),
          textDirection: TextDirection.ltr,
          maxLines: 2,
          ellipsis: '…',
        )..layout(maxWidth: 118),
      );
      ovs.add(
        TextPainter(
          text: TextSpan(
            text: !showValues || labels[i] == "-" ? "" : rawValues[i].toStringAsExponential(2),
            style: const TextStyle(fontFamily: AppTheme.figureFont, fontSize: 12, color: AppTheme.textSecondary),
          ),
          textDirection: TextDirection.ltr,
          maxLines: 2,
          ellipsis: '…',
        )..layout(maxWidth: 118),
      );
    }
    final double labelWidth = [...names, ...ovs].fold(0.0, (w, p) => max(w, p.width));
    final double maxRadius = max(
      40,
      min(size.height / 2 - 58, size.width / 2 - _labelGap - 4 - labelWidth),
    );

    // === Gambar grid polygon (20%, 40%, 60%, 80%, 100%) ===
    final gridPaint =
        Paint()
          ..color = AppTheme.border
          ..strokeWidth = 0.8
          ..style = PaintingStyle.stroke;

    for (int ring = 1; ring <= 5; ring++) {
      double r = maxRadius * ring / 5;
      Path gridPath = Path();
      for (int i = 0; i < n; i++) {
        double angle = 2 * pi * i / n - pi / 2;
        double x = center.dx + r * cos(angle);
        double y = center.dy + r * sin(angle);
        if (i == 0) {
          gridPath.moveTo(x, y);
        } else {
          gridPath.lineTo(x, y);
        }
      }
      gridPath.close();
      canvas.drawPath(gridPath, gridPaint);

      // Label % di ring (bertumpuk kalau diagramnya kecil)
      if (maxRadius < 100) continue;
      double labelAngle = -pi / 2;
      double lx = center.dx + r * cos(labelAngle) + 4;
      double ly = center.dy + r * sin(labelAngle) - 8;
      final pct = TextPainter(
        text: TextSpan(
          text: "${ring * 20}%",
          style: const TextStyle(fontFamily: AppTheme.figureFont, fontSize: 10.5, color: AppTheme.textMuted),
        ),
        textDirection: TextDirection.ltr,
      )..layout();
      pct.paint(canvas, Offset(lx, ly));
    }

    // === Gambar sumbu dari center ke tiap sudut ===
    final axisPaint =
        Paint()
          ..color = AppTheme.border
          ..strokeWidth = 0.8;

    for (int i = 0; i < n; i++) {
      double angle = 2 * pi * i / n - pi / 2;
      double x = center.dx + maxRadius * cos(angle);
      double y = center.dy + maxRadius * sin(angle);
      canvas.drawLine(center, Offset(x, y), axisPaint);
    }

    // === Gambar area per senyawa (tiap segmen diberi warna berbeda) ===
    for (int i = 0; i < n; i++) {
      int next = (i + 1) % n;
      double angle1 = 2 * pi * i / n - pi / 2;
      // i + 1, bukan next: segmen terakhir harus maju ke sumbu pertama,
      // bukan menyapu balik seluruh lingkaran.
      double angle2 = 2 * pi * (i + 1) / n - pi / 2;

      double r1 = maxRadius * values[i];
      double r2 = maxRadius * values[next];

      Path segPath = Path();
      segPath.moveTo(center.dx, center.dy);
      segPath.lineTo(
        center.dx + r1 * cos(angle1),
        center.dy + r1 * sin(angle1),
      );

      // Arc kecil antara dua titik
      int arcSteps = 10;
      for (int s = 0; s <= arcSteps; s++) {
        double t = s / arcSteps;
        double angle = angle1 + t * (angle2 - angle1);
        double r = r1 + t * (r2 - r1);
        segPath.lineTo(center.dx + r * cos(angle), center.dy + r * sin(angle));
      }
      segPath.close();

      // Fill dengan warna note
      final fillPaint =
          Paint()
            ..color = colors[i].withValues(alpha: 0.22)
            ..style = PaintingStyle.fill;
      canvas.drawPath(segPath, fillPaint);

      // Border segmen
      final strokePaint =
          Paint()
            ..color = colors[i].withValues(alpha: 0.9)
            ..strokeWidth = 1.5
            ..style = PaintingStyle.stroke;
      canvas.drawPath(segPath, strokePaint);
    }

    // === Gambar titik nilai di tiap sumbu ===
    for (int i = 0; i < n; i++) {
      double angle = 2 * pi * i / n - pi / 2;
      double r = maxRadius * values[i];
      double px = center.dx + r * cos(angle);
      double py = center.dy + r * sin(angle);

      final dotPaint = Paint()..color = colors[i];
      canvas.drawCircle(Offset(px, py), 5, dotPaint);
      final dotBorder =
          Paint()
            ..color = Colors.white
            ..strokeWidth = 1.5
            ..style = PaintingStyle.stroke;
      canvas.drawCircle(Offset(px, py), 5, dotBorder);
    }

    // === Label nama senyawa + nilai OV di tiap sudut ===
    for (int i = 0; i < n; i++) {
      double angle = 2 * pi * i / n - pi / 2;
      double labelR = maxRadius + _labelGap;
      double lx = center.dx + labelR * cos(angle);
      double ly = center.dy + labelR * sin(angle);

      final namePainter = names[i];
      final ovPainter = ovs[i];

      // Posisi label berdasarkan sudut
      double offsetX = -namePainter.width / 2;
      double offsetY = -namePainter.height / 2;

      // Geser label agar tidak tumpang tindih dengan diagram
      if (cos(angle) > 0.3) {
        offsetX = 4;
      } else if (cos(angle) < -0.3) {
        offsetX = -namePainter.width - 4;
      }

      if (sin(angle) > 0.3) {
        offsetY = 4;
      } else if (sin(angle) < -0.3) {
        offsetY = -namePainter.height - ovPainter.height - 2;
      }

      namePainter.paint(canvas, Offset(lx + offsetX, ly + offsetY));
      ovPainter.paint(
        canvas,
        Offset(lx + offsetX, ly + offsetY + namePainter.height + 1),
      );
    }
  }

  @override
  bool shouldRepaint(OctonaryPainter old) => true;
}
