import 'package:askreatif_app/consultant/format.dart';
import 'package:flutter_test/flutter_test.dart';

void main() {
  test('Indonesian number format', () {
    expect(fmtNum(1234.5, digits: 1), '1.234,5');
    expect(fmtNum(0.5), '0,50');
    expect(fmtRupiah(350000), 'Rp 350.000');
    expect(fmtGram(3.456), '3,46 g');
    expect(fmtMl(42), '42,0 ml');
  });

  test('relative days', () {
    final now = DateTime(2026, 12, 11, 15);
    expect(fmtRelativeDay(DateTime(2026, 12, 11), now: now), 'hari ini');
    expect(fmtRelativeDay(DateTime(2026, 12, 12), now: now), 'besok');
    expect(fmtRelativeDay(DateTime(2026, 12, 18), now: now), '7 hari lagi');
    expect(fmtRelativeDay(DateTime(2026, 12, 9), now: now), '2 hari lalu');
  });

  test('dates', () {
    expect(fmtDate(DateTime(2026, 12, 18)), '18 Des 2026');
  });
}
