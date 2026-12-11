/// Indonesian number and date formatting without extra packages.
library;

const _months = ['Jan', 'Feb', 'Mar', 'Apr', 'Mei', 'Jun', 'Jul', 'Agu', 'Sep', 'Okt', 'Nov', 'Des'];

/// 1234.5 → "1.234,5" (dot thousands, comma decimals).
String fmtNum(double v, {int digits = 2}) {
  final neg = v < 0;
  final fixed = v.abs().toStringAsFixed(digits);
  final parts = fixed.split('.');
  final intPart = parts[0];
  final buf = StringBuffer();
  for (var i = 0; i < intPart.length; i++) {
    if (i > 0 && (intPart.length - i) % 3 == 0) buf.write('.');
    buf.write(intPart[i]);
  }
  final dec = parts.length > 1 ? ',${parts[1]}' : '';
  return '${neg ? '-' : ''}$buf$dec';
}

String fmtGram(double g) => '${fmtNum(g, digits: g < 10 ? 2 : 1)} g';
String fmtMl(double ml) => '${fmtNum(ml, digits: ml < 10 ? 2 : 1)} ml';
String fmtPct(double p, {int digits = 1}) => '${fmtNum(p, digits: digits)}%';
String fmtRupiah(double v) => 'Rp ${fmtNum(v, digits: 0)}';

/// Odour values span many orders of magnitude.
String fmtOv(double v) {
  if (v == 0) return '0';
  if (v >= 100) return fmtNum(v, digits: 0);
  if (v >= 1) return fmtNum(v, digits: 1);
  return v.toStringAsExponential(1).replaceAll('.', ',');
}

String fmtDate(DateTime d) => '${d.day} ${_months[d.month - 1]} ${d.year}';

/// "hari ini", "besok", "3 hari lagi", "2 hari lalu".
String fmtRelativeDay(DateTime target, {DateTime? now}) {
  final n = now ?? DateTime.now();
  final today = DateTime(n.year, n.month, n.day);
  final day = DateTime(target.year, target.month, target.day);
  final diff = day.difference(today).inDays;
  if (diff == 0) return 'hari ini';
  if (diff == 1) return 'besok';
  if (diff == -1) return 'kemarin';
  return diff > 0 ? '$diff hari lagi' : '${-diff} hari lalu';
}
