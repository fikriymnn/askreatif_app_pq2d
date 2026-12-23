/// Warnings for materials whose stored odour threshold cannot be trusted: it
/// was measured in water, or no reference was found for it.
///
/// The odour-value equation needs a threshold in air, so the amounts computed
/// for these materials cannot be trusted. The backend gives the same warning
/// (`backend/app/services/formulate.py`).
library;

import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/compound.dart';
import 'package:askreatif_app/sheet.dart';
import 'package:material_ui/material_ui.dart';

/// Text in a material's threshold citation that marks it as a water value.
const String waterThresholdMark = 'NOT an air threshold';

bool isWaterThresholdNote(String? source) => source?.contains(waterThresholdMark) ?? false;

/// Indonesian warning for the affected materials, or null when there are none.
String? waterThresholdWarning(Iterable<Compound> used) {
  final names = [for (final c in used) if (c.thrInWater) c.name];
  if (names.isEmpty) return null;
  return 'Ambang bau ${names.join(', ')} adalah ambang di air, bukan di udara. '
      'Takaran dan OV hasil hitungan ini belum bisa dijadikan acuan.';
}

/// Start of a threshold citation that has no reference behind it.
const String unverifiedThresholdMark = 'ASKREATIF legacy dataset (source not recorded';

bool isUnverifiedThresholdNote(String? source) => source?.startsWith(unverifiedThresholdMark) ?? false;

String? unverifiedThresholdWarning(Iterable<Compound> used) {
  final names = [for (final c in used) if (c.thrUnverified) c.name];
  if (names.isEmpty) return null;
  return 'Ambang bau ${names.join(', ')} belum terverifikasi karena sumbernya tidak ditemukan. '
      'Periksa takarannya dengan uji cium.';
}

/// Both warnings together, or null when neither applies.
String? thresholdWarning(List<Compound> used) {
  final parts = [waterThresholdWarning(used), unverifiedThresholdWarning(used)].nonNulls;
  return parts.isEmpty ? null : parts.join('\n');
}

class ThresholdNotice extends StatelessWidget {
  const ThresholdNotice({super.key, required this.message});

  final String message;

  @override
  Widget build(BuildContext context) {
    return Notice(
      text: message,
      icon: Icons.warning_amber_rounded,
      color: AppTheme.warn,
      tint: AppTheme.warnTint,
    );
  }
}
