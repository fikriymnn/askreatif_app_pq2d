/// Warning for materials whose stored odour threshold was measured in water.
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
