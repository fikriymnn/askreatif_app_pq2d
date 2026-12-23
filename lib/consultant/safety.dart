import 'package:askreatif_app/color_theme.dart';
import 'package:askreatif_app/ifra_safety.dart';
import 'package:material_ui/material_ui.dart';

import 'api/models.dart';
import 'consultant_scope.dart';
import 'widgets/common.dart';

export 'package:askreatif_app/ifra_safety.dart' show AlertSeverity;

/// Safety check of a computed or saved formula. [concentrationPct] rescales
/// the fragrance part when the order uses another strength than the formula.
List<SafetyAlert> safetyOf(
  List<ComponentResult> components,
  Map<int, Ingredient> materialById, {
  double? concentrationPct,
}) {
  final fragrances = components.where((c) => !c.isSolvent).toList();
  final own = fragrances.fold<double>(0, (a, c) => a + c.massFraction) * 100;
  final scale = concentrationPct != null && concentrationPct > 0 && own > 0 ? concentrationPct / own : 1.0;
  return checkFormulaSafety([
    for (final c in fragrances)
      SafetyInput(name: c.name, cas: materialById[c.materialId]?.cas, pct: c.massFraction * 100 * scale),
  ]);
}

List<SafetyAlert> componentSafety(BuildContext context, List<ComponentResult> components) =>
    safetyOf(components, ConsultantScope.of(context).materialById);

class SafetyNotice extends StatelessWidget {
  const SafetyNotice({super.key, required this.alert});

  final SafetyAlert alert;

  @override
  Widget build(BuildContext context) => switch (alert.severity) {
        AlertSeverity.critical =>
          NoticeBox(text: alert.message, icon: Icons.dangerous_outlined, color: AppTheme.danger),
        AlertSeverity.warning => NoticeBox(text: alert.message, icon: Icons.warning_amber_outlined),
        // Only problems get a tinted ground.
        AlertSeverity.info => Text(alert.message, style: const TextStyle(height: 1.4)),
      };
}

class SafetyCard extends StatelessWidget {
  const SafetyCard({super.key, required this.alerts});

  final List<SafetyAlert> alerts;

  @override
  Widget build(BuildContext context) => SectionCard(
        title: 'Keamanan bahan',
        child: Column(
          crossAxisAlignment: CrossAxisAlignment.stretch,
          children: [
            for (final a in alerts) ...[SafetyNotice(alert: a), const SizedBox(height: 8)],
            const Text(safetyDisclaimer, style: TextStyle(color: AppTheme.textSecondary, fontSize: 13, height: 1.35)),
          ],
        ),
      );
}
