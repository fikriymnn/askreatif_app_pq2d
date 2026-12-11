import 'package:material_ui/material_ui.dart';

import 'controller.dart';

/// Makes the [ConsultantController] available below the consultant shell.
class ConsultantScope extends InheritedNotifier<ConsultantController> {
  const ConsultantScope({super.key, required ConsultantController controller, required super.child})
      : super(notifier: controller);

  /// Rebuilds the caller when the controller notifies.
  static ConsultantController of(BuildContext context) =>
      context.dependOnInheritedWidgetOfExactType<ConsultantScope>()!.notifier!;

  /// No rebuild dependency; use inside callbacks.
  static ConsultantController read(BuildContext context) =>
      context.getInheritedWidgetOfExactType<ConsultantScope>()!.notifier!;
}
