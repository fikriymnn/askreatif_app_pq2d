import 'package:material_ui/material_ui.dart';

import 'consultant_scope.dart';
import 'theme.dart';

/// Pushes a consultant page. Routes are siblings of the shell in the
/// navigator, so the scope and theme are re-applied around each page.
Future<T?> pushConsultant<T>(BuildContext context, Widget page) {
  final controller = ConsultantScope.read(context);
  return Navigator.of(context).push<T>(
    MaterialPageRoute(
      builder: (_) => ConsultantScope(
        controller: controller,
        child: Theme(data: consultantTheme(), child: page),
      ),
    ),
  );
}

/// Replaces the current consultant page (e.g. form → next step), so back
/// skips the finished step.
Future<T?> replaceConsultant<T>(BuildContext context, Widget page) {
  final controller = ConsultantScope.read(context);
  return Navigator.of(context).pushReplacement<T, void>(
    MaterialPageRoute(
      builder: (_) => ConsultantScope(
        controller: controller,
        child: Theme(data: consultantTheme(), child: page),
      ),
    ),
  );
}
