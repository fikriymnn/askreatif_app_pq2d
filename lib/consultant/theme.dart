import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

/// Consultant mode uses the same theme as the rest of the app.
ThemeData consultantTheme() => appTheme();

/// Window-size classes (Material 3 guidance).
enum WindowSize { compact, medium, expanded }

WindowSize windowSizeOf(BuildContext context) {
  final w = MediaQuery.sizeOf(context).width;
  if (w < 600) return WindowSize.compact;
  if (w < 840) return WindowSize.medium;
  return WindowSize.expanded;
}

/// Accent per ABC family letter; the same colours as the calculator.
/// For text use [readable] on it: some families are pale.
Color familyColor(String? code) {
  if (code == null || code.isEmpty) return AppTheme.textMuted;
  return abcFamily(code.toUpperCase()).color;
}

Color roleColor(String role) => switch (role) {
      'top' => AppTheme.roleTop,
      'heart' => AppTheme.roleHeart,
      _ => AppTheme.roleBase,
    };
