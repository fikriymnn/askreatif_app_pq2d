import 'package:askreatif_app/abc_profiles.dart';
import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

/// Material 3 theme in the app's existing deep-green palette.
ThemeData consultantTheme() {
  final scheme = ColorScheme.fromSeed(
    seedColor: AppTheme.green800,
    brightness: Brightness.dark,
  ).copyWith(
    primary: AppTheme.green400,
    onPrimary: AppTheme.bg,
    primaryContainer: AppTheme.green900,
    onPrimaryContainer: AppTheme.green100,
    secondaryContainer: AppTheme.bgCardHover,
    onSecondaryContainer: AppTheme.green100,
    surface: AppTheme.bg,
    onSurface: AppTheme.textPrimary,
    onSurfaceVariant: AppTheme.textSecondary,
    surfaceContainerLowest: AppTheme.bg,
    surfaceContainerLow: AppTheme.bgSurface,
    surfaceContainer: AppTheme.bgSurface,
    surfaceContainerHigh: AppTheme.bgCard,
    surfaceContainerHighest: AppTheme.bgCardHover,
    outline: AppTheme.borderLight,
    outlineVariant: AppTheme.border,
  );
  return ThemeData(
    useMaterial3: true,
    colorScheme: scheme,
    scaffoldBackgroundColor: AppTheme.bg,
    visualDensity: VisualDensity.adaptivePlatformDensity,
  );
}

/// Window-size classes (Material 3 guidance).
enum WindowSize { compact, medium, expanded }

WindowSize windowSizeOf(BuildContext context) {
  final w = MediaQuery.sizeOf(context).width;
  if (w < 600) return WindowSize.compact;
  if (w < 840) return WindowSize.medium;
  return WindowSize.expanded;
}

/// Accent per ABC family letter; the same colours as the calculator.
Color familyColor(String? code) {
  if (code == null || code.isEmpty) return AppTheme.textMuted;
  return abcFamily(code.toUpperCase()).color;
}

Color roleColor(String role) => switch (role) {
      'top' => const Color(0xFFFFD54F),
      'heart' => const Color(0xFFF48FB1),
      _ => const Color(0xFFBCAAA4),
    };
