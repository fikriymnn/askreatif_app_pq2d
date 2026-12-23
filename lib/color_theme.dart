import 'dart:math';

import 'package:material_ui/material_ui.dart';

/// Colours and type of the whole app.
///
/// One brand colour (the green of the ASKREATIF logo), neutral paper tones, and
/// signal colours. Every other hue on screen is an ABC odour family
/// (`abc_profiles.dart`), so colour always says something about the smell.
class AppTheme {
  // Surfaces
  static const Color bg = Color(0xFFE4ECE6);
  static const Color bgSurface = Color(0xFFF5F9F6);
  static const Color bgCard = Color(0xFFFFFFFF);
  static const Color bgCardHover = Color(0xFFE6EEE8);

  // Brand: the logo's green
  static const Color brand = Color(0xFF184A38);
  static const Color brandTint = Color(0xFFD3E3D9);

  // Text
  static const Color textPrimary = Color(0xFF15231C);
  static const Color textSecondary = Color(0xFF3F5147);
  static const Color textMuted = Color(0xFF55675C);

  // Lines
  static const Color border = Color(0xFFCBD7CE);
  static const Color borderLight = Color(0xFF93A79A);

  // Signals
  static const Color warn = Color(0xFF855600);
  static const Color warnTint = Color(0xFFFFF1CF);
  static const Color danger = Color(0xFFA1291F);
  static const Color dangerTint = Color(0xFFFBE3DF);
  static const Color info = Color(0xFF1F5D78);
  static const Color star = Color(0xFFC98A00);

  // Note roles and solvent, the same in every panel
  static const Color roleTop = Color(0xFF4B7519);
  static const Color roleHeart = Color(0xFFA23A60);
  static const Color roleBase = Color(0xFF6B4A33);
  static const Color solvent = Color(0xFF2B6A8A);

  /// One line per material in charts (up to 12 materials).
  static const List<Color> series = [
    Color(0xFF1C6B50),
    Color(0xFFBF4A2C),
    Color(0xFF2B6A8A),
    Color(0xFFA23A60),
    Color(0xFF8F6500),
    Color(0xFF66509A),
    Color(0xFF6E8F1F),
    Color(0xFF6B4A33),
    Color(0xFF128383),
    Color(0xFFCB7400),
    Color(0xFF5B6470),
    Color(0xFFA8449A),
  ];

  static const String font = 'Gantari';

  /// Digits of equal width, so columns of numbers line up; also covers γ.
  static const String figureFont = 'Roboto';

  static const double radius = 6;
}

/// [c] darkened just enough to be readable as text on a light surface.
/// The ABC family colours include pale ones (Dairy, Light floral, Musk).
Color readable(Color c) {
  var h = HSLColor.fromColor(c);
  while (_contrastOnWhite(h.toColor()) < 5 && h.lightness > 0.05) {
    h = h.withLightness(max(0, h.lightness - 0.03));
  }
  return h.toColor();
}

double _contrastOnWhite(Color c) => 1.05 / (c.computeLuminance() + 0.05);

ThemeData appTheme() {
  final scheme = ColorScheme.fromSeed(seedColor: AppTheme.brand).copyWith(
    primary: AppTheme.brand,
    onPrimary: Colors.white,
    primaryContainer: AppTheme.brandTint,
    onPrimaryContainer: AppTheme.brand,
    secondaryContainer: AppTheme.brandTint,
    onSecondaryContainer: AppTheme.brand,
    error: AppTheme.danger,
    surface: AppTheme.bgSurface,
    onSurface: AppTheme.textPrimary,
    onSurfaceVariant: AppTheme.textSecondary,
    surfaceContainerLowest: AppTheme.bgCard,
    surfaceContainerLow: AppTheme.bgSurface,
    surfaceContainer: AppTheme.bgSurface,
    surfaceContainerHigh: AppTheme.bgCard,
    surfaceContainerHighest: AppTheme.bgCardHover,
    outline: AppTheme.borderLight,
    outlineVariant: AppTheme.border,
    surfaceTint: Colors.transparent,
  );
  final shape = RoundedRectangleBorder(borderRadius: BorderRadius.circular(AppTheme.radius));
  const label = TextStyle(fontFamily: AppTheme.font, fontSize: 14, fontWeight: FontWeight.w600);
  // Gantari is already open; Material's extra tracking makes it look loose.
  const even = TextStyle(letterSpacing: 0);
  const text = TextTheme(
    headlineSmall: even,
    titleLarge: even,
    titleMedium: even,
    titleSmall: even,
    bodyLarge: even,
    bodyMedium: even,
    bodySmall: even,
    labelLarge: even,
    labelMedium: even,
    labelSmall: even,
  );
  return ThemeData(
    useMaterial3: true,
    colorScheme: scheme,
    textTheme: text,
    fontFamily: AppTheme.font,
    fontFamilyFallback: const [AppTheme.figureFont],
    scaffoldBackgroundColor: AppTheme.bg,
    visualDensity: VisualDensity.adaptivePlatformDensity,
    appBarTheme: const AppBarTheme(
      centerTitle: false,
      backgroundColor: AppTheme.bg,
      foregroundColor: AppTheme.textPrimary,
      surfaceTintColor: Colors.transparent,
      titleTextStyle: TextStyle(
        fontFamily: AppTheme.font,
        color: AppTheme.textPrimary,
        fontSize: 22,
        fontWeight: FontWeight.w600,
      ),
    ),
    iconButtonTheme: IconButtonThemeData(style: IconButton.styleFrom(shape: shape)),
    dividerTheme: const DividerThemeData(color: AppTheme.border, thickness: 1, space: 1),
    filledButtonTheme: FilledButtonThemeData(style: FilledButton.styleFrom(shape: shape, textStyle: label)),
    outlinedButtonTheme: OutlinedButtonThemeData(
      style: OutlinedButton.styleFrom(
        shape: shape,
        textStyle: label,
        side: const BorderSide(color: AppTheme.borderLight),
      ),
    ),
    textButtonTheme: TextButtonThemeData(style: TextButton.styleFrom(shape: shape, textStyle: label)),
    segmentedButtonTheme: SegmentedButtonThemeData(style: SegmentedButton.styleFrom(shape: shape)),
    floatingActionButtonTheme: FloatingActionButtonThemeData(
      backgroundColor: AppTheme.brand,
      foregroundColor: Colors.white,
      elevation: 0,
      highlightElevation: 0,
      hoverElevation: 0,
      focusElevation: 0,
      shape: shape,
      extendedTextStyle: label,
    ),
    chipTheme: ChipThemeData(
      shape: shape,
      backgroundColor: AppTheme.bgCard,
      selectedColor: AppTheme.brandTint,
      side: const BorderSide(color: AppTheme.border),
      labelStyle: const TextStyle(fontFamily: AppTheme.font, color: AppTheme.textPrimary, fontSize: 13),
    ),
    dialogTheme: DialogThemeData(backgroundColor: AppTheme.bgSurface, shape: shape),
    navigationBarTheme: NavigationBarThemeData(
      indicatorShape: shape,
      elevation: 0,
      labelTextStyle: const WidgetStatePropertyAll(
        TextStyle(fontFamily: AppTheme.font, fontSize: 12, fontWeight: FontWeight.w500, color: AppTheme.textPrimary),
      ),
    ),
    navigationRailTheme: NavigationRailThemeData(indicatorShape: shape),
    sliderTheme: const SliderThemeData(
      trackHeight: 3,
      activeTrackColor: AppTheme.brand,
      inactiveTrackColor: AppTheme.border,
      thumbColor: AppTheme.brand,
      activeTickMarkColor: Colors.transparent,
      inactiveTickMarkColor: Colors.transparent,
      thumbShape: RoundSliderThumbShape(enabledThumbRadius: 7, elevation: 0, pressedElevation: 0),
    ),
    tooltipTheme: const TooltipThemeData(
      decoration: BoxDecoration(color: AppTheme.textPrimary, borderRadius: BorderRadius.all(Radius.circular(4))),
      textStyle: TextStyle(fontFamily: AppTheme.font, color: Colors.white, fontSize: 12.5),
    ),
  );
}
