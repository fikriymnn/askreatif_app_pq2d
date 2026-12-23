/// Top / heart / base role of a material from its vapour pressure.
///
/// One set of thresholds for the whole app, the same as the backend
/// (`backend/app/engine/notes.py`), so every panel and the consultant
/// mode agree on a material's role.
library;

/// Psat above this (Pa at 25 °C) is a top note.
const double topMinPsatPa = 1.0;

/// Psat above this (Pa at 25 °C), up to [topMinPsatPa], is a heart note.
const double heartMinPsatPa = 0.01;

/// Note role from Psat alone (the consultant mode has its own `NoteRole`,
/// which can also be set by hand; its `fromPsat` uses these thresholds).
enum PsatRole { top, heart, base }

/// Role of a material whose saturation vapour pressure is [psatPa] Pa at 25 °C.
PsatRole psatRole(double psatPa) {
  if (psatPa > topMinPsatPa) return PsatRole.top;
  if (psatPa > heartMinPsatPa) return PsatRole.heart;
  return PsatRole.base;
}
