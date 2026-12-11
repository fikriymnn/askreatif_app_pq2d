"""Note roles (top / heart / base) and their default odour-value weights."""

from __future__ import annotations

ROLES = ("top", "heart", "base")

# Target OV ratio between roles. A starting point for the consultant to tune,
# not a literature value: top notes are meant to read first, so they get twice
# the odour value of heart and base notes.
DEFAULT_ROLE_WEIGHTS: dict[str, float] = {"top": 2.0, "heart": 1.0, "base": 1.0}

# Same thresholds as the Flutter app (lib/classify_note.dart, groupNoteIndices)
TOP_MIN_PSAT_PA = 1.0
HEART_MIN_PSAT_PA = 0.01


def role_from_psat(psat_pa: float) -> str:
    if psat_pa > TOP_MIN_PSAT_PA:
        return "top"
    if psat_pa > HEART_MIN_PSAT_PA:
        return "heart"
    return "base"
