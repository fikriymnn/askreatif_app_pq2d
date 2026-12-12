"""ABC odour profile of a mixture's headspace.

Each material carries a profile: the share of its odour in each ABC family
(letter → %, totals 100). The headspace profile weights every material by its
odour value, so a family's share follows what is actually smelled:

    ABC[k] = Σ_i OV_i · C_i[k] / 100        →  normalised to 100 %

Using OV (γ·x·Psat·M / RT·Thr) instead of an empirical impact number keeps
the profile consistent with the solver and the dry-down model; evaluated on
the dry-down odour values it shows how the character shifts over time.
"""

from __future__ import annotations

from typing import Mapping, Sequence

LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

Profile = Mapping[str, float]


def normalise_profile(profile: Mapping[str, float]) -> dict[str, float]:
    """Upper-case letters A–Z, drop zeros, scale to total 100."""
    out: dict[str, float] = {}
    for key, value in profile.items():
        letter = str(key).strip().upper()
        if len(letter) != 1 or letter not in LETTERS:
            raise ValueError(f"'{key}' is not an ABC letter A–Z")
        if value < 0:
            raise ValueError(f"share for {letter} must not be negative")
        if value > 0:
            out[letter] = out.get(letter, 0.0) + float(value)
    total = sum(out.values())
    if total <= 0:
        raise ValueError("an ABC profile needs at least one positive share")
    return {k: round(v * 100 / total, 4) for k, v in sorted(out.items())}


def profile_or_family(profile: Profile | None, family: str | None) -> dict[str, float]:
    """The material's profile, or 100 % of its main family when no profile is set."""
    if profile:
        return dict(profile)
    return {family: 100.0} if family else {}


def headspace_abc(odor_values: Sequence[float], profiles: Sequence[Profile]) -> dict[str, float]:
    """ABC letter → % of the headspace, sorted largest first. Empty if nothing is smelled."""
    acc: dict[str, float] = {}
    for ov, prof in zip(odor_values, profiles):
        if not (ov > 0) or not prof:
            continue
        for letter, share in prof.items():
            if share > 0:
                acc[letter] = acc.get(letter, 0.0) + ov * share / 100
    total = sum(acc.values())
    if total <= 0:
        return {}
    return dict(sorted(((k, v * 100 / total) for k, v in acc.items()), key=lambda kv: -kv[1]))


def family_share(profile: Profile | None, family: str | None, letter: str) -> float:
    """% of `letter` in a material's odour (main family counts as 100 % without a profile)."""
    return profile_or_family(profile, family).get(letter.upper(), 0.0)
