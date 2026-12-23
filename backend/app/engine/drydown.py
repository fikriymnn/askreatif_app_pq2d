"""Dry-down: how the odour profile changes as the mixture evaporates.

Model (a screening estimate, not a measurement): each component leaves the
liquid film at a Raoult-law rate

    dn_i/dt = −k · γ_i · x_i · Psat_i − a_i · n_i

with γ from UNIFAC, recomputed as the composition changes. k is a single
film/air-flow constant, calibrated so that a film of pure ethanol (Psat
7870 Pa at 25 °C) is gone in about 10 minutes, roughly what is seen on skin
or a blotter. Absolute times therefore scale with that assumption; the order
in which notes fade and how the balance shifts are the useful output.

a_i is absorption into the skin, 1.32·(M/100)^−2.7 per hour (Kasting &
Saiyasombati, Int. J. Cosmet. Sci. 2001, 23, 49, Table II). The fit covers
122–268 g/mol, so it is not applied to the light solvents. Against the release
from skin measured by Vuilleumier et al. (Int. J. Cosmet. Sci. 1995, 17, 61)
the model is within about 14 percentage points (RMS) without refitting k.

lib/evaporation.dart is the same model for the offline calculator.

Because x_i = n_i / N, the rate per mole is k·γ_i·Psat_i / N, so each step is
integrated as n_i ← n_i · exp(−(k γ_i Psat_i / N + a_i) Δt), which stays
stable however fast a component evaporates. Δt is limited so N changes by at
most ~15 % per step.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from .odor import Component, mixture_odor_values

REFERENCE_PSAT_PA = 7870.0  # ethanol at 25 °C
REFERENCE_DRY_SECONDS = 600.0
K = 1.0 / (REFERENCE_PSAT_PA * REFERENCE_DRY_SECONDS)  # mol / (Pa · s) per unit film

ABSORPTION_MIN_MW = 100.0  # g/mol


def skin_absorption_rate(mw: float) -> float:
    """First-order absorption into the skin, 1/s."""
    return 0.0 if mw < ABSORPTION_MIN_MW else 1.32 * (mw / 100) ** -2.7 / 3600


DEFAULT_TIMES_S: tuple[tuple[float, str], ...] = (
    (0, "0 min"),
    (15 * 60, "15 min"),
    (60 * 60, "1 jam"),
    (4 * 3600, "4 jam"),
    (8 * 3600, "8 jam"),
)


@dataclass(frozen=True)
class DryDownPoint:
    t_seconds: float
    label: str
    remaining_mass_pct: float
    mole_fractions: list[float]
    odor_values: list[float]


def dry_down(
    comps: Sequence[Component],
    x0: Sequence[float],
    times: Sequence[tuple[float, str]] = DEFAULT_TIMES_S,
    max_steps: int = 20000,
) -> list[DryDownPoint]:
    n = [max(v, 0.0) for v in x0]
    absorbed = [skin_absorption_rate(c.mw) for c in comps]
    mass0 = sum(ni * c.mw for ni, c in zip(n, comps)) or 1.0
    out: list[DryDownPoint] = []
    t = 0.0
    steps = 0
    for t_target, label in sorted(times):
        while t < t_target and steps < max_steps:
            total = sum(n)
            if total <= 1e-12:
                t = t_target
                break
            x = [ni / total for ni in n]
            gammas, _ = mixture_odor_values(comps, x)
            rate = [K * g * c.psat / total + a for g, c, a in zip(gammas, comps, absorbed)]  # 1/s
            flux = sum(r * xi for r, xi in zip(rate, x))  # −dN/dt ÷ N
            dt = t_target - t
            if flux > 0:
                dt = min(dt, 0.15 / flux)
            dt = max(dt, 1e-3)
            n = [ni * math.exp(-r * dt) for ni, r in zip(n, rate)]
            t += dt
            steps += 1
        total = sum(n)
        x = [ni / total for ni in n] if total > 0 else [0.0] * len(n)
        _, ov = mixture_odor_values(comps, x) if total > 0 else (None, [0.0] * len(n))
        mass = sum(ni * c.mw for ni, c in zip(n, comps))
        out.append(DryDownPoint(t_target, label, 100 * mass / mass0, x, ov))
    return out
