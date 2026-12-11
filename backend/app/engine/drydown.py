"""Dry-down: how the odour profile changes as the mixture evaporates.

Model (a screening estimate, not a measurement): each component leaves the
liquid film at a Raoult-law rate

    dn_i/dt = −k · γ_i · x_i · Psat_i

with γ from UNIFAC, recomputed as the composition changes. k is a single
film/air-flow constant, calibrated so that a film of pure ethanol (Psat
7870 Pa at 25 °C) is gone in about 10 minutes, roughly what is seen on skin
or a blotter. Absolute times therefore scale with that assumption; the order
in which notes fade and how the balance shifts are the useful output.

Because x_i = n_i / N, the rate per mole is k·γ_i·Psat_i / N, so each step is
integrated exactly as n_i ← n_i · exp(−k γ_i Psat_i Δt / N), which stays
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
            rate = [K * g * c.psat for g, c in zip(gammas, comps)]  # per unit 1/N
            flux = sum(r * xi for r, xi in zip(rate, x))  # dN/dt ÷ (−1)
            dt = t_target - t
            if flux > 0:
                dt = min(dt, 0.15 * total / flux)
            dt = max(dt, 1e-3)
            n = [ni * math.exp(-r * dt / total) for ni, r in zip(n, rate)]
            t += dt
            steps += 1
        total = sum(n)
        x = [ni / total for ni in n] if total > 0 else [0.0] * len(n)
        _, ov = mixture_odor_values(comps, x) if total > 0 else (None, [0.0] * len(n))
        mass = sum(ni * c.mw for ni, c in zip(n, comps))
        out.append(DryDownPoint(t_target, label, 100 * mass / mass0, x, ov))
    return out
