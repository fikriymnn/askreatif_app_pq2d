"""Balance fragrance odour values (generalised Perfumery Ternary Point).

Port of the Flutter app's solver (lib/engine/ov_solver.dart) so both give
the same answers; Phase 2 of the roadmap replaces the objective.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from .odor import Component, mixture_odor_values, ov_balance

MIN_FRACTION = 0.01


def renormalize(x: Sequence[float], target: float, min_fraction: float = MIN_FRACTION) -> list[float]:
    """Rescale to sum `target`, every value ≥ min_fraction (iteratively pinned)."""
    n = len(x)
    if n == 0:
        return []
    if target <= min_fraction * n:
        return [target / n] * n
    out = [v if math.isfinite(v) and v > min_fraction else min_fraction for v in x]
    pinned = [v <= min_fraction for v in out]
    while True:
        k = sum(pinned)
        if k == n:
            return [target / n] * n
        remain = target - k * min_fraction
        free = sum(v for v, p in zip(out, pinned) if not p)
        changed = False
        for i in range(n):
            if pinned[i]:
                continue
            out[i] = out[i] / free * remain
            if out[i] < min_fraction:
                pinned[i] = changed = True
        if not changed:
            break
    return [min_fraction if p else v for v, p in zip(out, pinned)]


@dataclass(frozen=True)
class SolveResult:
    fractions: list[float]  # fragrance mole fractions (sum = 1 − solvent fraction)
    score: float
    iterations: int
    converged: bool


def solve_ov_balance(
    fragrances: Sequence[Component],
    solvents: Sequence[Component],
    solvent_ratios: Sequence[float],
    total_solvent_fraction: float,
    max_iterations: int = 800,
    tolerance: float = 0.05,
) -> SolveResult:
    n = len(fragrances)
    if n < 2:
        raise ValueError("at least two fragrance materials are required")
    fragrant = 1.0 - total_solvent_fraction
    solvent_x = [r * total_solvent_fraction for r in solvent_ratios]
    comps = [*fragrances, *solvents]

    # Initial guess inversely proportional to intrinsic odour strength psat/thr
    logs = [math.log(max(c.psat / c.thr, 1e-10)) for c in fragrances]
    mean = sum(logs) / n
    x = [math.exp(max(-10.0, min(10.0, -(l - mean)))) for l in logs]
    s = sum(x)
    x = renormalize([v / s * fragrant for v in x], fragrant)

    best_x, best = list(x), math.inf
    it = 0
    for it in range(max_iterations):
        _, ov = mixture_odor_values(comps, [*x, *solvent_x])
        log_ov = [math.log(max(v, 1e-30)) for v in ov[:n]]
        m = sum(log_ov) / n
        score = max(abs(v - m) for v in log_ov)
        if score < best:
            best, best_x = score, list(x)
        if score < tolerance:
            break
        alpha = 0.7 if score > 5 else 0.5 if score > 2 else 0.4
        x = renormalize(
            [xi * math.exp(max(-3.0, min(3.0, -alpha * (lv - m)))) for xi, lv in zip(x, log_ov)],
            fragrant,
        )
    return SolveResult(best_x, best, it, best < tolerance)


def gram_composition(
    comps: Sequence[Component], x: Sequence[float], batch_gram: float
) -> list[dict]:
    weighted = [xi * c.mw for c, xi in zip(comps, x)]
    total = sum(weighted) or 1.0
    return [
        {"name": c.name, "mole_fraction": xi, "mass_fraction": w / total, "mass_gram": w / total * batch_gram}
        for c, xi, w in zip(comps, x, weighted)
    ]


__all__ = ["MIN_FRACTION", "SolveResult", "gram_composition", "ov_balance", "renormalize", "solve_ov_balance"]
