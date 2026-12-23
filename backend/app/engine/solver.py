"""Balance fragrance odour values (generalised Perfumery Ternary Point).

Started as a port of the Flutter solver (lib/engine/ov_solver.dart). Phase 2
adds role weights: the target is OV_i ∝ w_i instead of equal OV, so top notes
can be set to read stronger than heart and base notes. With every weight 1
the result is identical to the original equal-OV solver.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from .odor import Component, mixture_odor_values, ov_balance

MIN_FRACTION = 0.01  # absolute mole-fraction floor (Flutter parity)
MIN_SHARE_OF_CONCENTRATE = 0.02  # floor as a share of the fragrance materials
# Ceiling per material as a share of the concentrate. Without it one material
# whose OV cannot reach the target (often a data problem) absorbs the whole
# formula and every other material ends at the floor.
MAX_SHARE_OF_CONCENTRATE = 0.5


def min_fraction_for(fragrant: float) -> float:
    """Floor per material. At low solvent levels this is the Flutter app's 0.01;
    at real EDP/EDT dilutions (fragrance ≈ 5 mol %) an absolute 0.01 would pin
    every material to an equal split, so the floor becomes 2 % of the concentrate."""
    return min(MIN_FRACTION, MIN_SHARE_OF_CONCENTRATE * fragrant)



def renormalize(
    x: Sequence[float],
    target: float,
    min_fraction: float = MIN_FRACTION,
    max_fraction: float | None = None,
) -> list[float]:
    """Rescale to sum `target` with every value in [min_fraction, max_fraction].

    Values that fall outside are pinned to the bound and the rest rescaled,
    repeated until nothing moves."""
    n = len(x)
    if n == 0:
        return []
    hi = max_fraction if max_fraction is not None else target
    if target <= min_fraction * n or target >= hi * n:
        return [target / n] * n
    out = [v if math.isfinite(v) and v > 0 else min_fraction for v in x]
    pin: list[float | None] = [None] * n
    for _ in range(2 * n + 1):
        free = [i for i in range(n) if pin[i] is None]
        if not free:
            break
        remain = target - sum(v for v in pin if v is not None)
        total = sum(out[i] for i in free)
        for i in free:
            out[i] = out[i] / total * remain
        # Pin one direction per pass: capping a large value frees room for the
        # small ones, so lower-bound pins are only decided once nothing is over.
        over = [i for i in free if out[i] > hi]
        under = [] if over else [i for i in free if out[i] < min_fraction]
        if not over and not under:
            break
        for i in over:
            pin[i] = hi
        for i in under:
            pin[i] = min_fraction
    return [p if p is not None else v for v, p in zip(out, pin)]


@dataclass(frozen=True)
class SolveResult:
    fractions: list[float]  # fragrance mole fractions (sum = 1 − solvent fraction)
    score: float
    iterations: int
    converged: bool


def _target_level(log_ov: Sequence[float], x: Sequence[float], ceiling: float) -> tuple[float, list[int]]:
    """Mean weighted log-OV that the materials are steered towards, and the
    materials that can still reach it.

    A material already at the ceiling and still below the level cannot rise
    any further, so it is left out of the mean; otherwise it drags the target
    down and starves every other material."""
    active = list(range(len(log_ov)))
    while True:
        m = sum(log_ov[i] for i in active) / len(active)
        stuck = [i for i in active if x[i] >= ceiling * (1 - 1e-9) and log_ov[i] < m]
        if not stuck or len(stuck) == len(active):
            return m, active
        active = [i for i in active if i not in stuck]


def solve_ov_balance(
    fragrances: Sequence[Component],
    solvents: Sequence[Component],
    solvent_ratios: Sequence[float],
    total_solvent_fraction: float,
    max_iterations: int = 800,
    tolerance: float = 0.05,
    weights: Sequence[float] | None = None,
) -> SolveResult:
    """Balance ln(OV_i / w_i). `weights` default to 1 (equal odour values)."""
    n = len(fragrances)
    if n < 2:
        raise ValueError("at least two fragrance materials are required")
    w = list(weights) if weights is not None else [1.0] * n
    if len(w) != n or any(not (v > 0) for v in w):
        raise ValueError("weights must be positive, one per fragrance material")
    log_w = [math.log(v) for v in w]
    fragrant = 1.0 - total_solvent_fraction
    solvent_x = [r * total_solvent_fraction for r in solvent_ratios]
    comps = [*fragrances, *solvents]

    # Initial guess inversely proportional to intrinsic odour strength psat/thr
    logs = [math.log(max(c.psat / c.thr, 1e-10)) - lw for c, lw in zip(fragrances, log_w)]
    mean = sum(logs) / n
    x = [math.exp(max(-10.0, min(10.0, -(l - mean)))) for l in logs]
    s = sum(x)
    floor = min_fraction_for(fragrant)
    ceiling = max(MAX_SHARE_OF_CONCENTRATE * fragrant, fragrant / n)
    x = renormalize([v / s * fragrant for v in x], fragrant, floor, ceiling)

    best_x, best, best_reachable = list(x), math.inf, math.inf
    reachable = score = math.inf
    last = best_x
    it = 0
    for it in range(max_iterations):
        _, ov = mixture_odor_values(comps, [*x, *solvent_x])
        log_ov = [math.log(max(v, 1e-30)) - lw for v, lw in zip(ov[:n], log_w)]
        m, active = _target_level(log_ov, x, ceiling)
        score = max(abs(v - m) for v in log_ov)
        reachable, last = max(abs(log_ov[i] - m) for i in active), x
        if score < best:
            best, best_x, best_reachable = score, x, reachable
        if score < tolerance:
            break
        alpha = 0.7 if score > 5 else 0.5 if score > 2 else 0.4
        x = renormalize(
            [xi * math.exp(max(-3.0, min(3.0, -alpha * (lv - m)))) for xi, lv in zip(x, log_ov)],
            fragrant,
            floor,
            ceiling,
        )
    # With a material stuck at the ceiling the score mostly measures that one, so
    # its minimum can be an early step where the others are still unbalanced.
    if best >= tolerance and reachable < best_reachable:
        best, best_x = score, last
    return SolveResult(list(best_x), best, it, best < tolerance)


def weighted_balance(ov: Sequence[float], weights: Sequence[float]) -> float:
    """ov_balance of OV_i / w_i: 0 means every material hits its role target."""
    return ov_balance([v / w for v, w in zip(ov, weights)])


def gram_composition(
    comps: Sequence[Component], x: Sequence[float], batch_gram: float
) -> list[dict]:
    weighted = [xi * c.mw for c, xi in zip(comps, x)]
    total = sum(weighted) or 1.0
    return [
        {"name": c.name, "mole_fraction": xi, "mass_fraction": w / total, "mass_gram": w / total * batch_gram}
        for c, xi, w in zip(comps, x, weighted)
    ]


__all__ = ["MIN_FRACTION", "MAX_SHARE_OF_CONCENTRATE", "MIN_SHARE_OF_CONCENTRATE", "min_fraction_for", "SolveResult", "gram_composition", "ov_balance", "renormalize", "solve_ov_balance", "weighted_balance"]
