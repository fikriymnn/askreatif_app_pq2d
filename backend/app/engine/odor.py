"""Headspace odour values (Mata, Gomes & Rodrigues, IECR 44 (2005) eq. 7).

OV_i = γ_i · x_i · Psat_i · M_i / (Thr_i · R · T)

Units: Psat in Pa, M in g/mol, Thr in g/m³ → OV dimensionless.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Sequence

from .unifac import REFERENCE_TEMPERATURE, Groups, activity_coefficients

GAS_CONSTANT = 8.314462618  # J/(mol·K)


@dataclass(frozen=True)
class Component:
    name: str
    mw: float  # g/mol
    psat: float  # Pa at 25 °C
    thr: float  # odour threshold in air, g/m³
    groups: Groups = field(default_factory=dict)


def odor_values(
    comps: Sequence[Component],
    x: Sequence[float],
    gammas: Sequence[float],
    temperature: float = REFERENCE_TEMPERATURE,
) -> list[float]:
    rt = GAS_CONSTANT * temperature
    return [g * xi * c.psat * c.mw / (c.thr * rt) for c, xi, g in zip(comps, x, gammas)]


def mixture_odor_values(
    comps: Sequence[Component], x: Sequence[float], temperature: float = REFERENCE_TEMPERATURE
) -> tuple[list[float], list[float]]:
    """(γ, OV) for every component of a mixture, solvents included."""
    gammas = activity_coefficients([c.groups for c in comps], x, temperature)
    return gammas, odor_values(comps, x, gammas, temperature)


def ov_balance(ov: Sequence[float]) -> float:
    """Largest |ln OV_i − mean ln OV|; 0 means all odour values are equal."""
    logs = [math.log(max(v, 1e-30)) for v in ov]
    mean = sum(logs) / len(logs)
    return max(abs(v - mean) for v in logs)
