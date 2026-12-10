"""UNIFAC activity coefficients (original UNIFAC, Hansen et al. 1991).

Group volume/area (R, Q) and interaction parameters (a_mn) come from the
`thermo` package (UFSG / UFIP), so they are never typed by hand. Group names
are the ones used by the ASKREATIF material database (same as the Flutter app).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from typing import Mapping, Sequence

from thermo.unifac import UFIP, UFSG

REFERENCE_TEMPERATURE = 298.15  # K

# thermo names two different subgroups "CHO" (aldehyde, main group 10, and
# ether CH–O, main group 13), so the ambiguous ones are pinned explicitly.
_EXPLICIT_SUBGROUP_IDS = {"CHO": 20, "CH-O": 26}


class UnknownGroupError(ValueError):
    pass


@lru_cache(maxsize=None)
def subgroup_id(name: str) -> int:
    """thermo subgroup id for a group name used in the material database."""
    if name in _EXPLICIT_SUBGROUP_IDS:
        return _EXPLICIT_SUBGROUP_IDS[name]
    matches = [sid for sid, sg in UFSG.items() if sg.group == name]
    if len(matches) != 1:
        raise UnknownGroupError(f"UNIFAC group '{name}' is unknown or ambiguous")
    return matches[0]


def group_rq(name: str) -> tuple[float, float]:
    sg = UFSG[subgroup_id(name)]
    return sg.R, sg.Q


def interaction(m: str, n: str) -> float:
    """a_mn in K, used as Ψ_mn = exp(−a_mn / T)."""
    mm = UFSG[subgroup_id(m)].main_group_id
    nn = UFSG[subgroup_id(n)].main_group_id
    if mm == nn:
        return 0.0
    try:
        return UFIP[mm][nn]
    except KeyError as exc:  # pair not parameterised in original UNIFAC
        raise UnknownGroupError(f"No UNIFAC interaction parameter for {m}–{n}") from exc


Groups = Mapping[str, int]


def validate_groups(groups: Groups) -> None:
    for g in groups:
        subgroup_id(g)


@dataclass(frozen=True)
class UnifacTerms:
    ln_gamma_c: list[float]
    ln_gamma_r: list[float]

    @property
    def gammas(self) -> list[float]:
        return [math.exp(c + r) for c, r in zip(self.ln_gamma_c, self.ln_gamma_r)]


def unifac_terms(
    groups: Sequence[Groups],
    x: Sequence[float],
    temperature: float = REFERENCE_TEMPERATURE,
) -> UnifacTerms:
    n = len(groups)
    if n != len(x):
        raise ValueError("groups and x must have the same length")

    # --- combinatorial part -------------------------------------------------
    r = [sum(c * group_rq(g)[0] for g, c in gr.items()) for gr in groups]
    q = [sum(c * group_rq(g)[1] for g, c in gr.items()) for gr in groups]
    r_bar = sum(xi * ri for xi, ri in zip(x, r))
    q_bar = sum(xi * qi for xi, qi in zip(x, q))
    ln_c = []
    for i in range(n):
        v, f = r[i] / r_bar, q[i] / q_bar
        ln_c.append(1 - v + math.log(v) - 5 * q[i] * (1 - v / f + math.log(v / f)))

    # --- residual part ------------------------------------------------------
    all_groups = list(dict.fromkeys(g for gr in groups for g in gr))
    qk = {g: group_rq(g)[1] for g in all_groups}
    psi = {
        m: {k: math.exp(-interaction(m, k) / temperature) for k in all_groups}
        for m in all_groups
    }

    def ln_gamma_groups(gs: list[str], theta: dict[str, float]) -> dict[str, float]:
        out = {}
        for k in gs:
            s1 = sum(theta[m] * psi[m][k] for m in gs)
            s2 = sum(
                theta[m] * psi[k][m] / sum(theta[nn] * psi[nn][m] for nn in gs)
                for m in gs
            )
            out[k] = qk[k] * (1 - math.log(s1) - s2)
        return out

    def theta_of(counts: dict[str, float]) -> dict[str, float]:
        total = sum(counts.values())
        xm = {g: c / total for g, c in counts.items()}
        s = sum(qk[g] * xm[g] for g in counts)
        return {g: qk[g] * xm[g] / s for g in counts}

    mix_counts = {g: 0.0 for g in all_groups}
    for gr, xi in zip(groups, x):
        for g, c in gr.items():
            mix_counts[g] += c * xi
    ln_mix = ln_gamma_groups(all_groups, theta_of(mix_counts))

    ln_r = []
    for gr in groups:
        gs = list(gr)
        ln_pure = ln_gamma_groups(gs, theta_of({g: float(c) for g, c in gr.items()}))
        ln_r.append(sum(c * (ln_mix[g] - ln_pure[g]) for g, c in gr.items()))

    return UnifacTerms(ln_c, ln_r)


def activity_coefficients(
    groups: Sequence[Groups], x: Sequence[float], temperature: float = REFERENCE_TEMPERATURE
) -> list[float]:
    return unifac_terms(groups, x, temperature).gammas
