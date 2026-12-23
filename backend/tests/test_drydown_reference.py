"""Dry-down against the release from human skin measured by Vuilleumier,
Flament & Sauvegrain, Int. J. Cosmet. Sci. 1995, 17, 61, Table VI, Vector A
(mean of two trials), 10 µl of a 10 % solution in alcohol.

Three materials of the mixture have no exact UNIFAC groups here and use those
of a similar molecule (marked *); they are in the film but not compared.
Vapour pressures at 30 °C: Kasting & Saiyasombati 2001, Table I (torr).
"""
import json
import math
from pathlib import Path

import pytest

from app.engine import drydown
from app.engine.drydown import dry_down, skin_absorption_rate
from app.engine.odor import Component

SEED = {m["name"]: m["unifac_groups"]
        for m in json.loads((Path(__file__).parents[1] / "app/seed/materials.json").read_text(encoding="utf-8"))}
# name, M, Psat (torr), % of the mixture, groups
VECTOR_A = [
    ("linalool", 154.25, 0.13, 9.8, SEED["Linalool"]),
    ("dihydromyrcenol", 156.27, 0.19, 0.98, {"CH2=CH": 1, "CH": 1, "CH3": 3, "CH2": 3, "C": 1, "OH": 1}),
    ("citronellol", 156.27, 0.028, 19.61, SEED["Citronellol"]),
    ("hexyl cinnamaldehyde", 216.32, 0.00088, 9.8, SEED["Alpha Hexyl Cinnamaldehyde"]),
    ("10-undecenal", 168.3, 0.093, 0.98, {"CH2=CH": 1, "CH2": 8, "CHO": 1}),
    ("phenylethanol", 122.2, 0.039, 19.61, {"ACH": 5, "ACCH2": 1, "CH2": 1, "OH": 1}),
    ("cinnamic alcohol", 134.2, 0.005, 9.8, {"ACH": 5, "AC": 1, "CH=CH": 1, "CH2": 1, "OH": 1}),
    ("p-menthan-7-ol", 156.27, 0.019, 13.73, {"CH3": 2, "CH": 3, "CH2": 5, "OH": 1}),
    ("damascone*", 192.3, 0.032, 5.88, SEED["a- ionone"]),
    ("trichlorophenylethyl acetate*", 267.5, 0.0029, 3.93, SEED["Benzyl Acetate"]),
    ("mpcc*", 192.3, 0.010, 5.88, SEED["Lily Aldehyde"]),
]
# µg/l in the air stream (5 l/h): first 15 min, then seven samples of 1 h
RELEASE = {
    "linalool": [19.39, 7.66, 0.605, 0.104, 0.070, 0.026, 0.016, 0.009],
    "citronellol": [5.54, 12.38, 4.086, 0.882, 0.553, 0.204, 0.115, 0.043],
    "phenylethanol": [10.04, 6.30, 1.077, 0.180, 0.094, 0.019, 0.011, 0.012],
    "p-menthan-7-ol": [2.71, 8.70, 3.368, 1.082, 0.711, 0.274, 0.158, 0.056],
    "hexyl cinnamaldehyde": [0.02, 0.11, 0.163, 0.218, 0.220, 0.193, 0.235, 0.223],
}


def _evaporated_pct() -> list[list[float]]:
    """% of each material evaporated after 0.25, 1.25, 2.25 … 7.25 h."""
    comps = [Component(n, mw, torr * 133.322, 1.0, g) for n, mw, torr, _, g in VECTOR_A]
    comps.append(Component("Ethanol", 46.07, 10400, 1.0, SEED["Ethanol"]))
    n0 = [pct * 10 / mw for _, mw, _, pct, _ in VECTOR_A] + [7900 / 46.07]  # µmol
    fine = [i / 60 for i in range(0, 7 * 60 + 16)]
    pts = dry_down(comps, [v / sum(n0) for v in n0], [(h * 3600, "") for h in fine])
    left = []
    m0 = sum(n * c.mw for n, c in zip(n0, comps))
    for p in pts:
        total = p.remaining_mass_pct / 100 * m0 / sum(x * c.mw for x, c in zip(p.mole_fractions, comps))
        left.append([x * total for x in p.mole_fractions])
    out, cum = [], [0.0] * len(comps)
    for k in range(1, len(fine)):
        for i, c in enumerate(comps):
            lost = left[k - 1][i] - left[k][i]
            kept = math.sqrt(max(left[k - 1][i] * left[k][i], 0.0))
            cum[i] += lost - kept * skin_absorption_rate(c.mw) * 60
        if (k - 15) % 60 == 0:
            out.append([100 * a / b for a, b in zip(cum, n0)])
    return out


def _rms(model) -> float:
    sq = []
    for i, (name, _, _, pct, _) in enumerate(VECTOR_A):
        if name not in RELEASE:
            continue
        got, applied = 0.0, pct * 10  # µg
        for j, c in enumerate(RELEASE[name]):
            got += c * (1.25 if j == 0 else 5)
            sq.append((model[j][i] - 100 * got / applied) ** 2)
    return math.sqrt(sum(sq) / len(sq))


def test_absorption_rate_is_the_published_fit():
    assert skin_absorption_rate(100) * 3600 == pytest.approx(1.32)
    assert skin_absorption_rate(154.25) * 3600 == pytest.approx(0.41, abs=0.005)
    assert skin_absorption_rate(46.07) == 0


def test_dry_down_follows_the_measured_release_from_skin(monkeypatch):
    with_skin = _rms(_evaporated_pct())
    monkeypatch.setattr(drydown, "skin_absorption_rate", lambda mw: 0.0)
    monkeypatch.setitem(globals(), "skin_absorption_rate", lambda mw: 0.0)
    without = _rms(_evaporated_pct())
    assert with_skin < 20  # percentage points
    assert with_skin < without
