"""Kadarohman et al., Chemica Isola 5(1) (2025) 23-29: formula F2A3 (OV approach).

Input: Tables 1, 3 and 4. The OV formula and the masses must reproduce the
paper. The activity coefficients do not (see docs/11-perbandingan-jurnal.md):
the engine follows original UNIFAC, checked here against `thermo`.
"""

import json
from pathlib import Path

import pytest
from thermo.unifac import UNIFAC

from app.engine.odor import Component, mixture_odor_values, odor_values
from app.engine.solver import gram_composition
from app.engine.unifac import subgroup_id

SEED = Path(__file__).parents[1] / "app" / "seed" / "materials.json"
GROUPS = {m["name"]: m["unifac_groups"] for m in json.loads(SEED.read_text())}

# name, M, Psat (Pa), Thr (g/m3), x, gamma, OV, gram per 10 g
FRAGRANCES = [
    ("Benzyl Acetate", 150.18, 21.86, 3.32e-4, 0.0936, 0.1714, 64.0081, 0.8638),
    ("Romandolide", 270.36, 0.100, 4.00e-5, 0.3735, 0.6272, 63.8657, 6.2053),
    ("Geraniol", 154.25, 2.67, 2.48e-5, 0.0665, 0.1322, 58.8428, 0.6303),
    ("Cashmeran", 206.32, 1.24, 1.00e-5, 0.0437, 0.1201, 54.2073, 0.5541),
    ("Vanillin", 152.20, 0.016, 1.87e-7, 0.1091, 0.1256, 72.0114, 1.0204),
    ("Javanol", 222.37, 0.030, 2.00e-8, 0.0136, 0.0390, 71.3836, 0.1858),
]
# Water: the paper gives no threshold and a misprinted Psat, so real values are
# used; neither affects the fragrances. M as printed (18.15), for the masses.
SOLVENTS = [
    ("Water", 18.15, 3169.9, 10.0, 0.18, 0.1064, None, 0.2008),
    ("Ethanol", 46.04, 7270.0, 5.53e-2, 0.12, 0.1190, None, 0.3395),
]
ROWS = FRAGRANCES + SOLVENTS
COMPS = [Component(r[0], r[1], r[2], r[3], GROUPS[r[0]]) for r in ROWS]
X = [r[4] for r in ROWS]


def test_ov_formula_reproduces_table_3():
    ov = odor_values(COMPS, X, [r[5] for r in ROWS])
    assert ov[: len(FRAGRANCES)] == pytest.approx([r[6] for r in FRAGRANCES], rel=2e-3)


def test_masses_reproduce_table_4():
    grams = [g["mass_gram"] for g in gram_composition(COMPS, X, 10)]
    assert grams == pytest.approx([r[7] for r in ROWS], abs=2e-4)


def test_gamma_is_original_unifac_not_the_papers():
    gammas, ov = mixture_odor_values(COMPS, X)
    reference = UNIFAC.from_subgroups(
        T=298.15, xs=X, version=0,
        chemgroups=[{subgroup_id(k): n for k, n in c.groups.items()} for c in COMPS],
    ).gammas()
    assert gammas == pytest.approx(reference, rel=1e-9)
    assert gammas == pytest.approx([1.626, 1.342, 1.246, 1.653, 0.786, 1.731, 3.804, 1.372], abs=2e-3)

    # So F2A3 is not balanced: 23x between extremes, against 1.3x in the paper.
    fragrant = ov[: len(FRAGRANCES)]
    assert max(fragrant) / min(fragrant) == pytest.approx(23.2, abs=0.2)
