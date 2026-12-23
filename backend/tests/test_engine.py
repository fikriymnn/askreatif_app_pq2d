import dataclasses
import json
from pathlib import Path

import pytest

from app.engine.odor import Component, mixture_odor_values, odor_values, ov_balance
from app.engine.solver import MIN_FRACTION, renormalize, solve_ov_balance
from app.engine.unifac import UnknownGroupError, activity_coefficients, validate_groups

SEED = {m["name"]: m for m in json.loads(Path("app/seed/materials.json").read_text(encoding="utf-8"))}


def comp(name: str) -> Component:
    m = SEED[name]
    return Component(m["name"], m["mw"], m["psat_pa"], m["odor_threshold_g_m3"], m["unifac_groups"])


HEXANE = {"CH3": 2, "CH2": 4}
BENZENE = {"ACH": 6}
WATER = {"H2O": 1}
ETHANOL = {"CH3": 1, "CH2": 1, "OH": 1}


def gamma_inf(solute, solvent):
    return activity_coefficients([solute, solvent], [1e-5, 1 - 1e-5])[0]


def test_pure_component_is_ideal():
    assert activity_coefficients([SEED["Geraniol"]["unifac_groups"]], [1.0])[0] == pytest.approx(1.0)


def test_isomers_with_same_groups_are_ideal():
    g = activity_coefficients([SEED["Geraniol"]["unifac_groups"], SEED["Nerol"]["unifac_groups"]], [0.3, 0.7])
    assert g == pytest.approx([1.0, 1.0])


@pytest.mark.parametrize(
    "solute, solvent, low, high",
    [
        (BENZENE, WATER, 1500, 4000),  # exp. ≈ 2400
        (ETHANOL, HEXANE, 15, 60),  # exp. ≈ 30–50
        (HEXANE, ETHANOL, 5, 15),  # exp. ≈ 9
    ],
)
def test_infinite_dilution_matches_experiment(solute, solvent, low, high):
    assert low <= gamma_inf(solute, solvent) <= high


def test_unknown_group_is_rejected():
    with pytest.raises(UnknownGroupError):
        validate_groups({"OCH3": 1})


def test_ideal_ptp_reproduces_mata_2006_table_8():
    """Ideal solution, 30 % ethanol: OV ≈ 1258 for all three fragrances, ethanol 731.7."""
    # The paper's own Psat; the seed now holds a newer measured value (4.0 Pa).
    geraniol = dataclasses.replace(comp("Geraniol"), psat=2.67)
    comps = [comp("Limonene"), geraniol, comp("Vanillin"), comp("Ethanol")]
    ov = odor_values(comps, [0.273, 0.188, 0.239, 0.300], [1, 1, 1, 1])
    assert ov[:3] == pytest.approx([1258] * 3, rel=0.02)
    assert ov[3] == pytest.approx(731.7, rel=0.02)


def test_seed_molar_masses_match_groups():
    atoms = {
        "CH3": (1, 3, 0), "CH2": (1, 2, 0), "CH": (1, 1, 0), "C": (1, 0, 0),
        "CH2=CH": (2, 3, 0), "CH=CH": (2, 2, 0), "CH2=C": (2, 2, 0), "CH=C": (2, 1, 0), "C=C": (2, 0, 0),
        "ACH": (1, 1, 0), "AC": (1, 0, 0), "ACCH3": (2, 3, 0), "ACCH2": (2, 2, 0), "ACCH": (2, 1, 0),
        "OH": (0, 1, 1), "H2O": (0, 2, 1), "ACOH": (1, 1, 1), "CH3CO": (2, 3, 1), "CH2CO": (2, 2, 1),
        "CHO": (1, 1, 1), "CH3COO": (2, 3, 2), "CH2COO": (2, 2, 2), "COO": (1, 0, 2),
        "CH3O": (1, 3, 1), "CH2O": (1, 2, 1), "CH-O": (1, 1, 1),
    }
    for m in SEED.values():
        c = h = o = 0
        for g, n in m["unifac_groups"].items():
            dc, dh, do = atoms[g]
            c, h, o = c + dc * n, h + dh * n, o + do * n
        assert m["mw"] == pytest.approx(c * 12.011 + h * 1.008 + o * 15.999, abs=0.6), m["name"]


def test_renormalize_keeps_lower_bound():
    x = renormalize([10, 0.02, 0.02, 0.02], 0.7)
    assert sum(x) == pytest.approx(0.7)
    assert min(x) >= MIN_FRACTION - 1e-12


def test_solver_improves_on_equal_split():
    fr = [comp(n) for n in ("Geraniol", "Iso E Super", "Ambroxan", "Vanillin")]
    sol = [comp("Ethanol"), comp("Water")]
    res = solve_ov_balance(fr, sol, [0.4, 0.6], 0.3)
    assert sum(res.fractions) == pytest.approx(0.7)
    assert min(res.fractions) >= MIN_FRACTION - 1e-12
    _, ov_eq = mixture_odor_values([*fr, *sol], [0.175] * 4 + [0.12, 0.18])
    assert res.score < ov_balance(ov_eq[:4])
