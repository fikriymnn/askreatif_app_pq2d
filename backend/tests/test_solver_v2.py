"""Phase 2: role weights, fraction bounds, dry-down and the solve API."""

import math

import pytest

from app.engine.drydown import DEFAULT_TIMES_S, dry_down
from app.engine.notes import role_from_psat
from app.engine.odor import Component, mixture_odor_values
from app.engine.solver import (
    MAX_SHARE_OF_CONCENTRATE,
    min_fraction_for,
    renormalize,
    solve_ov_balance,
)
from tests.test_engine import comp


# ------------------------------------------------------------------ engine
@pytest.mark.parametrize(
    "x, target, lo, hi",
    [
        ([100, 1, 1, 1, 1, 1], 0.0712, 0.001424, 0.0356),  # big one capped, rest freed
        ([10, 0.02, 0.02, 0.02], 0.7, 0.01, None),
        ([1e-9, 5, 5], 0.3, 0.01, 0.15),
        ([0.0027, 1, 1, 1], 0.7, 0.01, None),
    ],
)
def test_renormalize_respects_both_bounds(x, target, lo, hi):
    out = renormalize(x, target, lo, hi)
    assert sum(out) == pytest.approx(target)
    assert min(out) >= lo - 1e-12
    if hi is not None:
        assert max(out) <= hi + 1e-12


def test_floor_is_relative_at_perfume_dilution():
    assert min_fraction_for(0.7) == 0.01  # Flutter parity at low solvent levels
    assert min_fraction_for(0.05) == pytest.approx(0.001)


def test_equal_weights_match_original_solver():
    fr = [comp(n) for n in ("Geraniol", "Iso E Super", "Ambroxan", "Vanillin")]
    sol = [comp("Ethanol")]
    a = solve_ov_balance(fr, sol, [1.0], 0.3)
    b = solve_ov_balance(fr, sol, [1.0], 0.3, weights=[1, 1, 1, 1])
    assert a.fractions == b.fractions


def test_role_weights_set_the_ov_ratio():
    # 0.7: at 0.5 limonene would need more than the 50 % ceiling of the
    # concentrate to reach twice geraniol's OV.
    fr = [comp(n) for n in ("Limonene", "Geraniol", "Iso E Super")]
    sol = [comp("Ethanol")]
    res = solve_ov_balance(fr, sol, [1.0], 0.7, weights=[2, 1, 1])
    assert res.converged
    _, ov = mixture_odor_values([*fr, *sol], [*res.fractions, 0.7])
    assert ov[0] / ov[1] == pytest.approx(2, rel=0.11)  # converged = each within ±0.05 ln of the mean
    assert ov[1] / ov[2] == pytest.approx(1, rel=0.11)  # converged = each within ±0.05 ln of the mean


def test_unreachable_material_is_capped_not_absorbing_everything():
    weak = Component("weak", 200, 1e-6, 1.0, {"CH3": 2, "CH2": 10})
    fr = [weak, comp("Limonene"), comp("Linalool"), comp("Iso E Super")]
    res = solve_ov_balance(fr, [comp("Ethanol")], [1.0], 0.9)
    fragrant = 0.1
    assert res.fractions[0] <= MAX_SHARE_OF_CONCENTRATE * fragrant + 1e-12
    _, ov = mixture_odor_values([*fr, comp("Ethanol")], [*res.fractions, 0.9])
    logs = [math.log(v) for v in ov[1:4]]
    assert max(logs) - min(logs) < 0.2  # the reachable ones are still balanced


def test_role_from_psat_matches_flutter_thresholds():
    assert [role_from_psat(p) for p in (200, 1.5, 0.5, 0.005)] == ["top", "top", "heart", "base"]


def test_dry_down_ethanol_leaves_first():
    comps = [comp("Limonene"), comp("Galaxolide"), comp("Ethanol")]
    pts = dry_down(comps, [0.02, 0.02, 0.96])
    assert [p.label for p in pts] == [label for _, label in DEFAULT_TIMES_S]
    assert pts[0].remaining_mass_pct == pytest.approx(100)
    masses = [p.remaining_mass_pct for p in pts]
    assert all(a >= b for a, b in zip(masses, masses[1:]))
    after_15 = pts[1]
    assert after_15.mole_fractions[2] < 0.01  # ethanol essentially gone
    assert pts[-1].mole_fractions[1] > pts[-1].mole_fractions[0]  # base outlasts top


def test_pure_ethanol_film_takes_about_ten_minutes():
    pts = dry_down([comp("Ethanol"), comp("Galaxolide")], [1 - 1e-9, 1e-9],
                   times=[(0, "0"), (300, "5"), (900, "15")])
    # seed Psat (Mata 2006) is a little below the 7870 Pa reference, so a bit slower than 600 s
    assert 30 < pts[1].remaining_mass_pct < 70
    assert pts[2].remaining_mass_pct < 1


# --------------------------------------------------------------------- API
def _id(client, name):
    return next(m["id"] for m in client.get("/api/v1/materials", params={"q": name}).json() if m["name"] == name)


def _body(client, **extra):
    names = ("Limonene", "Linalool", "Iso E Super", "Vanillin", "Galaxolide")
    return {
        "fragrance_ids": [_id(client, n) for n in names],
        "solvents": [{"material_id": _id(client, "Ethanol"), "ratio": 1.0}],
        **extra,
    }


def test_solve_by_concentration_and_volume(client):
    r = client.post("/api/v1/calc/solve", json=_body(client, concentration_pct=18, volume_ml=50))
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["concentration_pct"] == pytest.approx(18, abs=0.1)
    assert d["volume_ml"] == 50
    assert sum(c["mass_gram"] for c in d["components"]) == pytest.approx(d["batch_gram"])
    by = {c["name"]: c for c in d["components"]}
    # The parts fill the bottle; the dissolved solid counts as 1 g/ml.
    assert sum(c["mass_gram"] if c["volume_ml"] is None else c["volume_ml"] for c in d["components"]) == pytest.approx(50)
    assert by["Vanillin"]["physical_state"] == "solid" and by["Vanillin"]["volume_ml"] is None
    assert by["Linalool"]["volume_ml"] == pytest.approx(by["Linalool"]["mass_gram"] / 0.86, rel=0.01)
    assert by["Limonene"]["role"] == "top" and by["Limonene"]["target_weight"] == 2
    assert any("Vanillin" in w for w in d["warnings"])
    assert [s["label"] for s in d["dry_down"]] == ["0 min", "15 min", "1 jam", "4 jam", "8 jam"]
    assert d["dry_down"][1]["odor_values"]["Ethanol"] < d["dry_down"][0]["odor_values"]["Ethanol"]
    assert d["engine_version"] == "2.3.1"


def test_role_override_and_custom_weights(client):
    lin = _id(client, "Linalool")
    body = _body(client, total_solvent_fraction=0.5, roles={str(lin): "base"},
                 role_weights={"top": 3}, dry_down=False)
    d = client.post("/api/v1/calc/solve", json=body).json()
    by = {c["name"]: c for c in d["components"]}
    assert by["Linalool"]["role"] == "base" and by["Linalool"]["target_weight"] == 1
    assert by["Limonene"]["target_weight"] == 3
    assert d["dry_down"] == []


@pytest.mark.parametrize(
    "extra",
    [
        {},  # neither solvent fraction nor concentration
        {"total_solvent_fraction": 0.5, "concentration_pct": 18},  # both
        {"total_solvent_fraction": 0.5, "roles": {"1": "middle"}},
        {"total_solvent_fraction": 0.5, "role_weights": {"top": 0}},
    ],
)
def test_solve_validation(client, extra):
    assert client.post("/api/v1/calc/solve", json=_body(client, **extra)).status_code == 422


def test_physical_state_is_validated(client):
    mid = _id(client, "Linalool")
    assert client.patch(f"/api/v1/materials/{mid}", json={"physical_state": "gas"}).status_code == 422
