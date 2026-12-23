"""Phase 5: ABC odour profiles and the headspace profile."""

import json
from pathlib import Path

import pytest

from app.engine.headspace import family_share, headspace_abc, normalise_profile


def _id(client, name):
    return next(m["id"] for m in client.get("/api/v1/materials", params={"q": name}).json() if m["name"] == name)


# ------------------------------------------------------------------ engine
def test_normalise_profile_scales_to_100_and_uppercases():
    assert normalise_profile({"r": 7, "C": 2, "f": 1, "G": 0}) == {"C": 20.0, "F": 10.0, "R": 70.0}


@pytest.mark.parametrize("bad", [{}, {"R": 0}, {"RR": 50}, {"1": 50}, {"R": -5, "C": 10}])
def test_normalise_profile_rejects_bad_input(bad):
    with pytest.raises(ValueError):
        normalise_profile(bad)


def test_headspace_weights_profiles_by_odour_value():
    hs = headspace_abc([300, 100], [{"C": 100}, {"R": 50, "C": 50}])
    assert hs == pytest.approx({"C": 87.5, "R": 12.5})
    assert list(hs) == ["C", "R"]  # largest first


def test_headspace_ignores_faded_materials_and_empty_profiles():
    assert headspace_abc([0, 50, 10], [{"C": 100}, {"W": 100}, {}]) == {"W": 100.0}
    assert headspace_abc([0, 0], [{"C": 100}, {"W": 100}]) == {}


def test_family_share_falls_back_to_main_family():
    assert family_share(None, "W", "w") == 100
    assert family_share({"W": 70, "Y": 30}, "W", "Y") == 30
    assert family_share(None, None, "W") == 0


# ------------------------------------------------------------------ API
def test_every_seeded_material_has_a_profile(client):
    seeded = {m["name"] for m in json.loads(Path("app/seed/materials.json").read_text(encoding="utf-8"))}
    mats = [m for m in client.get("/api/v1/materials").json() if m["name"] in seeded]  # others: made by tests
    assert len(mats) == len(seeded)
    assert all(m["abc_profile"] and sum(m["abc_profile"].values()) == pytest.approx(100) for m in mats)


def test_family_filter_uses_profiles_largest_share_first(client):
    rows = client.get("/api/v1/materials", params={"family": "c"}).json()
    names = [m["name"] for m in rows]
    assert set(names[:2]) == {"Limonene", "Citral"}  # C 90 each
    assert {"Nerol", "Hedione", "Geraniol"} <= set(names)  # secondary citrus facets count too
    shares = [m["abc_profile"].get("C", 0) for m in rows]
    assert shares == sorted(shares, reverse=True)
    assert client.get("/api/v1/materials", params={"family": "1"}).status_code == 422


def test_patch_profile_is_normalised_and_validated(client):
    mid = _id(client, "Linalool")
    r = client.patch(f"/api/v1/materials/{mid}", json={"abc_profile": {"l": 3, "h": 1}})
    assert r.status_code == 200 and r.json()["abc_profile"] == {"H": 25.0, "L": 75.0}
    assert client.patch(f"/api/v1/materials/{mid}", json={"abc_profile": {"ZZ": 1}}).status_code == 422


def test_solve_reports_headspace_now_and_over_the_dry_down(client):
    ids = [_id(client, n) for n in ("Limonene", "Benzyl Acetate", "Galaxolide")]
    body = {
        "fragrance_ids": ids,
        "solvents": [{"material_id": _id(client, "Ethanol"), "ratio": 1}],
        "concentration_pct": 15, "volume_ml": 30,
        "roles": {str(ids[0]): "top", str(ids[1]): "heart", str(ids[2]): "base"},
    }
    d = client.post("/api/v1/calc/solve", json=body).json()
    hs = d["headspace_abc"]
    assert sum(hs.values()) == pytest.approx(100)
    assert "Z" not in hs  # solvents are left out
    assert next(iter(hs)) == "C"  # limonene's OV is twice the others
    late = d["dry_down"][-1]["headspace_abc"]
    assert late.get("C", 0) < 1  # citrus has gone after 8 h
    assert late["X"] > hs["X"]  # musk grows as the top fades


# ------------------------------------------------------------------ editing (phase 5b)
def test_patch_merges_sources_per_field(client):
    mid = _id(client, "Hedione")
    before = client.get(f"/api/v1/materials/{mid}").json()["sources"]
    assert "psat_pa" in before and "mw" in before
    r = client.patch(
        f"/api/v1/materials/{mid}",
        json={"odor_threshold_g_m3": 3e-6, "sources": {"odor_threshold_g_m3": "  Uji panel ASKREATIF 2026  ", "cas": ""}},
    )
    assert r.status_code == 200
    src = r.json()["sources"]
    assert src["odor_threshold_g_m3"] == "Uji panel ASKREATIF 2026"
    assert src["psat_pa"] == before["psat_pa"] and src["mw"] == before["mw"]  # untouched citations stay
    assert "cas" not in src  # empty text removes a citation
    assert r.json()["odor_threshold_g_m3"] == 3e-6


def test_patch_cannot_clear_required_fields(client):
    mid = _id(client, "Hedione")
    r = client.patch(f"/api/v1/materials/{mid}", json={"psat_pa": None})
    assert r.status_code == 422 and "psat_pa" in r.json()["detail"]
    # optional ones can be cleared
    r = client.patch(f"/api/v1/materials/{mid}", json={"note_role": None, "notes": None})
    assert r.status_code == 200 and r.json()["note_role"] is None


# ------------------------------------------------------------------ quick adjustments (phase 5e)
def _solve_body(client, **extra):
    ids = [_id(client, n) for n in ("Limonene", "Benzyl Acetate", "Galaxolide")]
    body = {
        "fragrance_ids": ids,
        "solvents": [{"material_id": _id(client, "Ethanol"), "ratio": 1}],
        "concentration_pct": 15, "volume_ml": 30,
        "roles": {str(ids[0]): "top", str(ids[1]): "heart", str(ids[2]): "base"},
        "dry_down": False,
        **extra,
    }
    return ids, body


def test_material_weight_scales_that_materials_target(client):
    ids, body = _solve_body(client)
    base = client.post("/api/v1/calc/solve", json=body).json()
    ids, body = _solve_body(client, material_weights={str(ids[2]): 2.0})  # more musk
    more = client.post("/api/v1/calc/solve", json=body).json()

    def ov(d, name):
        return next(c["odor_value"] for c in d["components"] if c["name"] == name)

    def weight(d, name):
        return next(c["target_weight"] for c in d["components"] if c["name"] == name)

    assert weight(more, "Galaxolide") == 2.0 and weight(base, "Galaxolide") == 1.0
    r_base = ov(base, "Galaxolide") / ov(base, "Benzyl Acetate")
    r_more = ov(more, "Galaxolide") / ov(more, "Benzyl Acetate")
    assert r_base == pytest.approx(1.0, rel=0.1)
    assert r_more == pytest.approx(2.0, rel=0.1)
    assert more["headspace_abc"]["X"] > base["headspace_abc"]["X"]


@pytest.mark.parametrize("weights", [{"999": 2.0}, {"__first__": 0}, {"__first__": 50}])
def test_material_weights_are_validated(client, weights):
    ids, _ = _solve_body(client)
    w = {(str(ids[0]) if k == "__first__" else k): v for k, v in weights.items()}
    _, body = _solve_body(client, material_weights=w)
    assert client.post("/api/v1/calc/solve", json=body).status_code == 422


# ------------------------------------------------------------------ UNIFAC group list (phase 5f)
def test_unifac_group_catalogue(client):
    groups = {g["name"]: g for g in client.get("/api/v1/unifac/groups").json()}
    assert groups["CH3"]["mw"] == pytest.approx(15.035, abs=1e-3)
    assert groups["CH3"]["r"] == pytest.approx(0.9011)
    assert groups["CHO"]["main_group"] == "CHO" and groups["CHO"]["subgroup_id"] == 20  # aldehyde
    assert groups["CH-O"]["subgroup_id"] == 26  # ether
    # every name in the list is accepted when creating a material
    from app.engine.unifac import validate_groups
    validate_groups({name: 1 for name in groups})
    # the seeded materials only use listed groups
    used = {g for m in client.get("/api/v1/materials").json() for g in m["unifac_groups"]}
    assert used <= set(groups)


# ------------------------------------------------------------------ water thresholds
def test_water_threshold_is_warned_until_it_gets_an_air_source(client):
    def warned(d):
        return [w for w in d["warnings"] if "ambang di air" in w]

    ids, body = _solve_body(client)
    heptyl = _id(client, "Heptyl Acetate")
    body = {**body, "fragrance_ids": [*ids, heptyl]}
    [w] = warned(client.post("/api/v1/calc/solve", json=body).json())
    assert "Heptyl Acetate" in w and "Limonene" not in w and "Galaxolide" not in w
    r = client.patch(
        f"/api/v1/materials/{heptyl}",
        json={"odor_threshold_g_m3": 3e-6, "sources": {"odor_threshold_g_m3": "Uji panel di udara"}},
    )
    assert r.status_code == 200
    assert warned(client.post("/api/v1/calc/solve", json=body).json()) == []


def test_threshold_without_a_reference_is_warned(client):
    ids, body = _solve_body(client)
    body = {**body, "fragrance_ids": [*ids, _id(client, "Bacdanol")]}
    [w] = [w for w in client.post("/api/v1/calc/solve", json=body).json()["warnings"] if "belum terverifikasi" in w]
    assert "Bacdanol" in w and "Limonene" not in w
