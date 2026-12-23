"""Phase 5g: material recommendations."""

import math

import pytest

from app.services.recommend import cosine


def _ids(client, *names):
    by = {m["name"]: m["id"] for m in client.get("/api/v1/materials").json()}
    return [by[n] for n in names]


def _body(client, names, roles, **extra):
    ids = _ids(client, *names)
    (eth,) = _ids(client, "Ethanol")
    return {
        "fragrance_ids": ids,
        "solvents": [{"material_id": eth, "ratio": 1}],
        "concentration_pct": 18,
        "volume_ml": 50,
        "roles": {str(i): r for i, r in zip(ids, roles)},
        **extra,
    }


def test_cosine():
    assert cosine({"W": 80, "X": 20}, {"W": 80, "X": 20}) == pytest.approx(1)
    assert cosine({"W": 100}, {"C": 100}) == 0
    assert cosine({}, {"C": 100}) == 0


@pytest.fixture(scope="module")
def advice(client):
    body = _body(
        client,
        ["Limonene", "Menthol", "Iso E Super", "Vanillin", "Galaxolide"],
        ["top", "top", "heart", "heart", "heart"],
        target_families=["v", "W", "X", "R"],
    )
    r = client.post("/api/v1/calc/recommend", json=body)
    assert r.status_code == 200, r.text
    return r.json()


def test_stuck_materials_are_flagged_with_checked_replacements(advice):
    by = {a["name"]: a for a in advice["materials"]}
    assert by["Vanillin"]["status"] == "ok" and by["Vanillin"]["candidates"] == []
    assert by["Galaxolide"]["status"] == "too_strong"
    cands = by["Galaxolide"]["candidates"]
    assert cands and all(c["name"] not in by for c in cands)  # never suggests what is already in
    # musk-like replacements, the checked ones first and the ones that help before the rest
    assert cands[0]["similarity"] > 0.9
    checked = [c for c in cands if c["check"]]
    assert checked, "the best candidates are solved again with the swap"
    for c in checked:
        assert c["check"]["improves"] == (c["check"]["ov_balance"] < advice["ov_balance"] - 0.01)
    # swaps that help come first
    flags = [c["check"]["improves"] for c in checked]
    assert flags == sorted(flags, reverse=True)


def test_material_at_the_ceiling_is_too_weak(client):
    body = _body(client, ["Limonene", "Linalool", "Iso E Super", "Vanillin", "Galaxolide"],
                 ["top", "top", "heart", "heart", "heart"])
    materials = client.post("/api/v1/calc/recommend", json=body).json()["materials"]
    assert [a["name"] for a in materials if a["status"] == "too_weak"] == ["Vanillin"]
    assert [a["name"] for a in materials if a["status"] == "too_strong"] == []


def test_off_brief_and_missing_family(advice):
    by = {a["name"]: a for a in advice["materials"]}
    assert by["Limonene"]["status"] == "off_brief"  # citrus only; brief asks V, W, X, R
    assert all(any(c["abc_profile"].get(l, 0) > 0 for l in "VWXR") for c in by["Limonene"]["candidates"])
    fam = [s for s in advice["additions"] if s["kind"] == "family"]
    assert [s["family"] for s in fam] == ["R"]  # rose is under 5 % of the headspace
    assert all(c["abc_profile"].get("R", 0) > 0 for c in fam[0]["candidates"])


def test_missing_role_is_suggested(advice):
    roles = [s["role"] for s in advice["additions"] if s["kind"] == "role"]
    assert roles == ["base"]


def test_strength_fit_prefers_the_ideal_ratio():
    from app.services.recommend import _rank

    class M:
        def __init__(self, i, psat, thr, prof):
            self.id, self.name, self.mw, self.psat_pa, self.odor_threshold_g_m3 = i, f"m{i}", 100.0, psat, thr
            self.abc_profile, self.abc_family, self.note_role, self.in_stock = prof, None, "heart", True

    orig = M(0, 1.0, 1e-5, {"W": 100})
    pool = [M(1, 1.0, 1e-4, {"W": 100}),   # 10× weaker
            M(2, 1.0, 1e-7, {"W": 100}),   # 100× stronger
            M(3, 1.0, 1e-1, {"W": 100})]   # 10 000× weaker
    ranked = _rank(pool, {"W": 100}, orig, ideal=0.1, role="heart")
    assert [s.m.id for s in ranked][0] == 1
    assert math.isclose(ranked[0].ratio, 0.1)


def test_validation(client):
    body = _body(client, ["Limonene", "Linalool"], ["top", "top"], target_families=["12"])
    assert client.post("/api/v1/calc/recommend", json=body).status_code == 422
