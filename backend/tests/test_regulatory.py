"""Prohibited materials are never suggested but stay readable."""

from app.engine.regulatory import is_prohibited


def test_cas_decides_name_only_without_cas():
    assert is_prohibited(" 80-54-6 ", "Lilestralis")
    assert is_prohibited(None, "lily aldehyde")
    assert not is_prohibited("78-70-6", "Lily Aldehyde")
    assert not is_prohibited(None, "Hedione")


def test_lilial_is_not_suggested(client):
    by = {m["name"]: m["id"] for m in client.get("/api/v1/materials").json()}
    assert "Lily Aldehyde" in by  # old formulas still need it

    ranked = client.get("/api/v1/suggest/materials").json()
    assert ranked and "Lily Aldehyde" not in {r["name"] for r in ranked}
    assert client.get("/api/v1/suggest/materials", params=[("families", "M")]).json() == []

    # M (muguet) is Lilial's own family: it would be the first addition. G is
    # its second one and has other materials.
    r = client.post("/api/v1/calc/recommend", json={
        "fragrance_ids": [by["Limonene"], by["Vanillin"]],
        "solvents": [{"material_id": by["Ethanol"], "ratio": 1}],
        "concentration_pct": 18,
        "target_families": ["M", "G"],
        "max_candidates": 6,
    }).json()
    groups = r["materials"] + r["additions"]
    names = {n for g in groups for c in g["candidates"] for n in (c["name"], c["partner_name"])}
    assert names and "Lily Aldehyde" not in names
    muguet = next(a for a in r["additions"] if a["family"] == "M")
    assert muguet["candidates"] == []


def test_old_formula_with_lilial_still_computes(client):
    by = {m["name"]: m["id"] for m in client.get("/api/v1/materials").json()}
    r = client.post("/api/v1/calc/solve", json={
        "fragrance_ids": [by["Limonene"], by["Lily Aldehyde"]],
        "solvents": [{"material_id": by["Ethanol"], "ratio": 1}],
        "concentration_pct": 18,
    })
    assert r.status_code == 200
