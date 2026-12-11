import pytest


def _id(client, name):
    return next(m["id"] for m in client.get("/api/v1/materials", params={"q": name}).json() if m["name"] == name)


def test_health(client):
    assert client.get("/health").json() == {"status": "ok"}


def test_seeded_reference_data(client):
    fams = client.get("/api/v1/abc-families").json()
    assert len(fams) == 26
    assert all("perfumersworld.com" in f["source"] for f in fams)
    mats = client.get("/api/v1/materials").json()
    assert len(mats) == 43
    assert {m["name"] for m in client.get("/api/v1/materials", params={"solvent": True}).json()} == {
        "Water", "Ethanol", "DPG"
    }


def test_filter_by_abc_family(client):
    names = {m["name"] for m in client.get("/api/v1/materials", params={"family": "v"}).json()}
    assert {"Vanillin", "Coumarin"} <= names


def test_create_and_update_material(client):
    body = {
        "name": "2-Phenylethanol",
        "mw": 122.17,
        "psat_pa": 4.8,
        "odor_threshold_g_m3": 9.27e-5,
        "unifac_groups": {"ACH": 5, "ACCH2": 1, "CH2": 1, "OH": 1},
        "abc_family": "R",
        "sources": {"psat_pa": "Mata et al., Ind. Eng. Chem. Res. 44 (2005), Table 1"},
    }
    r = client.post("/api/v1/materials", json=body)
    assert r.status_code == 201, r.text
    mid = r.json()["id"]
    assert client.post("/api/v1/materials", json=body).status_code == 409
    r = client.patch(f"/api/v1/materials/{mid}", json={"density_g_ml": 1.02})
    assert r.json()["density_g_ml"] == 1.02


def test_rejects_unknown_group_and_family(client):
    base = {"name": "Bad", "mw": 1, "psat_pa": 1, "odor_threshold_g_m3": 1}
    assert client.post("/api/v1/materials", json={**base, "unifac_groups": {"OCH3": 1}}).status_code == 422
    r = client.post("/api/v1/materials", json={**base, "unifac_groups": {"CH3": 1}, "abc_family": "?"})
    assert r.status_code == 422


def test_solve(client):
    body = {
        "fragrance_ids": [_id(client, n) for n in ("Limonene", "Geraniol", "Vanillin")],
        "solvents": [{"material_id": _id(client, "Ethanol"), "ratio": 1.0}],
        "total_solvent_fraction": 0.3,
        "batch_gram": 50,
    }
    r = client.post("/api/v1/calc/solve", json=body)
    assert r.status_code == 200, r.text
    data = r.json()
    comps = data["components"]
    assert sum(c["mole_fraction"] for c in comps) == pytest.approx(1.0)
    assert sum(c["mass_gram"] for c in comps) == pytest.approx(50)
    assert [c["is_solvent"] for c in comps] == [False, False, False, True]

