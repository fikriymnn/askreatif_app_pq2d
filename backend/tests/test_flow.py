from datetime import date, timedelta

API = "/api/v1"


def _mid(client, name):
    return next(m["id"] for m in client.get(f"{API}/materials", params={"q": name}).json() if m["name"] == name)


def test_consultant_flow_end_to_end(client):
    # 1. customer + brief
    cust = client.post(f"{API}/customers", json={"name": "Rina", "phone": "0812"}).json()
    cons = client.post(
        f"{API}/consultations",
        json={"customer_id": cust["id"], "brief": "manis dan elegan", "tags": ["manis", "elegan"],
              "suggested_families": ["V", "W"]},
    )
    assert cons.status_code == 201, cons.text
    cons = cons.json()

    # 2. smelling session
    r = client.post(
        f"{API}/consultations/{cons['id']}/ratings",
        json=[
            {"material_id": _mid(client, "Vanillin"), "liked": True, "score": 5},
            {"material_id": _mid(client, "Iso E Super"), "liked": True, "score": 4},
            {"material_id": _mid(client, "Limonene"), "liked": False},
        ],
    )
    assert r.status_code == 201, r.text
    detail = client.get(f"{API}/consultations/{cons['id']}").json()
    assert [x["liked"] for x in detail["ratings"]] == [True, True, False]

    # 3. formulation computed and saved by the server
    f = client.post(
        f"{API}/formulations",
        json={"name": "Rina #1", "consultation_id": cons["id"],
              "fragrance_ids": [_mid(client, "Vanillin"), _mid(client, "Iso E Super"), _mid(client, "Geraniol")],
              "solvents": [{"material_id": _mid(client, "Ethanol"), "ratio": 1}],
              "total_solvent_fraction": 0.3},
    )
    assert f.status_code == 201, f.text
    f = f.json()
    assert len(f["components"]) == 4 and f["engine_version"]
    assert client.get(f"{API}/formulations", params={"consultation_id": cons["id"]}).json()[0]["id"] == f["id"]

    # 4. order → paid → maceration (7 days) → ready → feedback
    o = client.post(f"{API}/orders", json={"customer_id": cust["id"], "formulation_id": f["id"],
                                          "volume_ml": 50, "concentration_pct": 20, "price": 350000}).json()
    assert o["status"] == "pending"
    st = lambda s, **kw: client.post(f"{API}/orders/{o['id']}/status", json={"status": s, **kw})  # noqa: E731

    assert st("ready").status_code == 409  # cannot skip steps
    assert client.post(f"{API}/orders/{o['id']}/feedback", json={"rating": 5}).status_code == 409
    assert st("paid").status_code == 200
    m = st("macerating", maceration_start="2026-12-11").json()
    assert m["ready_date"] == str(date(2026, 12, 11) + timedelta(days=7))
    assert st("cancelled").status_code == 409  # too late to cancel
    assert st("ready").status_code == 200

    fb = client.post(f"{API}/orders/{o['id']}/feedback",
                     json={"rating": 5, "matches_brief": 4, "would_reorder": True})
    assert fb.status_code == 201, fb.text
    assert client.post(f"{API}/orders/{o['id']}/feedback", json={"rating": 3}).status_code == 409
    assert client.get(f"{API}/orders/{o['id']}/feedback").json()["matches_brief"] == 4
    assert {x["id"] for x in client.get(f"{API}/orders", params={"status": "ready"}).json()} >= {o["id"]}


def test_not_found_and_validation(client):
    assert client.post(f"{API}/consultations", json={"customer_id": 99999, "brief": "x"}).status_code == 404
    assert client.get(f"{API}/orders/99999").status_code == 404
    cust = client.post(f"{API}/customers", json={"name": "Budi"}).json()
    bad = client.post(f"{API}/orders", json={"customer_id": cust["id"], "formulation_id": 99999,
                                            "volume_ml": 50, "concentration_pct": 20})
    assert bad.status_code == 404
    assert client.post(f"{API}/customers", json={"name": ""}).status_code == 422
