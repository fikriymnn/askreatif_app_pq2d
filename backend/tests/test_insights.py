"""Phase 4: brief → family suggestions, material ranking, stats, rule admin."""

import json
from pathlib import Path

import pytest

from app.engine.brief import MaterialStat, PastSession, Rule, match_keywords, suggest

RULES_FILE = Path(__file__).parents[1] / "app/seed/brief_keywords.json"
RULES = [Rule(r["keyword"], r["family"], r["weight"], r["source"]) for r in json.loads(RULES_FILE.read_text())]


def codes(s):
    return [f.code for f in s.families]


# ------------------------------------------------------------------ engine
def test_every_rule_cites_a_source_and_valid_family():
    fams = {f["code"] for f in json.loads((RULES_FILE.parent / "abc_families.json").read_text())}
    for r in RULES:
        assert r.family in fams and r.source and 0 < r.weight <= 1.0, r


def test_sweet_and_elegant():
    s = suggest("manis dan elegan", RULES)
    assert codes(s)[0] == "V"
    assert {"R", "I", "X"} <= set(codes(s))


def test_longest_phrase_wins_kayu_manis_is_spice_not_vanilla():
    s = suggest("kayu manis yang hangat", RULES)
    assert codes(s)[0] == "S"
    assert "manis" not in s.matched and "kayu manis" in s.matched
    assert "W" not in codes(s)[:1]


@pytest.mark.parametrize("brief", ["segar tapi tidak terlalu manis", "fresh, not too sweet", "jangan manis"])
def test_negation_moves_family_to_avoid(brief):
    s = suggest(brief, RULES)
    assert "V" in [f.code for f in s.avoid]
    assert "V" not in codes(s)


def test_reduplication_and_suffixes():
    assert [m.keyword for m in match_keywords("bunga-bunga", ["bunga"])] == ["bunga"]
    assert [m.keyword for m in match_keywords("buah-buahan", ["buah"])] == ["buah"]
    assert [m.keyword for m in match_keywords("mawarnya", ["mawar"])] == ["mawar"]


def test_no_match_gives_no_suggestion():
    s = suggest("pokoknya yang beda", RULES)
    assert s.families == [] and s.avoid == []


def test_history_needs_support_then_shows_reason():
    one = [PastSession("manis buat kencan", ["X", "X"])]
    assert "X" not in codes(suggest("kencan", RULES, one))  # 1 session: not enough
    two = one + [PastSession("kencan malam", ["X"])]
    s = suggest("kencan", RULES, two)
    assert codes(s) == ["X"]
    assert "riwayat: 2 sesi" in s.families[0].reasons[0]


def test_material_rank_is_smoothed():
    one_of_one = MaterialStat(1, liked=1, disliked=0, score_sum=0, score_n=0)
    eight_of_ten = MaterialStat(2, liked=8, disliked=2, score_sum=0, score_n=0)
    unseen = MaterialStat(3, 0, 0, 0, 0)
    assert eight_of_ten.rank > one_of_one.rank > unseen.rank == 0.5


# --------------------------------------------------------------------- API
def _mid(client, name):
    return next(m["id"] for m in client.get("/api/v1/materials", params={"q": name}).json() if m["name"] == name)


def test_suggest_families_endpoint(client):
    r = client.post("/api/v1/suggest/families", json={"brief": "manis dan elegan, tidak terlalu kayu"})
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["families"][0]["code"] == "V"
    assert d["families"][0]["name"] == "Vanilla"
    assert d["families"][0]["confidence"] == 1.0
    assert any("“manis” → V Vanilla" in x for x in d["families"][0]["reasons"])
    assert [f["code"] for f in d["avoid"]] == ["W"]
    assert d["negated"] == ["kayu"]


def test_rule_admin_and_switch_off(client):
    rules = client.get("/api/v1/brief-keywords", params={"q": "elegan", "family": "Q"}).json()
    rule = next(r for r in rules if r["keyword"] == "elegan")
    assert "ASKREATIF" in rule["source"]
    assert client.patch(f"/api/v1/brief-keywords/{rule['id']}", json={"weight": 0}).json()["weight"] == 0
    d = client.post("/api/v1/suggest/families", json={"brief": "elegan", "limit": 26}).json()
    assert "Q" not in [f["code"] for f in d["families"]]
    client.patch(f"/api/v1/brief-keywords/{rule['id']}", json={"weight": rule["weight"]})

    new = client.post("/api/v1/brief-keywords", json={"keyword": "Kencan", "family": "x", "weight": 0.7})
    assert new.status_code == 201 and new.json()["keyword"] == "kencan" and new.json()["family"] == "X"
    assert client.post("/api/v1/brief-keywords", json={"keyword": "kencan", "family": "X"}).status_code == 409
    assert client.post("/api/v1/brief-keywords", json={"keyword": "x", "family": "?"}).status_code == 422


def test_history_ranking_and_stats(client):
    cust = client.post("/api/v1/customers", json={"name": "Data Test"}).json()
    vanillin, coumarin = _mid(client, "Vanillin"), _mid(client, "Coumarin")
    for brief in ("manis lembut untuk sore", "yang manis tapi lembut"):
        c = client.post("/api/v1/consultations", json={"customer_id": cust["id"], "brief": brief}).json()
        client.post(
            f"/api/v1/consultations/{c['id']}/ratings",
            json=[
                {"material_id": vanillin, "liked": True, "score": 5},
                {"material_id": coumarin, "liked": False, "score": 2},
            ],
        )

    ranked = client.get("/api/v1/suggest/materials", params=[("families", "V")]).json()
    assert [r["name"] for r in ranked][:2] == ["Vanillin", "Coumarin"]
    assert ranked[0]["liked"] >= 2 and ranked[0]["avg_score"] == 5.0
    assert all(r["abc_family"] == "V" for r in ranked)

    d = client.post("/api/v1/suggest/families", json={"brief": "lembut"}).json()
    assert d["history_sessions"] >= 2
    v = next(f for f in d["families"] if f["code"] == "V")
    assert any(x.startswith("riwayat:") for x in v["reasons"])

    st = client.get("/api/v1/stats").json()
    assert st["consultations"] >= 2 and st["consultations_30d"] >= 2
    assert st["top_materials"][0]["name"] == "Vanillin"
    assert st["families_liked"][0]["key"] == "V"
    assert {"manis", "lembut"} <= {t["key"] for t in st["brief_terms"]}
    assert set(st["orders_by_status"]) == {"pending", "paid", "macerating", "ready", "delivered", "cancelled"}
