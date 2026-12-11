import json
from pathlib import Path

from sqlalchemy import create_engine
from sqlalchemy.orm import Session

from app.db import Base
from app.models import Material
from app.seed.load import seed

SEED = {m["name"]: m for m in json.loads(Path("app/seed/materials.json").read_text(encoding="utf-8"))}


def _fresh_session() -> Session:
    engine = create_engine("sqlite://")
    Base.metadata.create_all(engine)
    return Session(engine)


def test_reseed_fills_empty_fields_without_overwriting_edits():
    db = _fresh_session()
    # A database seeded before ABC families existed, with two manual edits.
    old = {**SEED["Vanillin"], "abc_family": None, "sources": {"psat_pa": "my own measurement"}}
    edited = {**SEED["Hedione"], "abc_family": "N", "sources": {}}
    db.add_all([Material(**old), Material(**edited)])
    db.commit()

    seed(db)

    vanillin = db.query(Material).filter_by(name="Vanillin").one()
    hedione = db.query(Material).filter_by(name="Hedione").one()
    assert vanillin.abc_family == "V"  # filled in
    assert vanillin.sources["psat_pa"] == "my own measurement"  # edit kept
    assert "perfumersworld" in vanillin.sources["abc_family"].lower()  # citation added
    assert hedione.abc_family == "N"  # consultant's choice kept
    assert db.query(Material).count() == len(SEED)


def test_every_family_has_a_cited_source():
    for m in SEED.values():
        if m.get("abc_family"):
            src = m["sources"]["abc_family"]
            assert "PerfumersWorld" in src, m["name"]
