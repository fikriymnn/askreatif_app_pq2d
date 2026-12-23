import json
from pathlib import Path

import pytest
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
            # Older rows cite the PerfumersWorld letter; newer ones are our own estimate.
            assert "PerfumersWorld" in src or "ASKREATIF" in src, m["name"]


def test_density_state_and_cas_have_sources():
    import json
    from pathlib import Path

    mats = json.loads((Path(__file__).parents[1] / "app/seed/materials.json").read_text(encoding="utf-8"))
    for m in mats:
        if m["name"] == "b-caryophyllenol":  # identity not confirmed yet
            continue
        assert m.get("cas") and m.get("physical_state") in ("liquid", "solid"), m["name"]
        assert m["sources"].get("physical_state"), m["name"]
        if m["physical_state"] == "liquid":
            assert 0.7 < m["density_g_ml"] < 1.2, m["name"]
            assert m["sources"].get("density_g_ml"), m["name"]
        else:
            assert m.get("density_g_ml") is None, m["name"]


def test_psat_unit_fixes_are_cited():
    import json
    from pathlib import Path

    mats = {m["name"]: m for m in json.loads(
        (Path(__file__).parents[1] / "app/seed/materials.json").read_text(encoding="utf-8"))}
    assert mats["Hedione"]["psat_pa"] == pytest.approx(0.0947, rel=1e-3)
    for name in ("Hedione", "Isoamyl Acetate", "DPG"):
        assert "mmHg" in mats[name]["sources"]["psat_pa"]
