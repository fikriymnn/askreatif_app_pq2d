import json
from pathlib import Path

import pytest
from alembic import command
from alembic.autogenerate import compare_metadata
from alembic.migration import MigrationContext
from sqlalchemy import create_engine, inspect

import app.migrate as migrate
from app.db import Base

SEED = Path(__file__).parents[1] / "app" / "seed" / "materials.json"


def _point_at(monkeypatch, url):
    engine = create_engine(url)
    monkeypatch.setattr(migrate, "engine", engine)
    return engine


def test_fresh_database_matches_models(tmp_path, monkeypatch):
    engine = _point_at(monkeypatch, f"sqlite:///{tmp_path/'fresh.db'}")
    migrate.run_migrations()
    with engine.connect() as conn:
        diff = compare_metadata(MigrationContext.configure(conn), Base.metadata)
    assert diff == [], f"models changed without a migration: {diff}"


def test_legacy_create_all_database_is_stamped(tmp_path, monkeypatch):
    engine = _point_at(monkeypatch, f"sqlite:///{tmp_path/'legacy.db'}")
    Base.metadata.create_all(engine)  # how phase-1 databases were made
    with engine.begin() as conn:  # phase-1 schema had no physical_state yet
        conn.exec_driver_sql("ALTER TABLE materials DROP COLUMN physical_state")
    migrate.run_migrations()  # stamps 0001, then applies later migrations only
    with engine.connect() as conn:
        assert "alembic_version" in inspect(conn).get_table_names()
        assert conn.exec_driver_sql("select version_num from alembic_version").scalar() == "0014"
        assert "physical_state" in {c["name"] for c in inspect(conn).get_columns("materials")}


def test_downgrade_and_upgrade_roundtrip(tmp_path, monkeypatch):
    engine = _point_at(monkeypatch, f"sqlite:///{tmp_path/'rt.db'}")
    migrate.run_migrations()
    cfg = migrate.alembic_config()
    with engine.begin() as conn:
        cfg.attributes["connection"] = conn
        command.downgrade(cfg, "base")
        assert "materials" not in inspect(conn).get_table_names()
        command.upgrade(cfg, "head")
        assert "materials" in inspect(conn).get_table_names()


def test_psat_fix_migration_keeps_consultant_edits(tmp_path, monkeypatch):
    engine = _point_at(monkeypatch, f"sqlite:///{tmp_path/'fix.db'}")
    migrate.run_migrations()
    cfg = migrate.alembic_config()
    with engine.begin() as conn:
        cfg.attributes["connection"] = conn
        command.downgrade(cfg, "0002")
        for name, psat in (("Hedione", 0.00071), ("DPG", 2.5)):  # DPG: edited by a consultant
            conn.exec_driver_sql(
                "INSERT INTO materials (name, mw, psat_pa, odor_threshold_g_m3, unifac_groups, "
                "is_solvent, in_stock, verified, sources) VALUES (?, 1, ?, 1, '{}', 0, 1, 0, '{}')",
                (name, psat),
            )
        command.upgrade(cfg, "head")
        rows = dict(conn.exec_driver_sql("select name, psat_pa from materials").fetchall())
    assert rows["Hedione"] == pytest.approx(0.0947, rel=1e-3)
    assert rows["DPG"] == 2.5


def test_threshold_fix_migration_matches_seed_and_keeps_edits(tmp_path, monkeypatch):
    engine = _point_at(monkeypatch, f"sqlite:///{tmp_path/'thr.db'}")
    migrate.run_migrations()
    cfg = migrate.alembic_config()
    legacy = {"Benzyl Acetate": 0.00166, "Isoamyl Acetate": 0.002, "Hexyl Acetate": 2e-9,
              "Hedione": 0.015, "Cinnamaldehyde": 0.05, "Coumarin": 0.034,
              "Romandolide": 4e-5, "Cashmeran": 1e-5, "Helvetolida": 1.7e-6,
              "Sandalmysore Core": 0.051, "Citronellol": 0.018, "Nerol": 6e-7, "Macrolide": 0.001,
              "Octyl Acetate": 1.9e-4, "Lily Aldehyde": 2.7e-4,
              "Javanol": 2e-8, "Galaxolide": 9e-7, "Ambroxan": 2.9e-6, "Evernyl": 2.47e-7,
              "Patchouli Alcohol": 1.27e-9, "Menthol": 0.0021,
              "Caryophyllene Oxide": 0.41, "Oenanthic Ether": 0.002, "a- ionone": 3e-5}
    query = "select name, odor_threshold_g_m3, sources from materials"
    with engine.begin() as conn:
        cfg.attributes["connection"] = conn
        command.downgrade(cfg, "0005")
        for name, thr in {**legacy, "Coumarin": 1e-6}.items():  # Coumarin: edited by a consultant
            conn.exec_driver_sql(
                "INSERT INTO materials (name, mw, psat_pa, odor_threshold_g_m3, unifac_groups, "
                "is_solvent, in_stock, verified, sources) VALUES (?, 1, 1, ?, '{}', 0, 1, 0, '{}')",
                (name, thr),
            )
        command.upgrade(cfg, "head")
        new = {n: (t, json.loads(s)) for n, t, s in conn.exec_driver_sql(query)}
        command.downgrade(cfg, "0005")
        back = {n: t for n, t, _ in conn.exec_driver_sql(query)}
    seed = {m["name"]: m for m in json.loads(SEED.read_text(encoding="utf-8"))}
    assert new.pop("Coumarin") == (1e-6, {})
    for name, (thr, sources) in new.items():
        assert thr == seed[name]["odor_threshold_g_m3"]
        assert sources["odor_threshold_g_m3"] == seed[name]["sources"]["odor_threshold_g_m3"]
    assert back == {**legacy, "Coumarin": 1e-6}


@pytest.mark.parametrize("filename, before_rev, edited", [
    ("0013_reference_check.py", "0012", "Eugenol"),
    ("0014_linalool_threshold.py", "0013", None),
    ("0014_linalool_threshold.py", "0013", "Linalool"),
])
def test_reference_migrations_match_seed_and_keep_edits(tmp_path, monkeypatch, filename, before_rev, edited):
    import importlib.util

    path = Path(__file__).parents[1] / "migrations" / "versions" / filename
    spec = importlib.util.spec_from_file_location("reference_migration", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    seed = {m["name"]: m for m in json.loads(SEED.read_text(encoding="utf-8"))}

    engine = _point_at(monkeypatch, f"sqlite:///{tmp_path/'ref.db'}")
    migrate.run_migrations()
    cfg = migrate.alembic_config()
    query = "select name, psat_pa, odor_threshold_g_m3, sources from materials"
    with engine.begin() as conn:
        cfg.attributes["connection"] = conn
        command.downgrade(cfg, before_rev)
        before = {}
        for name, col, old, _new, old_src, _src in mod.FIXES:
            src = "Uji panel sendiri" if name == edited else old_src  # edited by a consultant
            row = {"psat_pa": 7.0, "odor_threshold_g_m3": 7.0, col: old}
            before[name] = (row["psat_pa"], row["odor_threshold_g_m3"], {col: src})
            conn.exec_driver_sql(
                "INSERT INTO materials (name, mw, psat_pa, odor_threshold_g_m3, unifac_groups, "
                "is_solvent, in_stock, verified, sources) VALUES (?, 1, ?, ?, '{}', 0, 1, 0, ?)",
                (name, row["psat_pa"], row["odor_threshold_g_m3"], json.dumps({col: src})),
            )
        command.upgrade(cfg, "head")
        new = {n: ({"psat_pa": p, "odor_threshold_g_m3": t}, json.loads(s)) for n, p, t, s in conn.exec_driver_sql(query)}
        command.downgrade(cfg, before_rev)
        back = {n: (p, t, json.loads(s)) for n, p, t, s in conn.exec_driver_sql(query)}
    for name, col, old, *_ in mod.FIXES:
        values, sources = new[name]
        if name == edited:
            assert values[col] == old and sources[col] == "Uji panel sendiri"
        else:
            assert values[col] == seed[name][col] and sources[col] == seed[name]["sources"][col]
    assert back == before
