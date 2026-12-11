import pytest
from alembic import command
from alembic.autogenerate import compare_metadata
from alembic.migration import MigrationContext
from sqlalchemy import create_engine, inspect

import app.migrate as migrate
from app.db import Base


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
        assert conn.exec_driver_sql("select version_num from alembic_version").scalar() == "0004"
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
