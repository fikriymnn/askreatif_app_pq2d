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
    migrate.run_migrations()  # must not try to create tables again
    with engine.connect() as conn:
        assert "alembic_version" in inspect(conn).get_table_names()
        assert conn.exec_driver_sql("select version_num from alembic_version").scalar() == migrate.BASELINE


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
