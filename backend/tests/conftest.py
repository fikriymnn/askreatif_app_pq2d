import os
import tempfile
from pathlib import Path

import pytest

# Point the app at a throwaway SQLite file before it is imported.
# Set TEST_DATABASE_URL to run against an empty PostgreSQL database instead.
_DB = Path(tempfile.mkdtemp()) / "test.db"
os.environ["DATABASE_URL"] = os.environ.get("TEST_DATABASE_URL", f"sqlite:///{_DB}")
os.environ["SEED_ON_STARTUP"] = "true"


@pytest.fixture(scope="session")
def client():
    from fastapi.testclient import TestClient

    from app.main import app

    with TestClient(app) as c:
        yield c
