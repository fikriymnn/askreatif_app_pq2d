import os
import tempfile
from pathlib import Path

import pytest

# Point the app at a throwaway SQLite file before it is imported.
_DB = Path(tempfile.mkdtemp()) / "test.db"
os.environ["DATABASE_URL"] = f"sqlite:///{_DB}"
os.environ["SEED_ON_STARTUP"] = "true"


@pytest.fixture(scope="session")
def client():
    from fastapi.testclient import TestClient

    from app.main import app

    with TestClient(app) as c:
        yield c
