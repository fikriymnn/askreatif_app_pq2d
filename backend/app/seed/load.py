"""Load ABC families and materials from the JSON seed files.

Idempotent: existing rows (matched by code / name) are left untouched, so
edits made through the API are never overwritten.

    python -m app.seed.load
"""

import json
from pathlib import Path

from sqlalchemy import select
from sqlalchemy.orm import Session

from ..db import Base, SessionLocal, engine
from ..models import AbcFamily, Material

HERE = Path(__file__).parent


def seed(db: Session) -> tuple[int, int]:
    added_f = added_m = 0
    for f in json.loads((HERE / "abc_families.json").read_text(encoding="utf-8")):
        if db.get(AbcFamily, f["code"]) is None:
            db.add(AbcFamily(**f))
            added_f += 1
    db.flush()
    existing = set(db.scalars(select(Material.name)))
    for m in json.loads((HERE / "materials.json").read_text(encoding="utf-8")):
        if m["name"] not in existing:
            db.add(Material(**m))
            added_m += 1
    db.commit()
    return added_f, added_m


def main() -> None:
    Base.metadata.create_all(engine)
    with SessionLocal() as db:
        f, m = seed(db)
    print(f"seeded {f} ABC families, {m} materials")


if __name__ == "__main__":
    main()
