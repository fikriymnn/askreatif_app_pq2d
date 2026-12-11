"""Load ABC families and materials from the JSON seed files.

Idempotent and non-destructive: new rows are added; for rows that already
exist (matched by code / name) only fields that are still empty are filled,
and only source citations that are missing are added. Values edited through
the API are never overwritten.

    python -m app.seed.load
"""

import json
from pathlib import Path

from sqlalchemy import select
from sqlalchemy.orm import Session

from ..db import SessionLocal
from ..migrate import run_migrations
from ..models import AbcFamily, Material

HERE = Path(__file__).parent


def _fill_missing(row: Material, data: dict) -> bool:
    changed = False
    for key, value in data.items():
        if key == "sources":
            merged = {**value, **(row.sources or {})}  # existing citations win
            if merged != (row.sources or {}):
                row.sources = merged
                changed = True
        elif value is not None and getattr(row, key) is None:
            setattr(row, key, value)
            changed = True
    return changed


def seed(db: Session) -> tuple[int, int]:
    """Returns (ABC families added, materials added or filled in)."""
    added_f = touched_m = 0
    for f in json.loads((HERE / "abc_families.json").read_text(encoding="utf-8")):
        if db.get(AbcFamily, f["code"]) is None:
            db.add(AbcFamily(**f))
            added_f += 1
    db.flush()
    existing = {m.name: m for m in db.scalars(select(Material))}
    for m in json.loads((HERE / "materials.json").read_text(encoding="utf-8")):
        row = existing.get(m["name"])
        if row is None:
            db.add(Material(**m))
            touched_m += 1
        elif _fill_missing(row, m):
            touched_m += 1
    db.commit()
    return added_f, touched_m


def main() -> None:
    run_migrations()
    with SessionLocal() as db:
        f, m = seed(db)
    print(f"seeded {f} ABC families; {m} materials added or filled in")


if __name__ == "__main__":
    main()
