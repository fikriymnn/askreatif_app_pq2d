from fastapi import APIRouter, Depends, HTTPException, Query, status
from sqlalchemy import select
from sqlalchemy.orm import Session

from ..db import get_session
from ..engine.headspace import LETTERS, family_share
from ..engine.unifac import group_catalogue

# Columns that are NOT NULL in the table: a PATCH may change them, not clear them.
REQUIRED_FIELDS = ("mw", "psat_pa", "odor_threshold_g_m3", "unifac_groups", "is_solvent", "in_stock", "verified")
from ..models import AbcFamily, Material
from ..schemas import AbcFamilyOut, MaterialCreate, MaterialOut, MaterialUpdate

router = APIRouter(tags=["materials"])


@router.get("/abc-families", response_model=list[AbcFamilyOut])
def list_families(db: Session = Depends(get_session)):
    return db.scalars(select(AbcFamily).order_by(AbcFamily.code)).all()


@router.get("/unifac/groups")
def unifac_groups() -> list[dict]:
    """UNIFAC subgroups a material may use (original UNIFAC, Hansen 1991 via thermo)."""
    return group_catalogue()


@router.get("/materials", response_model=list[MaterialOut])
def list_materials(
    q: str | None = Query(None, description="name contains"),
    family: str | None = Query(
        None, min_length=1, max_length=1,
        description="ABC letter: materials whose profile contains it, largest share first",
    ),
    solvent: bool | None = None,
    in_stock: bool | None = None,
    db: Session = Depends(get_session),
):
    stmt = select(Material).order_by(Material.name)
    if q:
        stmt = stmt.where(Material.name.ilike(f"%{q}%"))
    if solvent is not None:
        stmt = stmt.where(Material.is_solvent == solvent)
    if in_stock is not None:
        stmt = stmt.where(Material.in_stock == in_stock)
    rows = db.scalars(stmt).all()
    if family:
        letter = family.upper()
        if letter not in LETTERS:
            raise HTTPException(422, f"'{family}' is not an ABC letter A–Z")
        # Profiles are JSON; the catalogue is small, so filter in Python (works on SQLite and Postgres).
        scored = [(family_share(m.abc_profile, m.abc_family, letter), m) for m in rows]
        rows = [m for share, m in sorted(scored, key=lambda t: (-t[0], t[1].name)) if share > 0]
    return rows


def _get(db: Session, material_id: int) -> Material:
    m = db.get(Material, material_id)
    if m is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "material not found")
    return m


def _check_family(db: Session, code: str | None) -> None:
    if code is not None and db.get(AbcFamily, code) is None:
        raise HTTPException(422, f"unknown ABC family '{code}'")


@router.get("/materials/{material_id}", response_model=MaterialOut)
def get_material(material_id: int, db: Session = Depends(get_session)):
    return _get(db, material_id)


@router.post("/materials", response_model=MaterialOut, status_code=status.HTTP_201_CREATED)
def create_material(body: MaterialCreate, db: Session = Depends(get_session)):
    if db.scalar(select(Material).where(Material.name == body.name)):
        raise HTTPException(status.HTTP_409_CONFLICT, "a material with this name already exists")
    _check_family(db, body.abc_family)
    m = Material(**body.model_dump())
    db.add(m)
    db.commit()
    db.refresh(m)
    return m


@router.patch("/materials/{material_id}", response_model=MaterialOut)
def update_material(material_id: int, body: MaterialUpdate, db: Session = Depends(get_session)):
    m = _get(db, material_id)
    changes = body.model_dump(exclude_unset=True)
    cleared = sorted(k for k in REQUIRED_FIELDS if k in changes and changes[k] is None)
    if cleared:
        raise HTTPException(422, f"Kolom wajib tidak boleh dikosongkan: {', '.join(cleared)}")
    _check_family(db, changes.get("abc_family"))
    # `sources` is merged per field (an empty text removes that citation),
    # so editing one value never wipes the citations of the others.
    if "sources" in changes:
        merged = dict(m.sources or {})
        for key, text in (changes.pop("sources") or {}).items():
            if text and text.strip():
                merged[key] = text.strip()
            else:
                merged.pop(key, None)
        m.sources = merged
    for k, v in changes.items():
        setattr(m, k, v)
    db.commit()
    db.refresh(m)
    return m
