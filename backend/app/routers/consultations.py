"""Consultant flow: customer → consultation → smelling ratings → formulation."""

from fastapi import APIRouter, Depends, HTTPException, Query, status
from fastapi.concurrency import run_in_threadpool
from sqlalchemy import select
from sqlalchemy.orm import Session, selectinload

from ..db import get_session
from ..models import Consultation, Customer, Formulation, Material, MaterialRating
from ..schemas import (
    ConsultationIn,
    ConsultationOut,
    CustomerIn,
    CustomerOut,
    CustomerUpdate,
    FormulationIn,
    FormulationOut,
    RatingIn,
    RatingOut,
)
from ..services.formulate import compute, load_materials

router = APIRouter(tags=["consultations"])


def _get_or_404(db: Session, model, obj_id: int):
    obj = db.get(model, obj_id)
    if obj is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"{model.__tablename__[:-1]} {obj_id} not found")
    return obj


# ------------------------------------------------------------------ customers
@router.get("/customers", response_model=list[CustomerOut])
def list_customers(q: str | None = Query(None, description="name or phone contains"), db: Session = Depends(get_session)):
    stmt = select(Customer).order_by(Customer.created_at.desc())
    if q:
        stmt = stmt.where(Customer.name.ilike(f"%{q}%") | Customer.phone.ilike(f"%{q}%"))
    return db.scalars(stmt).all()


@router.post("/customers", response_model=CustomerOut, status_code=status.HTTP_201_CREATED)
def create_customer(body: CustomerIn, db: Session = Depends(get_session)):
    c = Customer(**body.model_dump())
    db.add(c)
    db.commit()
    db.refresh(c)
    return c


@router.get("/customers/{customer_id}", response_model=CustomerOut)
def get_customer(customer_id: int, db: Session = Depends(get_session)):
    return _get_or_404(db, Customer, customer_id)


@router.patch("/customers/{customer_id}", response_model=CustomerOut)
def update_customer(customer_id: int, body: CustomerUpdate, db: Session = Depends(get_session)):
    c = _get_or_404(db, Customer, customer_id)
    for k, v in body.model_dump(exclude_unset=True).items():
        setattr(c, k, v)
    db.commit()
    db.refresh(c)
    return c


# -------------------------------------------------------------- consultations
@router.get("/consultations", response_model=list[ConsultationOut])
def list_consultations(customer_id: int | None = None, db: Session = Depends(get_session)):
    stmt = select(Consultation).options(selectinload(Consultation.ratings)).order_by(Consultation.created_at.desc())
    if customer_id is not None:
        stmt = stmt.where(Consultation.customer_id == customer_id)
    return db.scalars(stmt).all()


@router.post("/consultations", response_model=ConsultationOut, status_code=status.HTTP_201_CREATED)
def create_consultation(body: ConsultationIn, db: Session = Depends(get_session)):
    _get_or_404(db, Customer, body.customer_id)
    c = Consultation(**body.model_dump())
    db.add(c)
    db.commit()
    db.refresh(c)
    return c


@router.get("/consultations/{consultation_id}", response_model=ConsultationOut)
def get_consultation(consultation_id: int, db: Session = Depends(get_session)):
    return _get_or_404(db, Consultation, consultation_id)


@router.post(
    "/consultations/{consultation_id}/ratings",
    response_model=list[RatingOut],
    status_code=status.HTTP_201_CREATED,
)
def add_ratings(consultation_id: int, body: list[RatingIn], db: Session = Depends(get_session)):
    """Record materials the customer smelled (one call can hold the whole session)."""
    _get_or_404(db, Consultation, consultation_id)
    ids = {r.material_id for r in body}
    known = set(db.scalars(select(Material.id).where(Material.id.in_(ids))))
    if ids - known:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"materials not found: {sorted(ids - known)}")
    rows = [MaterialRating(consultation_id=consultation_id, **r.model_dump()) for r in body]
    db.add_all(rows)
    db.commit()
    for r in rows:
        db.refresh(r)
    return rows


# --------------------------------------------------------------- formulations
@router.post("/formulations", response_model=FormulationOut, status_code=status.HTTP_201_CREATED)
async def create_formulation(body: FormulationIn, db: Session = Depends(get_session)):
    """Compute on the server and save, so stored results always come from the engine."""
    if body.consultation_id is not None:
        _get_or_404(db, Consultation, body.consultation_id)
    fragrances, solvents = load_materials(db, body)
    result = await run_in_threadpool(compute, fragrances, solvents, body)
    f = Formulation(
        consultation_id=body.consultation_id,
        name=body.name,
        total_solvent_fraction=result.total_solvent_fraction,
        components=[c.model_dump() for c in result.components],
        score=result.ov_balance,
        engine_version=result.engine_version,
    )
    db.add(f)
    db.commit()
    db.refresh(f)
    return f


@router.get("/formulations", response_model=list[FormulationOut])
def list_formulations(consultation_id: int | None = None, db: Session = Depends(get_session)):
    stmt = select(Formulation).order_by(Formulation.created_at.desc())
    if consultation_id is not None:
        stmt = stmt.where(Formulation.consultation_id == consultation_id)
    return db.scalars(stmt).all()


@router.get("/formulations/{formulation_id}", response_model=FormulationOut)
def get_formulation(formulation_id: int, db: Session = Depends(get_session)):
    return _get_or_404(db, Formulation, formulation_id)
