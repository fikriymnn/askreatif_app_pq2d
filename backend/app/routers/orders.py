"""Orders (volume, concentration, maceration schedule) and after-use feedback."""

from datetime import date, timedelta

from fastapi import APIRouter, Depends, HTTPException, Query, status
from sqlalchemy import select
from sqlalchemy.orm import Session

from ..db import get_session
from ..models import Customer, Feedback, Formulation, Order, OrderStatus
from ..schemas import FeedbackIn, FeedbackOut, OrderIn, OrderOut, OrderStatusUpdate

router = APIRouter(tags=["orders"])

S = OrderStatus
ALLOWED = {
    S.pending: {S.paid, S.cancelled},
    S.paid: {S.macerating, S.cancelled},
    S.macerating: {S.ready},
    S.ready: {S.delivered},
    S.delivered: set(),
    S.cancelled: set(),
}


def _order(db: Session, order_id: int) -> Order:
    o = db.get(Order, order_id)
    if o is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"order {order_id} not found")
    return o


@router.post("/orders", response_model=OrderOut, status_code=status.HTTP_201_CREATED)
def create_order(body: OrderIn, db: Session = Depends(get_session)):
    if db.get(Customer, body.customer_id) is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"customer {body.customer_id} not found")
    if db.get(Formulation, body.formulation_id) is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"formulation {body.formulation_id} not found")
    o = Order(**body.model_dump(), status=S.pending)
    db.add(o)
    db.commit()
    db.refresh(o)
    return o


@router.get("/orders", response_model=list[OrderOut])
def list_orders(
    status_: OrderStatus | None = Query(None, alias="status"),
    customer_id: int | None = None,
    db: Session = Depends(get_session),
):
    stmt = select(Order).order_by(Order.created_at.desc())
    if status_ is not None:
        stmt = stmt.where(Order.status == status_)
    if customer_id is not None:
        stmt = stmt.where(Order.customer_id == customer_id)
    return db.scalars(stmt).all()


@router.get("/orders/{order_id}", response_model=OrderOut)
def get_order(order_id: int, db: Session = Depends(get_session)):
    return _order(db, order_id)


@router.post("/orders/{order_id}/status", response_model=OrderOut)
def change_status(order_id: int, body: OrderStatusUpdate, db: Session = Depends(get_session)):
    """pending → paid → macerating → ready → delivered; cancel only before maceration."""
    o = _order(db, order_id)
    if body.status not in ALLOWED[o.status]:
        raise HTTPException(
            status.HTTP_409_CONFLICT,
            f"cannot change status from {o.status.value} to {body.status.value}",
        )
    if body.status is S.macerating:
        o.maceration_start = body.maceration_start or date.today()
        o.ready_date = o.maceration_start + timedelta(days=body.maceration_days)
    o.status = body.status
    db.commit()
    db.refresh(o)
    return o


@router.post("/orders/{order_id}/feedback", response_model=FeedbackOut, status_code=status.HTTP_201_CREATED)
def add_feedback(order_id: int, body: FeedbackIn, db: Session = Depends(get_session)):
    o = _order(db, order_id)
    if o.status not in (S.ready, S.delivered):
        raise HTTPException(status.HTTP_409_CONFLICT, "feedback is accepted once the order is ready or delivered")
    if db.scalar(select(Feedback).where(Feedback.order_id == order_id)):
        raise HTTPException(status.HTTP_409_CONFLICT, "this order already has feedback")
    f = Feedback(order_id=order_id, **body.model_dump())
    db.add(f)
    db.commit()
    db.refresh(f)
    return f


@router.get("/orders/{order_id}/feedback", response_model=FeedbackOut)
def get_feedback(order_id: int, db: Session = Depends(get_session)):
    _order(db, order_id)
    f = db.scalar(select(Feedback).where(Feedback.order_id == order_id))
    if f is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "no feedback for this order yet")
    return f
