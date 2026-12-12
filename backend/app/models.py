"""Database tables, following the consultant's business flow:

customer → consultation (brief) → smelling session (rated materials)
→ formulation (computed) → order (ml, maceration) → feedback (ML label)
"""

from __future__ import annotations

import enum
from datetime import date, datetime

from sqlalchemy import JSON, Boolean, Date, DateTime, Enum, Float, ForeignKey, Integer, String, Text, UniqueConstraint, func
from sqlalchemy.orm import Mapped, mapped_column, relationship

from .db import Base


class TimestampMixin:
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), server_default=func.now())
    updated_at: Mapped[datetime] = mapped_column(
        DateTime(timezone=True), server_default=func.now(), onupdate=func.now()
    )


class AbcFamily(Base):
    """Odour families, following PerfumersWorld's ABCs of Perfumery (source stored per row)."""

    __tablename__ = "abc_families"
    code: Mapped[str] = mapped_column(String(1), primary_key=True)
    name: Mapped[str] = mapped_column(String(60))
    description: Mapped[str] = mapped_column(String(200))
    source: Mapped[str] = mapped_column(String(300))


class BriefKeyword(TimestampMixin, Base):
    """Word or phrase in a customer brief → ABC family (phase 4 suggestions).

    weight 0 switches a rule off; rules are never deleted, so a reseed does
    not bring back one the consultant turned off.
    """

    __tablename__ = "brief_keywords"
    __table_args__ = (UniqueConstraint("keyword", "family", name="uq_brief_keyword_family"),)
    id: Mapped[int] = mapped_column(primary_key=True)
    keyword: Mapped[str] = mapped_column(String(60), index=True)
    family: Mapped[str] = mapped_column(ForeignKey("abc_families.code"))
    weight: Mapped[float] = mapped_column(Float, comment="1.0 descriptor, ~0.6 mood word, 0 = off")
    source: Mapped[str] = mapped_column(String(300))


class Material(TimestampMixin, Base):
    __tablename__ = "materials"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(120), unique=True, index=True)
    cas: Mapped[str | None] = mapped_column(String(20))
    mw: Mapped[float] = mapped_column(Float, comment="g/mol")
    psat_pa: Mapped[float] = mapped_column(Float, comment="Pa at 25 °C")
    odor_threshold_g_m3: Mapped[float] = mapped_column(Float, comment="g/m³ in air")
    density_g_ml: Mapped[float | None] = mapped_column(Float, comment="g/mL at 25 °C, for ml output")
    physical_state: Mapped[str | None] = mapped_column(String(10), comment="liquid | solid at 25 °C")
    unifac_groups: Mapped[dict] = mapped_column(JSON)
    abc_family: Mapped[str | None] = mapped_column(ForeignKey("abc_families.code"))
    abc_profile: Mapped[dict | None] = mapped_column(
        JSON, comment="ABC letter → share of the odour in %, totals 100"
    )
    relative_impact: Mapped[float | None] = mapped_column(Float, comment="RI (PerfumersWorld)")
    odor_life_hours: Mapped[float | None] = mapped_column(Float)
    note_role: Mapped[str | None] = mapped_column(String(10), comment="top | heart | base")
    is_solvent: Mapped[bool] = mapped_column(Boolean, default=False)
    in_stock: Mapped[bool] = mapped_column(Boolean, default=True)
    verified: Mapped[bool] = mapped_column(Boolean, default=False)
    sources: Mapped[dict] = mapped_column(JSON, default=dict, comment="field → citation")
    notes: Mapped[str | None] = mapped_column(Text)


class Customer(TimestampMixin, Base):
    __tablename__ = "customers"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(120))
    phone: Mapped[str | None] = mapped_column(String(30))
    email: Mapped[str | None] = mapped_column(String(120))
    notes: Mapped[str | None] = mapped_column(Text)
    consultations: Mapped[list[Consultation]] = relationship(back_populates="customer")


class Consultation(TimestampMixin, Base):
    __tablename__ = "consultations"
    id: Mapped[int] = mapped_column(primary_key=True)
    customer_id: Mapped[int] = mapped_column(ForeignKey("customers.id"), index=True)
    brief: Mapped[str] = mapped_column(Text, comment="customer's own words, e.g. 'manis dan elegan'")
    tags: Mapped[list] = mapped_column(JSON, default=list)
    suggested_families: Mapped[list] = mapped_column(JSON, default=list)
    consultant: Mapped[str | None] = mapped_column(String(120))
    customer: Mapped[Customer] = relationship(back_populates="consultations")
    ratings: Mapped[list[MaterialRating]] = relationship(back_populates="consultation")


class MaterialRating(TimestampMixin, Base):
    """One material smelled during a consultation."""

    __tablename__ = "material_ratings"
    id: Mapped[int] = mapped_column(primary_key=True)
    consultation_id: Mapped[int] = mapped_column(ForeignKey("consultations.id"), index=True)
    material_id: Mapped[int] = mapped_column(ForeignKey("materials.id"))
    liked: Mapped[bool] = mapped_column(Boolean)
    score: Mapped[int | None] = mapped_column(Integer, comment="1–5")
    note: Mapped[str | None] = mapped_column(Text)
    consultation: Mapped[Consultation] = relationship(back_populates="ratings")


class Formulation(TimestampMixin, Base):
    __tablename__ = "formulations"
    id: Mapped[int] = mapped_column(primary_key=True)
    consultation_id: Mapped[int | None] = mapped_column(ForeignKey("consultations.id"), index=True)
    name: Mapped[str] = mapped_column(String(120))
    total_solvent_fraction: Mapped[float] = mapped_column(Float)
    components: Mapped[list] = mapped_column(
        JSON, comment="[{material_id, name, role, mole_fraction, gamma, odor_value}]"
    )
    score: Mapped[float | None] = mapped_column(Float, comment="OV balance, lower is better")
    engine_version: Mapped[str] = mapped_column(String(20))


class OrderStatus(str, enum.Enum):
    pending = "pending"
    paid = "paid"
    macerating = "macerating"
    ready = "ready"
    delivered = "delivered"
    cancelled = "cancelled"


class Order(TimestampMixin, Base):
    __tablename__ = "orders"
    id: Mapped[int] = mapped_column(primary_key=True)
    customer_id: Mapped[int] = mapped_column(ForeignKey("customers.id"), index=True)
    formulation_id: Mapped[int] = mapped_column(ForeignKey("formulations.id"))
    volume_ml: Mapped[float] = mapped_column(Float)
    concentration_pct: Mapped[float] = mapped_column(Float, comment="fragrance oil % in final product")
    price: Mapped[float | None] = mapped_column(Float)
    status: Mapped[OrderStatus] = mapped_column(Enum(OrderStatus), default=OrderStatus.pending)
    maceration_start: Mapped[date | None] = mapped_column(Date)
    ready_date: Mapped[date | None] = mapped_column(Date)


class Feedback(TimestampMixin, Base):
    """After-use satisfaction: the label the recommender learns from."""

    __tablename__ = "feedback"
    id: Mapped[int] = mapped_column(primary_key=True)
    order_id: Mapped[int] = mapped_column(ForeignKey("orders.id"), unique=True)
    rating: Mapped[int] = mapped_column(Integer, comment="1–5 overall")
    longevity_rating: Mapped[int | None] = mapped_column(Integer)
    matches_brief: Mapped[int | None] = mapped_column(Integer, comment="1–5: does it smell like what they asked for")
    would_reorder: Mapped[bool | None] = mapped_column(Boolean)
    comments: Mapped[str | None] = mapped_column(Text)
