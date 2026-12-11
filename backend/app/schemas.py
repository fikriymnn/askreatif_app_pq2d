from __future__ import annotations

from datetime import date, datetime

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .engine.unifac import UnknownGroupError, validate_groups
from .models import OrderStatus


class AbcFamilyOut(BaseModel):
    model_config = ConfigDict(from_attributes=True)
    code: str
    name: str
    description: str
    source: str


class MaterialBase(BaseModel):
    name: str = Field(min_length=1, max_length=120)
    cas: str | None = None
    mw: float = Field(gt=0, description="g/mol")
    psat_pa: float = Field(gt=0, description="Pa at 25 °C")
    odor_threshold_g_m3: float = Field(gt=0, description="g/m³ in air")
    density_g_ml: float | None = Field(default=None, gt=0)
    unifac_groups: dict[str, int]
    abc_family: str | None = Field(default=None, min_length=1, max_length=1)
    relative_impact: float | None = None
    odor_life_hours: float | None = None
    note_role: str | None = Field(default=None, pattern="^(top|heart|base)$")
    is_solvent: bool = False
    in_stock: bool = True
    verified: bool = False
    sources: dict[str, str] = Field(default_factory=dict)
    notes: str | None = None

    @field_validator("unifac_groups")
    @classmethod
    def _known_groups(cls, v: dict[str, int]) -> dict[str, int]:
        if not v or any(c <= 0 for c in v.values()):
            raise ValueError("unifac_groups needs at least one group with a positive count")
        try:
            validate_groups(v)
        except UnknownGroupError as exc:
            raise ValueError(str(exc)) from exc
        return v


class MaterialCreate(MaterialBase):
    pass


class MaterialUpdate(BaseModel):
    """Partial update; every field optional."""

    cas: str | None = None
    mw: float | None = Field(default=None, gt=0)
    psat_pa: float | None = Field(default=None, gt=0)
    odor_threshold_g_m3: float | None = Field(default=None, gt=0)
    density_g_ml: float | None = Field(default=None, gt=0)
    unifac_groups: dict[str, int] | None = None
    abc_family: str | None = None
    relative_impact: float | None = None
    odor_life_hours: float | None = None
    note_role: str | None = Field(default=None, pattern="^(top|heart|base)$")
    is_solvent: bool | None = None
    in_stock: bool | None = None
    verified: bool | None = None
    sources: dict[str, str] | None = None
    notes: str | None = None

    @field_validator("unifac_groups")
    @classmethod
    def _known_groups(cls, v: dict[str, int] | None) -> dict[str, int] | None:
        return None if v is None else MaterialBase._known_groups(v)


class MaterialOut(MaterialBase):
    model_config = ConfigDict(from_attributes=True)
    id: int


class SolventPart(BaseModel):
    material_id: int
    ratio: float = Field(gt=0, le=1, description="share inside the solvent part")


class SolveRequest(BaseModel):
    fragrance_ids: list[int] = Field(min_length=2)
    solvents: list[SolventPart] = Field(min_length=1)
    total_solvent_fraction: float = Field(gt=0, lt=1, description="mole fraction")
    batch_gram: float = Field(default=100, gt=0)

    @model_validator(mode="after")
    def _ratios_sum_to_one(self) -> SolveRequest:
        if abs(sum(s.ratio for s in self.solvents) - 1) > 1e-6:
            raise ValueError("solvent ratios must sum to 1")
        if len(set(self.fragrance_ids)) != len(self.fragrance_ids):
            raise ValueError("fragrance_ids must be unique")
        return self


class ComponentResult(BaseModel):
    material_id: int
    name: str
    is_solvent: bool
    mole_fraction: float
    gamma: float
    odor_value: float
    mass_fraction: float
    mass_gram: float


class SolveResponse(BaseModel):
    components: list[ComponentResult]
    ov_balance: float
    converged: bool
    iterations: int
    solvent_dominates: bool = Field(description="True when a solvent has the highest odour value")
    engine_version: str


# ---------------------------------------------------------------- consultant flow

class CustomerIn(BaseModel):
    name: str = Field(min_length=1, max_length=120)
    phone: str | None = Field(default=None, max_length=30)
    email: str | None = Field(default=None, max_length=120)
    notes: str | None = None


class CustomerUpdate(BaseModel):
    name: str | None = Field(default=None, min_length=1, max_length=120)
    phone: str | None = Field(default=None, max_length=30)
    email: str | None = Field(default=None, max_length=120)
    notes: str | None = None


class CustomerOut(CustomerIn):
    model_config = ConfigDict(from_attributes=True)
    id: int
    created_at: datetime


class RatingIn(BaseModel):
    material_id: int
    liked: bool
    score: int | None = Field(default=None, ge=1, le=5)
    note: str | None = None


class RatingOut(RatingIn):
    model_config = ConfigDict(from_attributes=True)
    id: int
    created_at: datetime


class ConsultationIn(BaseModel):
    customer_id: int
    brief: str = Field(min_length=1, description="customer's own words, e.g. 'manis dan elegan'")
    tags: list[str] = Field(default_factory=list)
    suggested_families: list[str] = Field(default_factory=list)
    consultant: str | None = Field(default=None, max_length=120)


class ConsultationOut(ConsultationIn):
    model_config = ConfigDict(from_attributes=True)
    id: int
    created_at: datetime
    ratings: list[RatingOut] = []


class FormulationIn(SolveRequest):
    name: str = Field(min_length=1, max_length=120)
    consultation_id: int | None = None


class FormulationOut(BaseModel):
    model_config = ConfigDict(from_attributes=True)
    id: int
    consultation_id: int | None
    name: str
    total_solvent_fraction: float
    components: list[ComponentResult]
    score: float | None
    engine_version: str
    created_at: datetime


class OrderIn(BaseModel):
    customer_id: int
    formulation_id: int
    volume_ml: float = Field(gt=0)
    concentration_pct: float = Field(gt=0, le=100, description="fragrance oil % in the final product")
    price: float | None = Field(default=None, ge=0)


class OrderStatusUpdate(BaseModel):
    status: OrderStatus
    maceration_start: date | None = Field(default=None, description="defaults to today when starting maceration")
    maceration_days: int = Field(default=7, ge=1, le=90)


class OrderOut(OrderIn):
    model_config = ConfigDict(from_attributes=True)
    id: int
    status: OrderStatus
    maceration_start: date | None
    ready_date: date | None
    created_at: datetime


class FeedbackIn(BaseModel):
    rating: int = Field(ge=1, le=5)
    longevity_rating: int | None = Field(default=None, ge=1, le=5)
    matches_brief: int | None = Field(default=None, ge=1, le=5)
    would_reorder: bool | None = None
    comments: str | None = None


class FeedbackOut(FeedbackIn):
    model_config = ConfigDict(from_attributes=True)
    id: int
    order_id: int
    created_at: datetime
