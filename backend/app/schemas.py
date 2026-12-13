from __future__ import annotations

from datetime import date, datetime

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .engine.headspace import normalise_profile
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
    physical_state: str | None = Field(default=None, pattern="^(liquid|solid)$")
    unifac_groups: dict[str, int]
    abc_family: str | None = Field(default=None, min_length=1, max_length=1)
    abc_profile: dict[str, float] | None = Field(
        default=None, description="ABC letter → share of the odour in %; normalised to total 100"
    )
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

    @field_validator("abc_profile")
    @classmethod
    def _profile(cls, v: dict[str, float] | None) -> dict[str, float] | None:
        return None if v is None else normalise_profile(v)


class MaterialCreate(MaterialBase):
    pass


class MaterialUpdate(BaseModel):
    """Partial update; every field optional."""

    cas: str | None = None
    mw: float | None = Field(default=None, gt=0)
    psat_pa: float | None = Field(default=None, gt=0)
    odor_threshold_g_m3: float | None = Field(default=None, gt=0)
    density_g_ml: float | None = Field(default=None, gt=0)
    physical_state: str | None = Field(default=None, pattern="^(liquid|solid)$")
    unifac_groups: dict[str, int] | None = None
    abc_family: str | None = None
    abc_profile: dict[str, float] | None = None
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

    @field_validator("abc_profile")
    @classmethod
    def _profile(cls, v: dict[str, float] | None) -> dict[str, float] | None:
        return None if v is None else normalise_profile(v)


class MaterialOut(MaterialBase):
    model_config = ConfigDict(from_attributes=True)
    id: int


class SolventPart(BaseModel):
    material_id: int
    ratio: float = Field(gt=0, le=1, description="share inside the solvent part")


class SolveRequest(BaseModel):
    fragrance_ids: list[int] = Field(min_length=2)
    solvents: list[SolventPart] = Field(min_length=1)
    total_solvent_fraction: float | None = Field(
        default=None, gt=0, lt=1, description="solvent mole fraction; give this or concentration_pct"
    )
    concentration_pct: float | None = Field(
        default=None, gt=0, lt=100,
        description="fragrance materials as mass % of the finished product (e.g. EDP 15–20, EDT 5–15)",
    )
    batch_gram: float = Field(default=100, gt=0)
    volume_ml: float | None = Field(
        default=None, gt=0, description="finished volume; when set, overrides batch_gram"
    )
    roles: dict[int, str] = Field(
        default_factory=dict,
        description="material_id → top|heart|base; else the material's note_role, else from Psat",
    )
    role_weights: dict[str, float] = Field(
        default_factory=dict, description="target OV ratio per role; defaults top 2, heart 1, base 1"
    )
    material_weights: dict[int, float] = Field(
        default_factory=dict,
        description="material_id → extra factor on its target OV (default 1), e.g. 1.5 = smell it more",
    )
    dry_down: bool = True

    @model_validator(mode="after")
    def _check(self) -> SolveRequest:
        if abs(sum(s.ratio for s in self.solvents) - 1) > 1e-6:
            raise ValueError("solvent ratios must sum to 1")
        if len(set(self.fragrance_ids)) != len(self.fragrance_ids):
            raise ValueError("fragrance_ids must be unique")
        if (self.total_solvent_fraction is None) == (self.concentration_pct is None):
            raise ValueError("give exactly one of total_solvent_fraction or concentration_pct")
        for mid, role in self.roles.items():
            if role not in ("top", "heart", "base"):
                raise ValueError(f"role for material {mid} must be top, heart or base")
        for role, w in self.role_weights.items():
            if role not in ("top", "heart", "base") or not w > 0:
                raise ValueError("role_weights keys are top/heart/base with positive values")
        for mid, w in self.material_weights.items():
            if mid not in self.fragrance_ids:
                raise ValueError(f"material_weights: {mid} is not one of the fragrance_ids")
            if not 0.05 <= w <= 20:
                raise ValueError("material_weights must be between 0.05 and 20")
        return self


class ComponentResult(BaseModel):
    material_id: int
    name: str
    is_solvent: bool
    role: str | None = Field(default=None, description="top | heart | base (fragrances only)")
    target_weight: float | None = None
    physical_state: str | None = None
    mole_fraction: float
    gamma: float
    odor_value: float
    mass_fraction: float
    mass_gram: float
    volume_ml: float | None = Field(
        default=None, description="only for liquids with a known density; solids are weighed"
    )


class DryDownStep(BaseModel):
    t_seconds: float
    label: str
    remaining_mass_pct: float
    odor_values: dict[str, float] = Field(description="material name → OV in the remaining film")
    dominant: str
    ov_balance: float = Field(description="weighted balance of the fragrance materials still present")
    headspace_abc: dict[str, float] = Field(
        default_factory=dict, description="ABC letter → % of the fragrance headspace at this time"
    )


class SolveResponse(BaseModel):
    components: list[ComponentResult]
    ov_balance: float = Field(description="weighted: 0 means every material hits its role target")
    converged: bool
    iterations: int
    total_solvent_fraction: float
    concentration_pct: float = Field(description="fragrance materials, mass % of the product")
    batch_gram: float
    volume_ml: float | None
    mixture_density_g_ml: float | None
    solvent_dominates: bool = Field(description="True when a solvent has the highest odour value")
    suggested_solvent_fraction: float | None = Field(
        default=None,
        description="largest solvent mole fraction at which no solvent out-smells the median material",
    )
    headspace_abc: dict[str, float] = Field(
        default_factory=dict,
        description="ABC letter → % of the fragrance headspace right after spraying (solvents excluded)",
    )
    dry_down: list[DryDownStep] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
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


# ------------------------------------------------------------ phase 4: insights

class BriefKeywordIn(BaseModel):
    keyword: str = Field(min_length=1, max_length=60)
    family: str = Field(min_length=1, max_length=1)
    weight: float = Field(default=0.6, ge=0, le=3)
    source: str = Field(default="Ditambahkan konsultan", max_length=300)


class BriefKeywordUpdate(BaseModel):
    weight: float = Field(ge=0, le=3, description="0 switches the rule off")


class BriefKeywordOut(BriefKeywordIn):
    model_config = ConfigDict(from_attributes=True)
    id: int


class SuggestFamiliesIn(BaseModel):
    brief: str = Field(min_length=1, max_length=2000)
    limit: int = Field(default=5, ge=1, le=26)
    use_history: bool = True


class FamilySuggestion(BaseModel):
    code: str
    name: str
    score: float
    confidence: float = Field(description="score relative to the top family, 0–1")
    reasons: list[str]


class SuggestFamiliesOut(BaseModel):
    families: list[FamilySuggestion]
    avoid: list[FamilySuggestion]
    matched: list[str]
    negated: list[str]
    history_sessions: int = Field(description="past sessions with liked materials the history layer could use")


class MaterialRank(BaseModel):
    material_id: int
    name: str
    abc_family: str | None
    in_stock: bool
    liked: int
    disliked: int
    avg_score: float | None
    rank: float = Field(description="smoothed like rate; 0.5 = no data yet")


class CountItem(BaseModel):
    key: str
    label: str
    count: int


class FeedbackSummary(BaseModel):
    count: int
    avg_rating: float | None
    avg_longevity: float | None
    avg_matches_brief: float | None
    would_reorder_pct: float | None


class StatsOut(BaseModel):
    customers: int
    consultations: int
    formulations: int
    orders_total: int
    orders_by_status: dict[str, int]
    revenue: float = Field(description="sum of prices of orders that were paid (paid onwards, not cancelled)")
    consultations_30d: int
    orders_30d: int
    feedback: FeedbackSummary
    top_materials: list[MaterialRank]
    families_liked: list[CountItem]
    brief_terms: list[CountItem]


# ------------------------------------------------------------------ recommendations (phase 5g)
class RecommendRequest(SolveRequest):
    target_families: list[str] = Field(
        default_factory=list, description="ABC letters the brief asks for; enables off-brief checks and family gaps"
    )
    max_candidates: int = Field(default=3, ge=1, le=6)

    @field_validator("target_families")
    @classmethod
    def _letters(cls, v: list[str]) -> list[str]:
        out = []
        for x in v:
            letter = x.strip().upper()
            if len(letter) != 1 or not ("A" <= letter <= "Z"):
                raise ValueError(f"'{x}' is not an ABC letter A–Z")
            if letter not in out:
                out.append(letter)
        return out


class CandidateCheck(BaseModel):
    """The formula solved again with the swap."""

    ov_balance: float
    converged: bool
    warnings: list[str] = Field(default_factory=list)
    stuck: list[str] = Field(default_factory=list, description="materials at the floor or the ceiling after the swap")
    improves: bool = Field(default=False, description="ov_balance lower than the current formula's")


class Candidate(BaseModel):
    material_id: int
    name: str
    abc_profile: dict[str, float]
    role: str
    similarity: float = Field(description="cosine of ABC profiles (0–1)")
    strength_ratio: float | None = Field(default=None, description="S_candidate / S_original, S = Psat·M/Thr")
    in_stock: bool
    score: float
    reason: str
    partner_id: int | None = Field(default=None, description="second material when a pair is proposed")
    partner_name: str | None = None
    check: CandidateCheck | None = None


class MaterialAdvice(BaseModel):
    material_id: int
    name: str
    status: str = Field(description="ok | too_weak | too_strong | off_brief")
    message: str
    candidates: list[Candidate]


class Suggestion(BaseModel):
    kind: str = Field(description="family | role")
    family: str | None = None
    role: str | None = None
    message: str
    candidates: list[Candidate]


class RecommendResponse(BaseModel):
    ov_balance: float
    converged: bool
    materials: list[MaterialAdvice]
    additions: list[Suggestion]
