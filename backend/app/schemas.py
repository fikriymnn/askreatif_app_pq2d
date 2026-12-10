from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .engine.unifac import UnknownGroupError, validate_groups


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
