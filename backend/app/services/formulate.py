"""Shared by /calc/solve (preview) and /formulations (saved): load materials,
run the solver and build the per-component result."""

from fastapi import HTTPException, status
from sqlalchemy import select
from sqlalchemy.orm import Session

from ..engine.odor import Component, mixture_odor_values
from ..engine.solver import gram_composition, ov_balance, solve_ov_balance
from ..models import Material
from ..schemas import ComponentResult, SolveRequest, SolveResponse

ENGINE_VERSION = "1.0.0"


def _component(m: Material) -> Component:
    return Component(m.name, m.mw, m.psat_pa, m.odor_threshold_g_m3, m.unifac_groups)


def load_materials(db: Session, req: SolveRequest) -> tuple[list[Material], list[Material]]:
    ids = [*req.fragrance_ids, *(s.material_id for s in req.solvents)]
    found = {m.id: m for m in db.scalars(select(Material).where(Material.id.in_(ids)))}
    missing = [i for i in ids if i not in found]
    if missing:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"materials not found: {missing}")
    return [found[i] for i in req.fragrance_ids], [found[s.material_id] for s in req.solvents]


def compute(fragrances: list[Material], solvents: list[Material], req: SolveRequest) -> SolveResponse:
    """CPU-bound; call through run_in_threadpool from async routes."""
    ratios = [s.ratio for s in req.solvents]
    result = solve_ov_balance(
        [_component(m) for m in fragrances],
        [_component(m) for m in solvents],
        ratios,
        req.total_solvent_fraction,
    )
    materials = [*fragrances, *solvents]
    comps = [_component(m) for m in materials]
    x = [*result.fractions, *(r * req.total_solvent_fraction for r in ratios)]
    gammas, ov = mixture_odor_values(comps, x)
    grams = gram_composition(comps, x, req.batch_gram)
    n = len(fragrances)
    return SolveResponse(
        components=[
            ComponentResult(
                material_id=m.id,
                name=m.name,
                is_solvent=i >= n,
                mole_fraction=x[i],
                gamma=gammas[i],
                odor_value=ov[i],
                mass_fraction=grams[i]["mass_fraction"],
                mass_gram=grams[i]["mass_gram"],
            )
            for i, m in enumerate(materials)
        ],
        ov_balance=ov_balance(ov[:n]),
        converged=result.converged,
        iterations=result.iterations,
        solvent_dominates=max(ov[n:]) > max(ov[:n]),
        engine_version=ENGINE_VERSION,
    )
