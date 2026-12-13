from fastapi import APIRouter, Depends
from fastapi.concurrency import run_in_threadpool
from sqlalchemy import select
from sqlalchemy.orm import Session

from ..db import get_session
from ..models import Material
from ..schemas import RecommendRequest, RecommendResponse, SolveRequest, SolveResponse
from ..services.formulate import compute, load_materials
from ..services.recommend import recommend

router = APIRouter(prefix="/calc", tags=["calculation"])


@router.post("/solve", response_model=SolveResponse)
async def solve(body: SolveRequest, db: Session = Depends(get_session)):
    """Preview a formulation without saving it."""
    fragrances, solvents = load_materials(db, body)
    return await run_in_threadpool(compute, fragrances, solvents, body)


@router.post("/recommend", response_model=RecommendResponse)
async def recommend_materials(body: RecommendRequest, db: Session = Depends(get_session)):
    """Which materials miss their target, what could replace them, what is missing.

    Swaps are checked by solving again, so this takes a few seconds."""
    fragrances, solvents = load_materials(db, body)
    catalogue = list(db.scalars(select(Material)).all())
    return await run_in_threadpool(recommend, fragrances, solvents, catalogue, body)
