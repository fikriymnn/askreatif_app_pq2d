from fastapi import APIRouter, Depends
from fastapi.concurrency import run_in_threadpool
from sqlalchemy.orm import Session

from ..db import get_session
from ..schemas import SolveRequest, SolveResponse
from ..services.formulate import compute, load_materials

router = APIRouter(prefix="/calc", tags=["calculation"])


@router.post("/solve", response_model=SolveResponse)
async def solve(body: SolveRequest, db: Session = Depends(get_session)):
    """Preview a formulation without saving it."""
    fragrances, solvents = load_materials(db, body)
    return await run_in_threadpool(compute, fragrances, solvents, body)
