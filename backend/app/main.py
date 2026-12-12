from contextlib import asynccontextmanager

from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware

from .config import settings
from .db import SessionLocal
from .migrate import run_migrations
from .routers import calc, consultations, insights, materials, orders
from .seed.load import seed


@asynccontextmanager
async def lifespan(app: FastAPI):
    run_migrations()
    if settings.seed_on_startup:
        with SessionLocal() as db:
            seed(db)
    yield


app = FastAPI(title="ASKREATIF API", version="0.5.0", lifespan=lifespan)
app.add_middleware(
    CORSMiddleware,
    allow_origins=settings.cors_origins,
    allow_methods=["*"],
    allow_headers=["*"],
)
app.include_router(materials.router, prefix="/api/v1")
app.include_router(calc.router, prefix="/api/v1")
app.include_router(consultations.router, prefix="/api/v1")
app.include_router(orders.router, prefix="/api/v1")
app.include_router(insights.router, prefix="/api/v1")


@app.get("/health", tags=["meta"])
def health():
    return {"status": "ok"}
