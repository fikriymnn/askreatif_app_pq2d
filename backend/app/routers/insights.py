"""Phase 4: brief → family suggestions, material ranking from history,
consultation statistics, and the editable keyword rules."""

from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone

from fastapi import APIRouter, Depends, HTTPException, Query, status
from sqlalchemy import case, func, select
from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import Session, selectinload

from ..db import get_session
from ..engine.brief import MaterialStat, PastSession, Rule, content_words, suggest
from ..engine.regulatory import is_prohibited
from ..models import (
    AbcFamily,
    BriefKeyword,
    Consultation,
    Customer,
    Feedback,
    Formulation,
    Material,
    MaterialRating,
    Order,
    OrderStatus,
)
from ..schemas import (
    BriefKeywordIn,
    BriefKeywordOut,
    BriefKeywordUpdate,
    CountItem,
    FamilySuggestion,
    FeedbackSummary,
    MaterialRank,
    StatsOut,
    SuggestFamiliesIn,
    SuggestFamiliesOut,
)

router = APIRouter(tags=["insights"])

PAID = {OrderStatus.paid, OrderStatus.macerating, OrderStatus.ready, OrderStatus.delivered}


def _family_names(db: Session) -> dict[str, str]:
    return {f.code: f.name for f in db.scalars(select(AbcFamily))}


def _history(db: Session) -> list[PastSession]:
    fam = dict(db.execute(select(Material.id, Material.abc_family)).all())
    out = []
    for c in db.scalars(select(Consultation).options(selectinload(Consultation.ratings))):
        liked = [fam[r.material_id] for r in c.ratings if r.liked and fam.get(r.material_id)]
        out.append(PastSession(c.brief, liked))
    return out


def _material_stats(db: Session) -> dict[int, MaterialStat]:
    rows = db.execute(
        select(
            MaterialRating.material_id,
            func.sum(case((MaterialRating.liked.is_(True), 1), else_=0)),
            func.count(),
            func.coalesce(func.sum(MaterialRating.score), 0),
            func.count(MaterialRating.score),
        ).group_by(MaterialRating.material_id)
    ).all()
    stats = {}
    for mid, liked, n, ssum, sn in rows:
        liked = int(liked or 0)
        stats[mid] = MaterialStat(mid, liked, int(n) - liked, int(ssum), int(sn))
    return stats


def _rank(m: Material, st: MaterialStat | None) -> MaterialRank:
    st = st or MaterialStat(m.id, 0, 0, 0, 0)
    return MaterialRank(
        material_id=m.id,
        name=m.name,
        abc_family=m.abc_family,
        in_stock=m.in_stock,
        liked=st.liked,
        disliked=st.disliked,
        avg_score=round(st.score_sum / st.score_n, 2) if st.score_n else None,
        rank=round(st.rank, 4),
    )


# ------------------------------------------------------------------ suggestions
@router.post("/suggest/families", response_model=SuggestFamiliesOut)
def suggest_families(body: SuggestFamiliesIn, db: Session = Depends(get_session)):
    """Rank ABC families for a brief; every score comes with its reasons."""
    rules = [Rule(k.keyword, k.family, k.weight, k.source) for k in db.scalars(select(BriefKeyword)) if k.weight > 0]
    names = _family_names(db)
    history = _history(db) if body.use_history else []
    s = suggest(body.brief, rules, history, names, limit=body.limit)
    top = s.families[0].score if s.families else 1.0

    def out(fs, conf):
        return FamilySuggestion(
            code=fs.code, name=names.get(fs.code, fs.code), score=round(fs.score, 3),
            confidence=round(conf, 3), reasons=fs.reasons,
        )

    return SuggestFamiliesOut(
        families=[out(f, f.score / top) for f in s.families],
        avoid=[out(f, 0.0) for f in s.avoid],
        matched=s.matched,
        negated=s.negated,
        history_sessions=sum(1 for h in history if h.liked_families),
    )


@router.get("/suggest/materials", response_model=list[MaterialRank])
def suggest_materials(
    families: list[str] = Query(default=[], description="ABC codes; empty = all fragrance materials"),
    db: Session = Depends(get_session),
):
    """Fragrance materials ranked by how often customers liked them; prohibited ones are left out."""
    stmt = select(Material).where(Material.is_solvent.is_(False))
    if families:
        stmt = stmt.where(Material.abc_family.in_([f.upper() for f in families]))
    stats = _material_stats(db)
    ranked = [_rank(m, stats.get(m.id)) for m in db.scalars(stmt) if not is_prohibited(m.cas, m.name)]
    return sorted(ranked, key=lambda r: (-r.rank, -r.liked, r.name))


# ----------------------------------------------------------------------- stats
@router.get("/stats", response_model=StatsOut)
def stats(db: Session = Depends(get_session)):
    """Numbers for the consultant dashboard."""
    now = datetime.now(timezone.utc)
    since = now - timedelta(days=30)
    count = lambda model: db.scalar(select(func.count()).select_from(model)) or 0  # noqa: E731

    orders = db.scalars(select(Order)).all()
    by_status = Counter(o.status.value for o in orders)
    revenue = sum(o.price or 0 for o in orders if o.status in PAID)

    def recent(rows):
        n = 0
        for r in rows:
            ts = r.created_at if r.created_at.tzinfo else r.created_at.replace(tzinfo=timezone.utc)
            n += ts >= since
        return n

    fb = db.scalars(select(Feedback)).all()

    def avg(vals):
        vals = [v for v in vals if v is not None]
        return round(sum(vals) / len(vals), 2) if vals else None

    reorder = [f.would_reorder for f in fb if f.would_reorder is not None]

    materials = {m.id: m for m in db.scalars(select(Material))}
    mstats = _material_stats(db)
    top = sorted(
        (_rank(materials[mid], st) for mid, st in mstats.items() if mid in materials),
        key=lambda r: (-r.liked, -r.rank, r.name),
    )[:10]

    names = _family_names(db)
    fam_liked: Counter[str] = Counter()
    for mid, st in mstats.items():
        code = materials[mid].abc_family if mid in materials else None
        if code and st.liked:
            fam_liked[code] += st.liked

    consultations = db.scalars(select(Consultation)).all()
    terms: Counter[str] = Counter()
    for c in consultations:
        terms.update(content_words(c.brief))

    return StatsOut(
        customers=count(Customer),
        consultations=len(consultations),
        formulations=count(Formulation),
        orders_total=len(orders),
        orders_by_status={s.value: by_status.get(s.value, 0) for s in OrderStatus},
        revenue=revenue,
        consultations_30d=recent(consultations),
        orders_30d=recent(orders),
        feedback=FeedbackSummary(
            count=len(fb),
            avg_rating=avg(f.rating for f in fb),
            avg_longevity=avg(f.longevity_rating for f in fb),
            avg_matches_brief=avg(f.matches_brief for f in fb),
            would_reorder_pct=round(100 * sum(reorder) / len(reorder), 1) if reorder else None,
        ),
        top_materials=top,
        families_liked=[CountItem(key=k, label=names.get(k, k), count=v) for k, v in fam_liked.most_common()],
        brief_terms=[CountItem(key=k, label=k, count=v) for k, v in terms.most_common(15)],
    )


# ----------------------------------------------------------------- rule admin
@router.get("/brief-keywords", response_model=list[BriefKeywordOut])
def list_keywords(
    q: str | None = None, family: str | None = Query(None, min_length=1, max_length=1),
    db: Session = Depends(get_session),
):
    stmt = select(BriefKeyword).order_by(BriefKeyword.keyword, BriefKeyword.family)
    if q:
        stmt = stmt.where(BriefKeyword.keyword.ilike(f"%{q.lower()}%"))
    if family:
        stmt = stmt.where(BriefKeyword.family == family.upper())
    return db.scalars(stmt).all()


@router.post("/brief-keywords", response_model=BriefKeywordOut, status_code=status.HTTP_201_CREATED)
def add_keyword(body: BriefKeywordIn, db: Session = Depends(get_session)):
    fam = body.family.upper()
    if db.get(AbcFamily, fam) is None:
        raise HTTPException(422, f"unknown ABC family '{fam}'")
    row = BriefKeyword(keyword=body.keyword.strip().lower(), family=fam, weight=body.weight, source=body.source)
    db.add(row)
    try:
        db.commit()
    except IntegrityError:
        db.rollback()
        raise HTTPException(status.HTTP_409_CONFLICT, "rule already exists; change its weight instead") from None
    db.refresh(row)
    return row


@router.patch("/brief-keywords/{rule_id}", response_model=BriefKeywordOut)
def set_keyword_weight(rule_id: int, body: BriefKeywordUpdate, db: Session = Depends(get_session)):
    """Change a rule's weight; 0 switches it off (rules are not deleted)."""
    row = db.get(BriefKeyword, rule_id)
    if row is None:
        raise HTTPException(status.HTTP_404_NOT_FOUND, "rule not found")
    row.weight = body.weight
    db.commit()
    db.refresh(row)
    return row
