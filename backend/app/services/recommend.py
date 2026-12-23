"""Material recommendations for a formula.

1. Diagnose each fragrance material after solving:
   * too_weak   — stuck at the ceiling (50 % of the concentrate) and its OV
                  still below the target: it cannot be smelled enough;
   * too_strong — stuck at the floor and still above the target: even the
                  smallest dose is too loud;
   * off_brief  — target families were given and its ABC profile shares none.
2. For each flagged material, rank replacements from the catalogue:
       score = 0.55 · profile similarity + 0.30 · strength fit
             + 0.15 · same role band (+ 0.05 in stock)
   Profile similarity is the cosine of the ABC profiles (for off_brief: of the
   target families). Strength fit compares the intrinsic strength
   S = Psat · M / Thr with the ratio r* that would put the replacement in the
   middle of its allowed range (geometric mean of floor and ceiling):
       too_strong (at floor x_f, OV F× too high): r* = √(x_f / x_c) / F
       too_weak   (at ceiling x_c, OV F× too low): r* = F · √(x_c / x_f)
   fit = exp(−(log10(r / r*))² / (2 · 0.5²)), so a far weaker or far stronger
   material scores low too (it would hit the other bound). When no single material is
   similar enough, a pair is proposed whose summed profile covers the original
   (often from two families).
3. The best candidates are checked by solving the formula again with the swap.
4. Additions: target families with < 5 % of the headspace, and empty roles.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from ..engine.headspace import profile_or_family
from ..engine.notes import role_from_psat
from ..engine.regulatory import is_prohibited
from ..engine.solver import MAX_SHARE_OF_CONCENTRATE, min_fraction_for
from ..models import Material
from ..schemas import (
    Candidate, CandidateCheck, MaterialAdvice, RecommendRequest, RecommendResponse, SolveRequest, Suggestion,
)
from .formulate import compute, roles_for

TOLERANCE = 0.1          # |ln(OV/w) − mean| beyond which a stuck material counts as off target
SINGLE_SIMILARITY = 0.7  # below this, also look for a pair
LOW_FAMILY_SHARE = 5.0   # % of headspace under which a target family counts as missing
CHECK_PER_MATERIAL = 2   # swaps re-solved per flagged material
MAX_FLAGGED = 3

ROLE_LABEL = {"top": "top", "heart": "heart", "base": "base"}


def cosine(a: dict[str, float], b: dict[str, float]) -> float:
    keys = set(a) | set(b)
    dot = sum(a.get(k, 0) * b.get(k, 0) for k in keys)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return dot / (na * nb) if na and nb else 0.0


def strength(m: Material) -> float:
    return m.psat_pa * m.mw / m.odor_threshold_g_m3 if m.odor_threshold_g_m3 > 0 else 0.0


def role_of(m: Material) -> str:
    return m.note_role or role_from_psat(m.psat_pa)


def _profile(m: Material) -> dict[str, float]:
    return profile_or_family(m.abc_profile, m.abc_family)


def _top_letters(p: dict[str, float], k: int = 2) -> str:
    return ", ".join(f"{l} {round(v)}%" for l, v in sorted(p.items(), key=lambda kv: -kv[1])[:k])


@dataclass
class _Scored:
    m: Material
    score: float
    similarity: float
    ratio: float  # S_candidate / S_original (or None-like 0 for additions)


def _rank(pool: list[Material], ref_profile: dict[str, float], orig: Material | None, ideal: float | None,
          role: str | None) -> list[_Scored]:
    out = []
    s0 = strength(orig) if orig else 0.0
    for c in pool:
        sim = cosine(ref_profile, _profile(c))
        sc = strength(c)
        ratio = sc / s0 if s0 > 0 and sc > 0 else 0.0
        if ideal is not None:
            fit = math.exp(-(math.log10(ratio / ideal) ** 2) / (2 * 0.5 ** 2)) if ratio > 0 else 0.0
        else:
            fit = 0.5
        role_ok = 1.0 if role is None or role_of(c) == role else 0.0
        score = 0.55 * sim + 0.30 * fit + 0.15 * role_ok + (0.05 if c.in_stock else 0.0)
        out.append(_Scored(c, score, sim, ratio))
    return sorted(out, key=lambda s: -s.score)


def _reason(s: _Scored, status: str, orig: Material | None, target_letters: list[str]) -> str:
    parts = []
    prof = _profile(s.m)
    if status == "off_brief" and target_letters:
        hit = [l for l in target_letters if prof.get(l, 0) > 0]
        parts.append("sesuai brief: " + ", ".join(f"{l} {round(prof[l])}%" for l in hit) if hit else "profil mendekati brief")
    elif orig is not None:
        parts.append(f"profil mirip {round(100 * s.similarity)}% ({_top_letters(prof)})")
    if s.ratio > 0 and status in ("too_weak", "too_strong"):
        if s.ratio >= 1:
            parts.append(f"{s.ratio:.0f}× lebih kuat per mol" if s.ratio >= 2 else f"{s.ratio:.1f}× lebih kuat per mol")
        else:
            parts.append(f"{1 / s.ratio:.0f}× lebih lemah per mol" if s.ratio <= 0.5 else f"{1 / s.ratio:.1f}× lebih lemah per mol")
    parts.append(f"peran {role_of(s.m)}")
    if not s.m.in_stock:
        parts.append("stok kosong")
    return "; ".join(parts)


def _candidate(s: _Scored, status: str, orig: Material | None, target_letters: list[str]) -> Candidate:
    return Candidate(
        material_id=s.m.id,
        name=s.m.name,
        abc_profile=_profile(s.m),
        role=role_of(s.m),
        similarity=round(s.similarity, 3),
        strength_ratio=round(s.ratio, 3) if s.ratio else None,
        in_stock=s.m.in_stock,
        score=round(s.score, 3),
        reason=_reason(s, status, orig, target_letters),
    )


def _check(fragrances: list[Material], solvents: list[Material], req: SolveRequest,
           replace_id: int, new: list[Material]) -> CandidateCheck:
    frag = [m for m in fragrances if m.id != replace_id] + new
    ids = [m.id for m in frag]
    body = req.model_copy(update={
        "fragrance_ids": ids,
        "roles": {k: v for k, v in req.roles.items() if k in ids},
        "material_weights": {k: v for k, v in req.material_weights.items() if k in ids},
        "dry_down": False,
    })
    r = compute(frag, solvents, body)
    fragrant = 1 - r.total_solvent_fraction
    ceiling = max(MAX_SHARE_OF_CONCENTRATE * fragrant, fragrant / len(frag))
    floor = min_fraction_for(fragrant)
    stuck = [c.name for c in r.components if not c.is_solvent
             and (c.mole_fraction >= ceiling * (1 - 1e-6) or c.mole_fraction <= floor * (1 + 1e-6))]
    return CandidateCheck(ov_balance=round(r.ov_balance, 3), converged=r.converged, warnings=r.warnings[:3],
                          stuck=stuck)


def recommend(fragrances: list[Material], solvents: list[Material], catalogue: list[Material],
              req: RecommendRequest) -> RecommendResponse:
    base_req = SolveRequest(**req.model_dump(exclude={"target_families", "max_candidates"}))
    base_req = base_req.model_copy(update={"dry_down": False})
    res = compute(fragrances, solvents, base_req)
    n = len(fragrances)
    frag_rows = [c for c in res.components if not c.is_solvent]
    fragrant = 1 - res.total_solvent_fraction
    floor = min_fraction_for(fragrant)
    ceiling = max(MAX_SHARE_OF_CONCENTRATE * fragrant, fragrant / n)
    roles = roles_for(fragrances, base_req)
    log_dev = [math.log(max(c.odor_value, 1e-30) / (c.target_weight or 1.0)) for c in frag_rows]
    mean = sum(log_dev) / n
    targets = [l.upper() for l in req.target_families]
    target_vec = {l: 1.0 for l in targets}
    in_formula = {m.id for m in fragrances}
    pool = [m for m in catalogue if not m.is_solvent and m.id not in in_formula
            and not is_prohibited(m.cas, m.name)]

    statuses = []
    for m, row, d in zip(fragrances, frag_rows, log_dev):
        dev = d - mean
        status = "ok"
        if row.mole_fraction >= ceiling * (1 - 1e-6) and dev < -TOLERANCE:
            status = "too_weak"
        elif row.mole_fraction <= floor * (1 + 1e-6) and dev > TOLERANCE:
            status = "too_strong"
        elif targets and not any(_profile(m).get(l, 0) > 0 for l in targets):
            status = "off_brief"
        statuses.append((status, dev))
    # Candidates are searched for at most MAX_FLAGGED materials: balance
    # problems before brief mismatches, the worst first.
    order = sorted((i for i, (st, _) in enumerate(statuses) if st != "ok"),
                   key=lambda i: (statuses[i][0] == "off_brief", -abs(statuses[i][1])))
    searched = set(order[:MAX_FLAGGED])

    advice: list[MaterialAdvice] = []
    for i, (m, role) in enumerate(zip(fragrances, roles)):
        status, dev = statuses[i]
        if status == "ok":
            advice.append(MaterialAdvice(material_id=m.id, name=m.name, status="ok",
                                         message="Sesuai target.", candidates=[]))
            continue
        message = {
            "too_weak": f"Sudah di batas atas ({round(100 * MAX_SHARE_OF_CONCENTRATE)} % konsentrat) tapi masih "
                        f"{math.exp(-dev):.1f}× di bawah target. Butuh bahan yang lebih kuat.",
            "too_strong": f"Sudah di batas bawah tapi masih {math.exp(dev):.1f}× di atas target. "
                          "Butuh bahan yang lebih lemah.",
            "off_brief": "Profilnya tidak punya famili yang diminta brief (" + ", ".join(targets) + ").",
        }[status]
        if i not in searched:
            advice.append(MaterialAdvice(material_id=m.id, name=m.name, status=status, message=message, candidates=[]))
            continue
        factor = math.exp(abs(dev))
        ideal = {
            "too_strong": math.sqrt(floor / ceiling) / factor,
            "too_weak": factor * math.sqrt(ceiling / floor),
        }.get(status)
        ref = target_vec if status == "off_brief" else _profile(m)
        ranked = _rank(pool, ref, m, ideal, role)
        if status == "off_brief":  # nothing in the brief's families: say so, do not guess
            ranked = [s for s in ranked if s.similarity > 0]
        singles = [_candidate(s, status, m, targets) for s in ranked[: req.max_candidates]]

        # A pair from two families when nothing single is close enough.
        if ranked and ranked[0].similarity < SINGLE_SIMILARITY and status != "off_brief":
            first = ranked[0].m
            fp = _profile(first)
            residual = {k: v - fp.get(k, 0) for k, v in ref.items() if v - fp.get(k, 0) > 0}
            if residual:
                second = next((s for s in _rank([c for c in pool if c.id != first.id], residual, m, ideal, role)
                               if s.similarity > 0), None)
                if second is not None:
                    combo = {k: fp.get(k, 0) + _profile(second.m).get(k, 0) for k in set(fp) | set(_profile(second.m))}
                    sim = cosine(ref, combo)
                    if sim > ranked[0].similarity + 0.05:
                        c = _candidate(ranked[0], status, m, targets)
                        c.partner_id, c.partner_name = second.m.id, second.m.name
                        c.similarity = round(sim, 3)
                        c.reason = (f"gabungan {first.name} + {second.m.name} menutup profil {round(100 * sim)}% "
                                    f"({_top_letters(ref, 3)})")
                        singles.insert(1, c)

        for c in singles[:CHECK_PER_MATERIAL]:
            new = [x for x in catalogue if x.id in {c.material_id, c.partner_id}]
            try:
                c.check = _check(fragrances, solvents, base_req, m.id, new)
                c.check.improves = c.check.ov_balance < res.ov_balance - 0.01
            except Exception:  # a swap with unparameterised UNIFAC pairs etc.
                c.check = None
        # Verified swaps that end better first, then by score.
        singles.sort(key=lambda c: (c.check is None, not (c.check and c.check.improves),
                                    c.check.ov_balance if c.check else 0, -c.score))
        advice.append(MaterialAdvice(material_id=m.id, name=m.name, status=status, message=message,
                                     candidates=singles[: req.max_candidates]))

    # Additions: missing target families, empty roles.
    additions: list[Suggestion] = []
    for letter in targets:
        share = res.headspace_abc.get(letter, 0.0)
        if share >= LOW_FAMILY_SHARE:
            continue
        ranked = sorted((c for c in pool if _profile(c).get(letter, 0) > 0),
                        key=lambda c: (-_profile(c)[letter], not c.in_stock))[: req.max_candidates]
        additions.append(Suggestion(
            kind="family", family=letter,
            message=f"Famili {letter} hanya {share:.1f} % di headspace, padahal diminta brief.",
            candidates=[Candidate(material_id=c.id, name=c.name, abc_profile=_profile(c), role=role_of(c),
                                  similarity=round(_profile(c)[letter] / 100, 3), in_stock=c.in_stock,
                                  score=round(_profile(c)[letter] / 100, 3),
                                  reason=f"{letter} {round(_profile(c)[letter])}%; peran {role_of(c)}")
                        for c in ranked],
        ))
    present = set(roles)
    mix = res.headspace_abc or {}
    for role in ("heart", "base"):
        if role in present:
            continue
        ranked = _rank([c for c in pool if role_of(c) == role], target_vec or mix, None, None, role)
        additions.append(Suggestion(
            kind="role", role=role,
            message=f"Belum ada bahan {role} note; aroma akan cepat hilang." if role == "base"
            else "Belum ada bahan heart note; transisi dari top ke base akan kosong.",
            candidates=[_candidate(s, "add", None, targets) for s in ranked[: req.max_candidates]],
        ))

    return RecommendResponse(ov_balance=res.ov_balance, converged=res.converged, materials=advice,
                             additions=additions)
