"""Shared by /calc/solve (preview) and /formulations (saved): load materials,
run the solver and build the per-component result."""

from __future__ import annotations

import statistics

from fastapi import HTTPException, status
from sqlalchemy import select
from sqlalchemy.orm import Session

from ..engine.drydown import dry_down
from ..engine.headspace import headspace_abc, profile_or_family
from ..engine.notes import DEFAULT_ROLE_WEIGHTS, role_from_psat
from ..engine.odor import Component, mixture_odor_values
from ..engine.solver import gram_composition, solve_ov_balance, weighted_balance
from ..models import Material
from ..schemas import ComponentResult, DryDownStep, SolveRequest, SolveResponse

ENGINE_VERSION = "2.3.1"
CONCENTRATION_ITERATIONS = 8
# In a material's threshold citation: the value was measured in water, not air.
# Same text as lib/threshold_note.dart.
WATER_THRESHOLD_MARK = "NOT an air threshold"
# Start of a citation with no reference behind it.
UNVERIFIED_THRESHOLD_MARK = "ASKREATIF legacy dataset (source not recorded"


def _component(m: Material) -> Component:
    return Component(m.name, m.mw, m.psat_pa, m.odor_threshold_g_m3, m.unifac_groups)


def load_materials(db: Session, req: SolveRequest) -> tuple[list[Material], list[Material]]:
    ids = [*req.fragrance_ids, *(s.material_id for s in req.solvents)]
    found = {m.id: m for m in db.scalars(select(Material).where(Material.id.in_(ids)))}
    missing = [i for i in ids if i not in found]
    if missing:
        raise HTTPException(status.HTTP_404_NOT_FOUND, f"materials not found: {missing}")
    return [found[i] for i in req.fragrance_ids], [found[s.material_id] for s in req.solvents]


def roles_for(fragrances: list[Material], req: SolveRequest) -> list[str]:
    return [req.roles.get(m.id) or m.note_role or role_from_psat(m.psat_pa) for m in fragrances]


def _solvent_fraction_for(concentration_pct: float, frag_x: list[float], frag: list[Material],
                          ratios: list[float], solv: list[Material]) -> float:
    """Solvent mole fraction giving `concentration_pct` fragrance by mass,
    for a fixed relative fragrance composition."""
    s = sum(frag_x) or 1.0
    mf = sum(x / s * m.mw for x, m in zip(frag_x, frag))
    ms = sum(r * m.mw for r, m in zip(ratios, solv))
    w = concentration_pct / 100
    return (1 - w) * mf / (w * ms + (1 - w) * mf)


def _suggest_solvent_fraction(comps: list[Component], rel_frag: list[float], ratios: list[float],
                              n: int) -> float | None:
    """Largest solvent fraction where no solvent OV exceeds the median fragrance OV,
    keeping the fragrance materials' relative proportions."""

    def solvent_wins(s: float) -> bool:
        x = [*(v * (1 - s) for v in rel_frag), *(r * s for r in ratios)]
        _, ov = mixture_odor_values(comps, x)
        return max(ov[n:]) > statistics.median(ov[:n])

    lo, hi = 0.0, 0.99
    if solvent_wins(0.01):
        return None
    if not solvent_wins(hi):
        return hi
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if not solvent_wins(mid) else (lo, mid)
    return round(lo, 3)


def compute(fragrances: list[Material], solvents: list[Material], req: SolveRequest) -> SolveResponse:
    """CPU-bound; call through run_in_threadpool from async routes."""
    n = len(fragrances)
    ratios = [s.ratio for s in req.solvents]
    frag_c = [_component(m) for m in fragrances]
    solv_c = [_component(m) for m in solvents]
    roles = roles_for(fragrances, req)
    role_weights = {**DEFAULT_ROLE_WEIGHTS, **req.role_weights}
    weights = [role_weights[r] * req.material_weights.get(m.id, 1.0) for r, m in zip(roles, fragrances)]
    warnings: list[str] = []
    in_water = [m.name for m in fragrances
                if WATER_THRESHOLD_MARK in ((m.sources or {}).get("odor_threshold_g_m3") or "")]
    if in_water:
        warnings.append("Ambang bau " + ", ".join(in_water) + " adalah ambang di air, bukan di udara. "
                        "Takaran dan OV hasil hitungan ini belum bisa dijadikan acuan.")

    unverified = [m.name for m in fragrances
                  if ((m.sources or {}).get("odor_threshold_g_m3") or "").startswith(UNVERIFIED_THRESHOLD_MARK)]
    if unverified:
        warnings.append("Ambang bau " + ", ".join(unverified) + " belum terverifikasi karena sumbernya tidak "
                        "ditemukan. Periksa takarannya dengan uji cium.")

    def solve(s: float):
        return solve_ov_balance(frag_c, solv_c, ratios, s, weights=weights)

    if req.total_solvent_fraction is not None:
        s = req.total_solvent_fraction
        result = solve(s)
    else:
        # Find the solvent mole fraction that gives the requested mass %: a
        # fixed-point step from the current composition, then secant steps on
        # the actual concentration if the composition keeps shifting.
        target = req.concentration_pct

        def conc(res, s_):
            xs = [*res.fractions, *(r * s_ for r in ratios)]
            g = gram_composition([*frag_c, *solv_c], xs, 1.0)
            return 100 * sum(v["mass_fraction"] for v in g[:n])

        s = _solvent_fraction_for(target, [1.0] * n, fragrances, ratios, solvents)
        result = solve(s)
        prev: tuple[float, float] | None = None
        for _ in range(CONCENTRATION_ITERATIONS):
            err = conc(result, s) - target
            if abs(err) < 0.05:
                break
            if prev is None or prev[1] == err:
                s_new = _solvent_fraction_for(target, result.fractions, fragrances, ratios, solvents)
            else:
                s_new = s - err * (s - prev[0]) / (err - prev[1])
            prev = (s, err)
            s = min(max(s_new, 0.01), 0.99)
            result = solve(s)

    materials = [*fragrances, *solvents]
    comps = [*frag_c, *solv_c]
    x = [*result.fractions, *(r * s for r in ratios)]
    gammas, ov = mixture_odor_values(comps, x)
    mass = gram_composition(comps, x, 1.0)  # mass fractions
    concentration = 100 * sum(g["mass_fraction"] for g in mass[:n])

    # Batch size and volumes. Liquids: ml = g / density. Solids are weighed;
    # dissolved, they and materials without a density count as about 1 g/ml
    # (same as batchVolumeMl in lib/formulation_engine.dart).
    known = [(g["mass_fraction"], m) for g, m in zip(mass, materials)]
    unknown_density = [m.name for _, m in known if m.physical_state != "solid" and not m.density_g_ml]
    measurable = [m.physical_state != "solid" and bool(m.density_g_ml) for _, m in known]
    volume_per_g = sum(w / m.density_g_ml if ok else w for (w, m), ok in zip(known, measurable))
    mix_density = 1 / volume_per_g if any(measurable) else None
    if unknown_density:
        warnings.append("Densitas belum ada untuk: " + ", ".join(unknown_density)
                        + " — volume ml campuran hanya perkiraan.")
    if req.volume_ml is not None:
        if mix_density is None:
            raise HTTPException(status.HTTP_422_UNPROCESSABLE_ENTITY, "no densities known; use batch_gram")
        batch_gram = req.volume_ml * mix_density
    else:
        batch_gram = req.batch_gram

    components = []
    for i, m in enumerate(materials):
        grams = mass[i]["mass_fraction"] * batch_gram
        vol = grams / m.density_g_ml if m.physical_state != "solid" and m.density_g_ml else None
        components.append(ComponentResult(
            material_id=m.id, name=m.name, is_solvent=i >= n,
            role=roles[i] if i < n else None,
            target_weight=weights[i] if i < n else None,
            physical_state=m.physical_state,
            mole_fraction=x[i], gamma=gammas[i], odor_value=ov[i],
            mass_fraction=mass[i]["mass_fraction"], mass_gram=grams, volume_ml=vol,
        ))
    faint = [m.name for m, v in zip(fragrances, ov[:n]) if v < 1]
    if faint:
        warnings.append(
            "OV < 1 (di bawah ambang bau, praktis tidak tercium) untuk: " + ", ".join(faint)
            + ". Periksa data Psat/ambang bau bahan ini sebelum dipakai."
        )
    capped = [m.name for m, g in zip(fragrances, mass[:n])
              if g["mass_fraction"] / max(concentration / 100, 1e-12) > 0.45]
    if capped:
        warnings.append("Mendekati batas 50% konsentrat: " + ", ".join(capped)
                        + " — biasanya tanda OV bahan ini sulit mencapai target.")
    solids = [m.name for m in fragrances if m.physical_state == "solid"]
    if solids:
        warnings.append("Bahan padat ditimbang (gram), bukan diukur ml: " + ", ".join(solids) + ".")

    profiles = [profile_or_family(m.abc_profile, m.abc_family) for m in fragrances]
    dominates = max(ov[n:]) > max(ov[:n])
    suggested = None
    if dominates:
        rel = [v / sum(result.fractions) for v in result.fractions]
        suggested = _suggest_solvent_fraction(comps, rel, ratios, n)
        warnings.append(
            "Pelarut punya OV tertinggi saat baru disemprot. Untuk etanol ini wajar karena cepat "
            "menguap (lihat dry-down); kalau pelarutnya lambat menguap (mis. DPG), pertimbangkan "
            "fraksi pelarut" + (f" ≤ {suggested:.2f}." if suggested is not None else " yang lebih kecil.")
        )
    if not result.converged:
        warnings.append("Solver belum mencapai target keseimbangan; hasil adalah komposisi terbaik yang ditemukan.")

    steps: list[DryDownStep] = []
    if req.dry_down:
        for p in dry_down(comps, x):
            present = [i for i in range(n) if p.mole_fractions[i] > 1e-9]
            bal = weighted_balance([p.odor_values[i] for i in present], [weights[i] for i in present]) \
                if len(present) >= 2 else 0.0
            dom = max(range(len(comps)), key=lambda i: p.odor_values[i])
            steps.append(DryDownStep(
                t_seconds=p.t_seconds, label=p.label, remaining_mass_pct=p.remaining_mass_pct,
                odor_values={c.name: v for c, v in zip(comps, p.odor_values)},
                dominant=comps[dom].name, ov_balance=bal,
                headspace_abc=headspace_abc(p.odor_values[:n], profiles),
            ))

    return SolveResponse(
        components=components,
        ov_balance=weighted_balance(ov[:n], weights),
        converged=result.converged,
        iterations=result.iterations,
        total_solvent_fraction=s,
        concentration_pct=concentration,
        batch_gram=batch_gram,
        volume_ml=req.volume_ml if req.volume_ml is not None else (batch_gram / mix_density if mix_density else None),
        mixture_density_g_ml=mix_density,
        solvent_dominates=dominates,
        suggested_solvent_fraction=suggested,
        headspace_abc=headspace_abc(ov[:n], profiles),
        dry_down=steps,
        warnings=warnings,
        engine_version=ENGINE_VERSION,
    )
