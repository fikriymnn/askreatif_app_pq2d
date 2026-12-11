# ASKREATIF API

FastAPI + PostgreSQL backend for the ASKREATIF perfume consultant app
(roadmap phase 1). It owns the material database and the odour-value
calculation; the Flutter app becomes a client.

## Run

```bash
cd backend
cp .env.example .env          # change the password
docker compose up --build
```

- API docs: http://localhost:8000/docs
- Health: http://localhost:8000/health

On every start the tables are created if needed and the reference data
in `app/seed/` is applied (26 ABC families, 43 materials). Existing rows are
never overwritten: only empty fields are filled and missing source citations
added, so edits made through the API stay.

ABC family per material: 32 are taken from the PerfumersWorld Catalogue
2017–18 (exact catalogue entry stored in `sources.abc_family`); 9 that
PerfumersWorld does not list carry an ASKREATIF suggestion with the odour
description and its source, marked "confirm"; 2 are unclassified.

## Endpoints (v1)

| Method | Path | Purpose |
|---|---|---|
| GET | `/api/v1/abc-families` | Odour families A–Z with source |
| GET | `/api/v1/materials?q=&family=&solvent=&in_stock=` | Material list / search |
| GET | `/api/v1/materials/{id}` | One material |
| POST | `/api/v1/materials` | Add a material (UNIFAC groups validated) |
| PATCH | `/api/v1/materials/{id}` | Edit fields, e.g. density, ABC family, sources |
| POST | `/api/v1/calc/solve` | Balance odour values → mole fractions, γ, OV, grams |

## Units

| Field | Unit |
|---|---|
| `mw` | g/mol |
| `psat_pa` | Pa at 25 °C |
| `odor_threshold_g_m3` | g/m³ in air |
| `density_g_ml` | g/mL (needed for ml output, phase 2) |

`sources` holds a citation per field; `verified` is true only when Psat
and threshold come from a cited reference.

## Engine

- `app/engine/unifac.py` — original UNIFAC; R, Q and a_mn are read from the
  `thermo` package (Hansen et al. 1991), not typed by hand.
- `app/engine/odor.py` — OV_i = γ_i·x_i·Psat_i·M_i / (Thr_i·R·T)
  (Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435).
- `app/engine/solver.py` — balances fragrance OVs (same algorithm as the
  Flutter app's `lib/engine/ov_solver.dart`).

## Data sources

- PTD / odour value: Mata, Gomes & Rodrigues, *Flavour Fragr. J.* 20 (2005) 465;
  *Ind. Eng. Chem. Res.* 44 (2005) 4435; *AIChE J.* 52 (2006) 2938.
- UNIFAC parameters: Hansen et al. (1991), via Poling/Reid, *The Properties of
  Gases and Liquids*, and the `thermo` package.
- ABC odour families and RI: PerfumersWorld, *The ABCs of Perfumery*,
  https://www.perfumersworld.com/material-by-abc.php

## Tests

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements-dev.txt
pytest
```

Tests check UNIFAC against experimental γ∞ (benzene/water, ethanol/hexane),
reproduce Mata et al. (2006) Table 8, check every seeded molar mass against
its UNIFAC groups, and exercise the API on a temporary SQLite database.

## Next (roadmap)

- Alembic migrations (replace `create_all`) before real customer data
- Routers for customers, consultations, ratings, orders, feedback
- Solver v2: OV targets per note role, solvent OV limit, dry-down, ml output
