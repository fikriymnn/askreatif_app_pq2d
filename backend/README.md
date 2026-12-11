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

Full, interactive list at `/docs`.

| Area | Method & path | Purpose |
|---|---|---|
| Materials | `GET /api/v1/abc-families` | Odour families A–Z with source |
| | `GET /api/v1/materials?q=&family=&solvent=&in_stock=` | Material list / search (filters combine with AND) |
| | `POST /api/v1/materials`, `PATCH /api/v1/materials/{id}` | Add / edit (UNIFAC groups and ABC family validated) |
| Calculation | `POST /api/v1/calc/solve` | Preview a formulation (not saved) |
| Customers | `GET/POST /api/v1/customers`, `GET/PATCH /api/v1/customers/{id}` | Customer records |
| Consultations | `GET/POST /api/v1/consultations`, `GET /api/v1/consultations/{id}` | Brief in the customer's words, tags, suggested ABC families |
| | `POST /api/v1/consultations/{id}/ratings` | Materials smelled: liked / score / note (whole session in one call) |
| Formulations | `POST /api/v1/formulations` | Compute on the server **and save** (optionally linked to a consultation) |
| | `GET /api/v1/formulations?consultation_id=`, `GET /api/v1/formulations/{id}` | Saved formulations |
| Orders | `POST /api/v1/orders`, `GET /api/v1/orders?status=&customer_id=` | Volume (ml), concentration %, price |
| | `POST /api/v1/orders/{id}/status` | pending → paid → macerating → ready → delivered; cancel only before maceration. Starting maceration sets `ready_date` (default 7 days) |
| Feedback | `POST/GET /api/v1/orders/{id}/feedback` | After-use rating, matches brief, would reorder — the label the recommender learns from |

## Database migrations

Schema changes go through Alembic (`migrations/`); the API applies pending
migrations on start. Databases created by the first version (with
`create_all`) are recognised and stamped at revision `0001`, not re-created.

After changing `app/models.py`:

```bash
alembic revision --autogenerate -m "describe the change"
# review the generated file in migrations/versions/, then restart the API
```

`tests/test_migrations.py` fails if the models and the migrations differ.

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
pytest                                   # SQLite
TEST_DATABASE_URL=postgresql+psycopg://askreatif:PASSWORD@localhost:5432/askreatif_test pytest
```

Use an empty, separate database for `TEST_DATABASE_URL`.

Tests check UNIFAC against experimental γ∞ (benzene/water, ethanol/hexane),
reproduce Mata et al. (2006) Table 8, check every seeded molar mass against
its UNIFAC groups, and exercise the API on a temporary SQLite database.

## Next (roadmap)

- Solver v2: OV targets per note role, solvent OV limit, dry-down, ml output
