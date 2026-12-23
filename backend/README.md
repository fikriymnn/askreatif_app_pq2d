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
in `app/seed/` is applied (26 ABC families, 66 materials). Existing rows are
never overwritten: only empty fields are filled and missing source citations
added, so edits made through the API stay.

ABC family per material: 32 are taken from the PerfumersWorld Catalogue
2017–18 (exact catalogue entry stored in `sources.abc_family`); 9 that
PerfumersWorld does not list carry an ASKREATIF suggestion with the odour
description and its source, marked "confirm"; 2 are unclassified. The 23
materials added on 2026-12-23 use the largest share of their own ASKREATIF
profile, not PerfumersWorld data.

## Endpoints (v1)

Full, interactive list at `/docs`.

| Area | Method & path | Purpose |
|---|---|---|
| Materials | `GET /api/v1/abc-families` | Odour families A–Z with source |
| | `GET /api/v1/materials?q=&family=&solvent=&in_stock=` | Material list / search (filters combine with AND) |
| | `POST /api/v1/materials`, `PATCH /api/v1/materials/{id}` | Add / edit (UNIFAC groups and ABC family validated) |
| Calculation | `POST /api/v1/calc/solve` | Preview a formulation (not saved) |
| Calculation | `POST /api/v1/calc/recommend` | Diagnose materials and suggest replacements/additions (not saved) |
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
| `density_g_ml` | g/mL at 25 °C (liquids; from supplier specific gravity × 0.99705) |
| `physical_state` | `liquid` or `solid` at 25 °C — solids are weighed, never given in ml |

`sources` holds a citation per field; `verified` is true only when Psat
and threshold come from a cited reference.

## Engine

- `app/engine/unifac.py` — original UNIFAC; R, Q and a_mn are read from the
  `thermo` package (Hansen et al. 1991), not typed by hand.
- `app/engine/odor.py` — OV_i = γ_i·x_i·Psat_i·M_i / (Thr_i·R·T)
  (Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435).
- `app/engine/solver.py` — balances ln(OV_i / w_i): each material's OV is
  steered to its role weight w (default top 2, heart 1, base 1; with all
  weights 1 it is the Flutter app's equal-OV solver). Bounds per material: a
  floor of min(0.01, 2 % of the concentrate) and a ceiling of 50 % of the
  concentrate, so one material whose OV cannot reach the target (usually a
  data problem) does not take over the formula.
- `app/engine/notes.py` — roles. A material's role comes from the request,
  else its `note_role`, else Psat (top > 1 Pa, heart > 0.01 Pa, else base,
  same thresholds as the Flutter app).
- `app/engine/drydown.py` — dry-down estimate: Raoult-law evaporation with
  UNIFAC γ plus absorption into the skin (Kasting & Saiyasombati 2001), reported at 0 / 15 min / 1 h / 4 h / 8 h. Calibrated so a film of
  pure ethanol (7870 Pa) dries in ~10 min; the order in which notes fade is
  the useful output, absolute times depend on that assumption.

### `POST /calc/solve` (engine 2.3.0)

Give either `total_solvent_fraction` (mole fraction) or `concentration_pct`
(fragrance materials as mass % of the product, e.g. EDP 15–20), and either
`batch_gram` or `volume_ml`. Optional: `roles` (`{material_id: top|heart|base}`),
`role_weights`, `dry_down` (default true).

The response gives per material: role, target weight, mole fraction, γ, OV,
grams and — for liquids with a density — ml. It also gives the actual
concentration, mixture density, a suggested solvent fraction when a solvent
out-smells the materials, the dry-down table, and `warnings` (in Indonesian,
for the consultant): solids to weigh, materials below their odour threshold,
materials near the 50 % ceiling, missing densities.

Since engine 2.1.0 the response also has `headspace_abc` (and each dry-down
step has its own): the share of each ABC family in the fragrance headspace,

    ABC[k] = Σ_i OV_i · C_i[k] / 100   →  normalised to 100 %

where `C_i` is the material's `abc_profile`. Solvents are left out.

### Phase 5 — ABC profiles

Each material has an `abc_profile` (letter → % of its odour, totals 100;
migration 0005, filled by the seed loader only where empty). The seeded
values are ASKREATIF's own first estimates from common odour descriptors,
rounded to 10 % and marked as such in `sources.abc_profile` — not
PerfumersWorld data; consultants should review them. `PATCH
/materials/{id}` with `abc_profile` normalises the shares to 100.
`GET /materials?family=C` now returns every material whose profile contains
C, largest share first (a material without a profile counts as 100 % of its
`abc_family`).

### Phase 4 — suggestions and data

| Endpoint | What it does |
|---|---|
| `POST /api/v1/suggest/families` | Brief → ranked ABC families, each with the reasons (matched words, history) and families to avoid ("tidak terlalu manis") |
| `GET /api/v1/suggest/materials?families=V&families=W` | Fragrance materials ranked by how often customers liked them (smoothed like rate) |
| `GET /api/v1/stats` | Dashboard numbers: sessions, orders by status, revenue, feedback, favourite materials and families, frequent brief words |
| `GET/POST /api/v1/brief-keywords`, `PATCH /api/v1/brief-keywords/{id}` | Keyword rules; weight 0 switches a rule off (rules are never deleted, so a reseed does not bring them back) |

Rules (`app/seed/brief_keywords.json`, table `brief_keywords`, migration 0004):
PerfumersWorld family descriptors and their Indonesian translations at
weight 1.0; customer mood words ("elegan", "segar", "malam") at about 0.6,
marked as ASKREATIF judgement in `source`. Multi-word keywords match first
("kayu manis" is Spice, not Vanilla), negation flips a word to "avoid",
and Indonesian reduplication/suffixes are handled (bunga-bunga, mawarnya).
Past sessions that share a word with the brief add the families their
customers liked, once a word has at least 2 sessions.

## Data sources

- PTD / odour value: Mata, Gomes & Rodrigues, *Flavour Fragr. J.* 20 (2005) 465;
  *Ind. Eng. Chem. Res.* 44 (2005) 4435; *AIChE J.* 52 (2006) 2938.
- UNIFAC parameters: Hansen et al. (1991), via Poling/Reid, *The Properties of
  Gases and Liquids*, and the `thermo` package.
- Density, CAS and physical state: supplier specifications (Parchem, The Good
  Scents Company / Perflavory, Tilley, Kao, Monument Chemical, TCI); the exact
  page is stored per material in `sources`. Ethanol and water: NBS Circular 19.
- Psat corrections (migration 0003): seven legacy values had been stored in
  mmHg (Hedione, Isoamyl Acetate, cis-3-Hexenyl Acetate, Fructone, Heptyl
  Acetate, DPG) or were far off (Oenanthic Ether); each now cites its source.
  Only rows still holding the legacy value are changed.
- Odour threshold corrections (migration 0006): six unsourced values (Benzyl,
  Isoamyl and Hexyl Acetate, Hedione, Cinnamaldehyde, Coumarin) replaced from
  Teixeira's thesis (Porto, 2011) and *Perfumery Radar 2.0*, same rule.
  Migration 0007: Romandolide, 0.4 ng/L air (Liu et al., EurJOC 2016, 976).
  Migration 0008: Cashmeran 0.89 ng/L (Felker et al., ACIE 2015, 1960) and
  Helvetolide 1.1 ng/L (Liu et al. 2016).
  Migration 0009: six more thresholds and four citations; rows whose value or
  source note was edited are skipped.
  Migration 0010: Patchouli Alcohol 0.93 ng/L (van Beek & Joulain 2018).
  Migration 0011: Menthol 0.022 ppm, an upper estimate (Abraham et al. 2012).
  Migration 0012: flags three legacy values that are water thresholds.
  Migration 0013: four thresholds (van Gemert 2011) and six vapour pressures
  (Almeida et al. 2021, PubChem, RIFM 2026); same rule.
  Migration 0014: Linalool threshold 1.26e-5 g/m³ (Teixeira et al. 2011).
- ABC odour families: PerfumersWorld, *The ABCs of Perfumery*,
  https://www.perfumersworld.com/material-by-abc.php (the letter system only;
  per-material profiles are ASKREATIF estimates, see Phase 5).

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

- Flutter consultant client on this API (dynamic N materials)
- b-caryophyllenol: identity (CAS) to confirm; no density/state yet

### `POST /calc/recommend`

Same body as `/calc/solve`, plus optional `target_families` (ABC letters from
the brief) and `max_candidates` (1–6, default 3). Nothing is saved.

- Each fragrance gets a status: `too_weak` (at its ceiling and still under
  target), `too_strong` (at its floor and still over), `off_brief` (none of the
  target families in its ABC profile) or `ok`.
- Up to 3 flagged materials (balance problems first, worst first) get
  candidates. Score = 0.55·profile cosine + 0.30·strength fit + 0.15·role
  match (+0.05 in stock). When no single material is ≥ 0.7 similar, a pair from
  two families is proposed.
- The top 2 swaps per flagged material are solved again; `check.improves` is
  true when the balance gets better.
- `additions`: target families under 5 % of the headspace, and empty heart/base
  roles. Takes a few seconds (several solves).
