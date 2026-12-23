"""Vapour pressures and odour thresholds from the 2026-12-23 reference check

Sources: van Gemert 2011 (thresholds in air), Almeida et al. 2021 (measured
vapour pressures), RIFM 2026 and PubChem. Two rows only get a new source note.
A row changes only while it still holds the old value and the old source note
(or no note), so a consultant's own edits are left alone.

Revision ID: 0013
Revises: 0012
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0013"
down_revision: Union[str, None] = "0012"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

# (name, column, old value, new value, old source, new source)
FIXES = [
    ('CIS-6-NONEAL', 'odor_threshold_g_m3', 2e-11, 1.4e-07,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     '0.00014 mg/m³ in air (detection) — Von Ranson & Belitz 1992, in van Gemert, Odour Thresholds (2nd ed., 2011), p. 139. Corrected 2026-12-23 from legacy 2e-11 (source not recorded).'),
    ('Dodecanal', 'odor_threshold_g_m3', 0.0005, 3.3e-05,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     '0.033 mg/m³ in air (detection) — Von Ranson & Belitz 1992, in van Gemert, Odour Thresholds (2nd ed., 2011), p. 59. Corrected 2026-12-23 from legacy 0.0005 (source not recorded).'),
    ('Oenanthic Ether', 'odor_threshold_g_m3', 0.002, 0.00024,
     'ASKREATIF legacy dataset — NOT an air threshold: equals the odour threshold in WATER, 2 µg/L, ethyl heptanoate (Yang et al., Compr. Rev. Food Sci. Food Saf. 2026, e70533, Table 1). Needs a value measured in air.',
     '0.24 mg/m³ in air (detection), ethyl heptanoate — Cometto-Muñiz et al. 2005, in van Gemert, Odour Thresholds (2nd ed., 2011), p. 70 (others there: 0.039–0.65). Corrected 2026-12-23 from 0.002, which was the threshold in water.'),
    ('a- ionone', 'odor_threshold_g_m3', 3e-05, 1.6e-06,
     'ASKREATIF legacy dataset — NOT an air threshold: equals the odour threshold in WATER, 0.03 nL/L, α-ionone (Yang et al., Compr. Rev. Food Sci. Food Saf. 2026, e70533, Table 1). Needs a value measured in air.',
     '0.0016 mg/m³ in air — Etzweiler et al. 1980, in van Gemert, Odour Thresholds (2nd ed., 2011), p. 175 (others there: 0.00001–0.04). Corrected 2026-12-23 from 3e-05, which was the threshold in water.'),
    ('Cis-3-Hexenyl Acetate', 'odor_threshold_g_m3', 1.5e-05, 1.5e-05,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     '0.015 mg/m³, inside the range 0.009–0.036 mg/m³ in air — Guth & Grosch 1991, in van Gemert, Odour Thresholds (2nd ed., 2011), p. 85. Legacy value kept.'),
    ('Heptyl Acetate', 'odor_threshold_g_m3', 0.00042, 0.00042,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     'ASKREATIF legacy dataset — NOT an air threshold: equals the odour threshold in WATER, 0.42 mg/kg (Takeoka et al. 1996, in van Gemert 2011). Air values there, 1.9–6.3 mg/m³, are old and probably too high. Needs a value measured in air.'),
    ('Linalool', 'psat_pa', 31.0, 21.3,
     'Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435, Table 1',
     'Almeida et al., Int. J. Cosmet. Sci. 2021, 43, 225–234 (doi:10.1111/ics.12686), Table 1. Corrected 2026-12-23 from 31 (Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435, Table 1).'),
    ('Citronellol', 'psat_pa', 8.6, 5.88,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     'Almeida et al., Int. J. Cosmet. Sci. 2021, 43, 225–234 (doi:10.1111/ics.12686), Table 1. Corrected 2026-12-23 from legacy 8.6 (source not recorded).'),
    ('Geraniol', 'psat_pa', 2.67, 4.0,
     'Mata, Gomes & Rodrigues, AIChE J 52 (2006) 2938, Table 5',
     'Almeida et al., Int. J. Cosmet. Sci. 2021, 43, 225–234 (doi:10.1111/ics.12686), Table 1. Corrected 2026-12-23 from 2.67 (Mata, Gomes & Rodrigues, AIChE J 52 (2006) 2938, Table 5).'),
    ('Eugenol', 'psat_pa', 1.3, 3.01,
     'Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435, Table 1',
     'Almeida et al., Int. J. Cosmet. Sci. 2021, 43, 225–234 (doi:10.1111/ics.12686), Table 1. Corrected 2026-12-23 from 1.3 (Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435, Table 1).'),
    ('Coumarin', 'psat_pa', 1.33, 0.13,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     '9.8e-4 mmHg at 25 °C (extrapolated) × 133.322 = 0.13 Pa — PubChem, coumarin (CID 323). Corrected 2026-12-23 from legacy 1.33 (source not recorded).'),
    ('Alpha Hexyl Cinnamaldehyde', 'psat_pa', 3.85, 0.0712,
     'ASKREATIF legacy dataset (source not recorded — verify)',
     '0.000534 mmHg = 0.0712 Pa at 25 °C (EPI Suite estimate) — RIFM safety assessment, Food Chem. Toxicol. 210 (2026) 115920 (doi:10.1016/j.fct.2025.115920). Corrected 2026-12-23 from legacy 3.85, which is the value of cinnamaldehyde.'),
]

materials = sa.table(
    "materials",
    sa.column("id", sa.Integer),
    sa.column("name", sa.String),
    sa.column("psat_pa", sa.Float),
    sa.column("odor_threshold_g_m3", sa.Float),
    sa.column("sources", sa.JSON),
)


def _apply(to_new: bool) -> None:
    conn = op.get_bind()
    for name, column, old, new, old_src, new_src in FIXES:
        frm, to, frm_src, to_src = (old, new, old_src, new_src) if to_new else (new, old, new_src, old_src)
        row = conn.execute(
            sa.select(materials.c.id, materials.c[column], materials.c.sources).where(materials.c.name == name)
        ).first()
        if row is None or not math.isclose(row[1], frm, rel_tol=1e-6):
            continue
        sources = dict(row.sources or {})
        if sources.get(column, frm_src) != frm_src:
            continue
        sources[column] = to_src
        conn.execute(materials.update().where(materials.c.id == row.id).values({column: to, "sources": sources}))


def upgrade() -> None:
    _apply(True)


def downgrade() -> None:
    _apply(False)
