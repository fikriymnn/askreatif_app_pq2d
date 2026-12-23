"""Menthol odour threshold from Abraham et al. 2012

0.022 ppm = 1.4e-4 g/m³ (was 0.0021), an upper estimate. Same rule as 0009:
only rows that still hold the exact legacy value and the legacy source note
are updated.

Revision ID: 0011
Revises: 0010
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0011"
down_revision: Union[str, None] = "0010"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

LEGACY = "ASKREATIF legacy dataset (source not recorded — verify)"

# (name, legacy value, corrected value in g/m³ of air, citation)
FIXES = [
    ('Menthol', 0.0021, 0.00014,
     "0.022 ppm = 1.4e-4 g/m³ (25 °C, 1 atm; log(1/ODT) = 1.660) — Cometto-Muñiz & Cain data in Abraham et al., Chem. Senses 2012 (doi:10.1093/chemse/bjr094), Table 3. Upper estimate: the authors find this series about 100 times higher than Nagata's on average. Corrected 2026-12-23 from legacy 0.0021 (source not recorded)."),
]

materials = sa.table(
    "materials",
    sa.column("id", sa.Integer),
    sa.column("name", sa.String),
    sa.column("odor_threshold_g_m3", sa.Float),
    sa.column("sources", sa.JSON),
)


def _apply(to_new: bool) -> None:
    conn = op.get_bind()
    for name, old, new, cite in FIXES:
        frm, to = (old, new) if to_new else (new, old)
        row = conn.execute(
            sa.select(materials.c.id, materials.c.odor_threshold_g_m3, materials.c.sources).where(materials.c.name == name)
        ).first()
        if row is None or not math.isclose(row.odor_threshold_g_m3, frm, rel_tol=1e-6):
            continue
        sources = dict(row.sources or {})
        # A source a consultant wrote themselves is left alone, and so is its value.
        if sources.get("odor_threshold_g_m3", LEGACY) != (LEGACY if to_new else cite):
            continue
        sources["odor_threshold_g_m3"] = cite if to_new else LEGACY
        conn.execute(
            materials.update().where(materials.c.id == row.id).values(odor_threshold_g_m3=to, sources=sources)
        )


def upgrade() -> None:
    _apply(True)


def downgrade() -> None:
    _apply(False)
