"""Cashmeran and Helvetolide odour thresholds from the primary literature

Cashmeran 0.89 ng/L air (was 10), Helvetolide 1.1 ng/L (was 1.7). Same rule as
0006: only rows that still hold the exact legacy value are updated.

Revision ID: 0008
Revises: 0007
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0008"
down_revision: Union[str, None] = "0007"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

LEGACY = "ASKREATIF legacy dataset (source not recorded — verify)"

# (name, legacy value, corrected value in g/m³ of air, citation)
FIXES = [
    ('Cashmeran', 1e-05, 8.9e-07,
     '0.89 ng/L air = 8.9e-7 g/m³ — Felker, Pupo, Kraft & List, Angew. Chem. Int. Ed. 2015, 54, 1960–1964 (doi:10.1002/anie.201409591), compound 1. Corrected 2026-12-23 from legacy 1e-5 (source not recorded).'),
    ('Helvetolida', 1.7e-06, 1.1e-06,
     '1.1 ng/L air = 1.1e-6 g/m³ — Liu et al., Eur. J. Org. Chem. 2016, 976–982 (doi:10.1002/ejoc.201501338); same value in Kraft et al., Chem. Biodivers. 2014, 11, 1567 (doi:10.1002/cbdv.201400071). Corrected 2026-12-23 from legacy 1.7e-6 (source not recorded).'),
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
        if to_new:
            sources["odor_threshold_g_m3"] = cite
        else:
            sources["odor_threshold_g_m3"] = LEGACY
        conn.execute(
            materials.update().where(materials.c.id == row.id).values(odor_threshold_g_m3=to, sources=sources)
        )


def upgrade() -> None:
    _apply(True)


def downgrade() -> None:
    _apply(False)
