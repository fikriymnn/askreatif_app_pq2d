"""Patchouli alcohol odour threshold from the patchouli oil review

About 0.93 ng/L air (was 0.00127). Same rule as 0009: only rows that still
hold the exact legacy value and the legacy source note are updated.

Revision ID: 0010
Revises: 0009
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0010"
down_revision: Union[str, None] = "0009"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

LEGACY = "ASKREATIF legacy dataset (source not recorded — verify)"

# (name, legacy value, corrected value in g/m³ of air, citation)
FIXES = [
    ('Patchouli Alcohol', 1.27e-09, 9.3e-07,
     '~0.93 ng/L air = 9.3e-7 g/m³ — (−)-patchoulol (33), van Beek & Joulain, Flavour Fragr. J. 2018, 33, 6–51 (doi:10.1002/ffj.3418), citing their ref. 52. Corrected 2026-12-23 from legacy 1.27e-9 (source not recorded).'),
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
