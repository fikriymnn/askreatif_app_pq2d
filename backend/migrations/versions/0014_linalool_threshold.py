"""Linalool odour threshold: 3.72e-4 -> 1.26e-5 g/m3 (Teixeira et al. 2011)

Linalool is the reference (100) of the calculator's Relative Impact, so this
rescales the RI of every material. The row changes only while it still holds
the old value and the old source note (or no note), so a consultant's own edit
is left alone.

Revision ID: 0014
Revises: 0013
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0014"
down_revision: Union[str, None] = "0013"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

# (name, column, old value, new value, old source, new source)
FIXES = [
    ('Linalool', 'odor_threshold_g_m3', 0.000372, 1.26e-05,
     'Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435, Table 1',
     '1.26e-5 g/m³ in air (detection) — Teixeira et al., Ind. Eng. Chem. Res. 2011, 50, 9390–9402 (doi:10.1021/ie200290r), Table 1, from van Gemert 2003. The 2011 edition lists 0.0004–6 mg/m³, mostly below 0.1. Corrected 2026-12-23 from 3.72e-4 (Mata, Gomes & Rodrigues, Ind. Eng. Chem. Res. 44 (2005) 4435, Table 1).'),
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
