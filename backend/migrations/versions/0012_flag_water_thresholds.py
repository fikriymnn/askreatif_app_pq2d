"""Flag three legacy thresholds that are water thresholds, not air

Caryophyllene Oxide, Oenanthic Ether and a-ionone hold the odour threshold in
water. No reliable air value was found, so the numbers stay and the source
note says so. Same row rule as 0009.

Revision ID: 0012
Revises: 0011
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0012"
down_revision: Union[str, None] = "0011"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

LEGACY = "ASKREATIF legacy dataset (source not recorded — verify)"

# (name, value, same value, source note). Values stay; only the note changes.
FIXES = [
    ('Caryophyllene Oxide', 0.41, 0.41,
     'ASKREATIF legacy dataset — NOT an air threshold: equals the odour threshold in WATER, 410 µg/L (Yang et al., Compr. Rev. Food Sci. Food Saf. 2026, e70533, Table 1). Needs a value measured in air.'),
    ('Oenanthic Ether', 0.002, 0.002,
     'ASKREATIF legacy dataset — NOT an air threshold: equals the odour threshold in WATER, 2 µg/L, ethyl heptanoate (Yang et al., Compr. Rev. Food Sci. Food Saf. 2026, e70533, Table 1). Needs a value measured in air.'),
    ('a- ionone', 3e-05, 3e-05,
     'ASKREATIF legacy dataset — NOT an air threshold: equals the odour threshold in WATER, 0.03 nL/L, α-ionone (Yang et al., Compr. Rev. Food Sci. Food Saf. 2026, e70533, Table 1). Needs a value measured in air.'),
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
