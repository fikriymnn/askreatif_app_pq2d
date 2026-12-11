"""fix Psat values that were stored in mmHg instead of Pa

Seven legacy materials had vapour pressures in mmHg (or otherwise far off).
Only rows that still hold the exact legacy value are updated, so a value a
consultant already corrected through the API is left alone. The citation in
`sources.psat_pa` is updated together with the value.

Revision ID: 0003
Revises: 0002
"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0003"
down_revision: Union[str, None] = "0002"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

# (name, legacy value, corrected value in Pa, citation)
FIXES = [
    ('Isoamyl Acetate', 5.33, 746.6,
     '5.6 mmHg at 25 °C × 133.322 = 746.6 Pa — https://www.parchem.com/chemical-supplier-distributor/isoamyl-acetate-003435 (Sigma-Aldrich W205508: 5 mmHg). Corrected 2026-12-11 from legacy 5.33 (legacy value close to the mmHg figure).'),
    ('Oenanthic Ether', 0.0427, 90.66,
     '0.68 mmHg at 25 °C × 133.322 = 90.66 Pa — Experimental value 0.680 mmHg (90.7 Pa) at 25 °C from the EPI Suite database as listed by The Good Scents Company, https://thegoodscentscompany.com/episys/ep1009172.html. Corrected 2026-12-11 from legacy 0.0427 (legacy value ~2000× too low; replaced by the experimental figure).'),
    ('Cis-3-Hexenyl Acetate', 2.14, 162.65,
     '1.22 mmHg at 25 °C × 133.322 = 162.65 Pa — https://www.parchem.com/chemical-supplier-distributor/-z-3-hexen-1-yl-acetate-003421. Corrected 2026-12-11 from legacy 2.14 (legacy value in the mmHg range).'),
    ('Frukton', 0.181, 29.2,
     '0.219 mmHg at 25 °C × 133.322 = 29.2 Pa — https://www.parchem.com/chemical-supplier-distributor/apple-ketal-009568 (estimate). Corrected 2026-12-11 from legacy 0.181 (legacy value in the mmHg range).'),
    ('Hedione', 0.00071, 0.0947,
     "0.00071 mmHg at 25 °C × 133.322 = 0.0947 Pa — https://www.parchem.com/chemical-supplier-distributor/methyl-dihydro-jasmonate-010482. Corrected 2026-12-11 from legacy 0.00071 (legacy value equals the supplier's mmHg figure)."),
    ('Heptyl Acetate', 0.1599, 67.99,
     '0.51 mmHg at 25 °C × 133.322 = 67.99 Pa — https://www.parchem.com/chemical-supplier-distributor/heptyl-acetate-003419. Corrected 2026-12-11 from legacy 0.1599 (legacy value in the mmHg range).'),
    ('DPG', 0.013, 4.25,
     '0.0319 mmHg at 25 °C × 133.322 = 4.25 Pa — The Good Scents Company SDS for dipropylene glycol, https://www.thegoodscentscompany.com/msds/md101418.html. Corrected 2026-12-11 from legacy 0.013 (legacy value in the mmHg range).'),
]

materials = sa.table(
    "materials",
    sa.column("id", sa.Integer),
    sa.column("name", sa.String),
    sa.column("psat_pa", sa.Float),
    sa.column("sources", sa.JSON),
)


def _apply(to_new: bool) -> None:
    conn = op.get_bind()
    for name, old, new, cite in FIXES:
        frm, to = (old, new) if to_new else (new, old)
        row = conn.execute(
            sa.select(materials.c.id, materials.c.psat_pa, materials.c.sources).where(materials.c.name == name)
        ).first()
        if row is None or abs(row.psat_pa - frm) > 1e-9 * max(1.0, abs(frm)):
            continue
        sources = dict(row.sources or {})
        if to_new:
            sources["psat_pa"] = cite
        else:
            sources.pop("psat_pa", None)
        conn.execute(
            materials.update().where(materials.c.id == row.id).values(psat_pa=to, sources=sources)
        )


def upgrade() -> None:
    _apply(True)


def downgrade() -> None:
    _apply(False)
