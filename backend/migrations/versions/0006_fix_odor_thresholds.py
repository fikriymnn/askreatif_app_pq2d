"""replace six unsourced odour thresholds with cited values in air

The legacy values were off by a factor of 5 up to 130 000. Only rows that
still hold the exact legacy value are updated, so a value a consultant already
corrected through the API is left alone. The citation is updated with it.

Revision ID: 0006
Revises: 0005
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0006"
down_revision: Union[str, None] = "0005"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

LEGACY = "ASKREATIF legacy dataset (source not recorded — verify)"

# (name, legacy value, corrected value in g/m³ of air, citation)
FIXES = [
    ('Benzyl Acetate', 0.00166, 0.000332,
     '0.332 mg/m³ in air — Teixeira, Barrault, Rodríguez, Carvalho & Rodrigues, "Perfumery Radar 2.0", Table 3; same value in Kadarohman et al., Chemica Isola 5(1) (2025), Table 1. Corrected 2026-12-23 from legacy 0.00166 (source not recorded).'),
    ('Isoamyl Acetate', 0.002, 0.000301,
     'log10 threshold in air = -0.522 (mg/m³), i.e. 0.301 mg/m³ — Teixeira, PhD thesis, University of Porto (2011), Table S1 (data: van Gemert 2003 compilation), https://repositorio-aberto.up.pt/bitstream/10216/175680/2/786644.pdf. Corrected 2026-12-23 from legacy 0.002 (source not recorded).'),
    ('Hexyl Acetate', 2e-09, 0.000262,
     'log10 threshold in air = -0.581 (mg/m³), i.e. 0.262 mg/m³ — Teixeira, PhD thesis, University of Porto (2011), Table S1 (data: van Gemert 2003 compilation), https://repositorio-aberto.up.pt/bitstream/10216/175680/2/786644.pdf. Corrected 2026-12-23 from legacy 2e-9 (source not recorded).'),
    ('Hedione', 0.015, 2.28e-06,
     'log10 threshold in air = -2.643 (mg/m³), i.e. 0.00228 mg/m³ — Teixeira, PhD thesis, University of Porto (2011), Table S1 (data: van Gemert 2003 compilation), https://repositorio-aberto.up.pt/bitstream/10216/175680/2/786644.pdf. Corrected 2026-12-23 from legacy 0.015 (source not recorded).'),
    ('Cinnamaldehyde', 0.05, 4.42e-06,
     'log10 threshold in air = -2.355 (mg/m³), i.e. 0.00442 mg/m³ — Teixeira, PhD thesis, University of Porto (2011), Table S1 (data: van Gemert 2003 compilation), https://repositorio-aberto.up.pt/bitstream/10216/175680/2/786644.pdf. Corrected 2026-12-23 from legacy 0.05 (source not recorded).'),
    ('Coumarin', 0.034, 3.13e-06,
     'log10 threshold in air = -2.504 (mg/m³), i.e. 0.00313 mg/m³ — Teixeira, PhD thesis, University of Porto (2011), Table S1 (data: van Gemert 2003 compilation), https://repositorio-aberto.up.pt/bitstream/10216/175680/2/786644.pdf. Corrected 2026-12-23 from legacy 0.034 (source not recorded).'),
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
