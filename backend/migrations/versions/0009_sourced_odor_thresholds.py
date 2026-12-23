"""Odour thresholds with a traceable source, second batch

Six values change; Javanol, Galaxolide, Ambroxan and Evernyl already matched
a source and only get the citation. Only rows that still hold the exact legacy
value and the legacy source note are updated.

Revision ID: 0009
Revises: 0008
"""
import math
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0009"
down_revision: Union[str, None] = "0008"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

LEGACY = "ASKREATIF legacy dataset (source not recorded — verify)"

# (name, legacy value, value in g/m³ of air, citation). Equal values: only the source is added.
FIXES = [
    ('Sandalmysore Core', 0.051, 1e-07,
     '0.1 ng/L air = 1e-7 g/m³ — Gautschi, Bajgrowicz & Kraft, Chimia 2001, 55, 379–387 (doi:10.2533/chimia.2001.379), Fig. 3, compound 19. Corrected 2026-12-23 from legacy 0.051 (source not recorded).'),
    ('Citronellol', 0.018, 1e-05,
     '10 ng/L air = 1e-5 g/m³ — β-citronellol, Food Chem. 2017 (doi:10.1016/j.foodchem.2017.04.053), abstract. Corrected 2026-12-23 from legacy 0.018 (source not recorded).'),
    ('Nerol', 6e-07, 6e-05,
     '60 ng/L air = 6e-5 g/m³ — J. Agric. Food Chem. 2016 (doi:10.1021/acs.jafc.6b04534), abstract. Corrected 2026-12-23 from legacy 6e-7 (source not recorded).'),
    ('Macrolide', 0.001, 2.1e-06,
     '2.1 ng/L air = 2.1e-6 g/m³ — 15-pentadecanolide, Gautschi, Bajgrowicz & Kraft, Chimia 2001, 55, 379–387 (doi:10.2533/chimia.2001.379), Fig. 1, compound 3. Corrected 2026-12-23 from legacy 0.001 (source not recorded).'),
    ('Octyl Acetate', 0.00019, 0.000141,
     '20 ppb by volume = 1.41e-4 g/m³ (25 °C, 1 atm) — air-dilution olfactometry, Physiol. Behav. 2008 (doi:10.1016/j.physbeh.2008.09.021), abstract. Corrected 2026-12-23 from legacy 1.9e-4 (source not recorded).'),
    ('Lily Aldehyde', 0.00027, 2.7e-07,
     '0.27 ng/L air = 2.7e-7 g/m³ — ScenTree, Lilial (secondary source), https://www.scentree.co/en/Lilial%C2%AE.html. Corrected 2026-12-23 from legacy 2.7e-4 (source not recorded).'),
    ('Javanol', 2e-08, 2e-08,
     '0.02 ng/L air = 2e-8 g/m³ — Gautschi, Bajgrowicz & Kraft, Chimia 2001, 55, 379–387 (doi:10.2533/chimia.2001.379), Fig. 3, compound 22.'),
    ('Galaxolide', 9e-07, 9e-07,
     '0.9 ng/L air = 9e-7 g/m³ — Gautschi, Bajgrowicz & Kraft, Chimia 2001, 55, 379–387 (doi:10.2533/chimia.2001.379), Fig. 1, compound 5.'),
    ('Ambroxan', 2.9e-06, 2.9e-06,
     '2.90e-6 g/m³ (about 0.3 ppb) — Teixeira, PhD thesis, University of Porto (2011), Table 3.1, citing Leffingwell.'),
    ('Evernyl', 2.47e-07, 2.47e-07,
     '0.2473 ng/L air = 2.47e-7 g/m³ — ScenTree, Evernyl (secondary source), https://www.scentree.co/en/Evernyl%C2%AE.html.'),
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
