"""material abc_profile: share of the odour per ABC family (phase 5)

Values are filled by the seed loader (only where still empty), so profiles a
consultant edited are never overwritten.

Revision ID: 0005
Revises: 0004
"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0005"
down_revision: Union[str, None] = "0004"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    # Idempotent, like 0002/0004.
    cols = {c["name"] for c in sa.inspect(op.get_bind()).get_columns("materials")}
    if "abc_profile" in cols:
        return
    with op.batch_alter_table("materials") as batch:
        batch.add_column(
            sa.Column("abc_profile", sa.JSON(), nullable=True, comment="ABC letter → share of the odour in %, totals 100")
        )


def downgrade() -> None:
    with op.batch_alter_table("materials") as batch:
        batch.drop_column("abc_profile")
