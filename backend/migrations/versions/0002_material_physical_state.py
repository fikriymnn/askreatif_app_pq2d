"""material physical_state (liquid | solid) for ml vs gram output

Revision ID: 0002
Revises: 0001
"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0002"
down_revision: Union[str, None] = "0001"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    # Idempotent: a database created by create_all() and stamped at the 0001
    # baseline (see app/migrate.py) may already have the column.
    cols = {c["name"] for c in sa.inspect(op.get_bind()).get_columns("materials")}
    if "physical_state" in cols:
        return
    with op.batch_alter_table("materials") as batch:
        batch.add_column(
            sa.Column("physical_state", sa.String(length=10), nullable=True, comment="liquid | solid at 25 °C")
        )


def downgrade() -> None:
    with op.batch_alter_table("materials") as batch:
        batch.drop_column("physical_state")
