"""brief_keywords: words in a customer brief → ABC family (phase 4)

Revision ID: 0004
Revises: 0003
"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

revision: str = "0004"
down_revision: Union[str, None] = "0003"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    # Idempotent, like 0002: a create_all() database stamped at the 0001
    # baseline may already have the table.
    if "brief_keywords" in sa.inspect(op.get_bind()).get_table_names():
        return
    op.create_table(
        "brief_keywords",
        sa.Column("id", sa.Integer(), nullable=False),
        sa.Column("keyword", sa.String(length=60), nullable=False),
        sa.Column("family", sa.String(length=1), nullable=False),
        sa.Column("weight", sa.Float(), nullable=False, comment="1.0 descriptor, ~0.6 mood word, 0 = off"),
        sa.Column("source", sa.String(length=300), nullable=False),
        sa.Column("created_at", sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
        sa.Column("updated_at", sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
        sa.ForeignKeyConstraint(["family"], ["abc_families.code"]),
        sa.PrimaryKeyConstraint("id"),
        sa.UniqueConstraint("keyword", "family", name="uq_brief_keyword_family"),
    )
    op.create_index(op.f("ix_brief_keywords_keyword"), "brief_keywords", ["keyword"], unique=False)


def downgrade() -> None:
    op.drop_index(op.f("ix_brief_keywords_keyword"), table_name="brief_keywords")
    op.drop_table("brief_keywords")
