"""initial schema

Revision ID: 0001
Revises: 
Create Date: 2026-12-11 11:45:44.099601
"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa


revision: str = '0001'
down_revision: Union[str, None] = None
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    
    op.create_table('abc_families',
    sa.Column('code', sa.String(length=1), nullable=False),
    sa.Column('name', sa.String(length=60), nullable=False),
    sa.Column('description', sa.String(length=200), nullable=False),
    sa.Column('source', sa.String(length=300), nullable=False),
    sa.PrimaryKeyConstraint('code')
    )
    op.create_table('customers',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('name', sa.String(length=120), nullable=False),
    sa.Column('phone', sa.String(length=30), nullable=True),
    sa.Column('email', sa.String(length=120), nullable=True),
    sa.Column('notes', sa.Text(), nullable=True),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.PrimaryKeyConstraint('id')
    )
    op.create_table('consultations',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('customer_id', sa.Integer(), nullable=False),
    sa.Column('brief', sa.Text(), nullable=False, comment="customer's own words, e.g. 'manis dan elegan'"),
    sa.Column('tags', sa.JSON(), nullable=False),
    sa.Column('suggested_families', sa.JSON(), nullable=False),
    sa.Column('consultant', sa.String(length=120), nullable=True),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.ForeignKeyConstraint(['customer_id'], ['customers.id'], ),
    sa.PrimaryKeyConstraint('id')
    )
    with op.batch_alter_table('consultations', schema=None) as batch_op:
        batch_op.create_index(batch_op.f('ix_consultations_customer_id'), ['customer_id'], unique=False)

    op.create_table('materials',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('name', sa.String(length=120), nullable=False),
    sa.Column('cas', sa.String(length=20), nullable=True),
    sa.Column('mw', sa.Float(), nullable=False, comment='g/mol'),
    sa.Column('psat_pa', sa.Float(), nullable=False, comment='Pa at 25 °C'),
    sa.Column('odor_threshold_g_m3', sa.Float(), nullable=False, comment='g/m³ in air'),
    sa.Column('density_g_ml', sa.Float(), nullable=True, comment='g/mL at 25 °C, for ml output'),
    sa.Column('unifac_groups', sa.JSON(), nullable=False),
    sa.Column('abc_family', sa.String(length=1), nullable=True),
    sa.Column('relative_impact', sa.Float(), nullable=True, comment='RI (PerfumersWorld)'),
    sa.Column('odor_life_hours', sa.Float(), nullable=True),
    sa.Column('note_role', sa.String(length=10), nullable=True, comment='top | heart | base'),
    sa.Column('is_solvent', sa.Boolean(), nullable=False),
    sa.Column('in_stock', sa.Boolean(), nullable=False),
    sa.Column('verified', sa.Boolean(), nullable=False),
    sa.Column('sources', sa.JSON(), nullable=False, comment='field → citation'),
    sa.Column('notes', sa.Text(), nullable=True),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.ForeignKeyConstraint(['abc_family'], ['abc_families.code'], ),
    sa.PrimaryKeyConstraint('id')
    )
    with op.batch_alter_table('materials', schema=None) as batch_op:
        batch_op.create_index(batch_op.f('ix_materials_name'), ['name'], unique=True)

    op.create_table('formulations',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('consultation_id', sa.Integer(), nullable=True),
    sa.Column('name', sa.String(length=120), nullable=False),
    sa.Column('total_solvent_fraction', sa.Float(), nullable=False),
    sa.Column('components', sa.JSON(), nullable=False, comment='[{material_id, name, role, mole_fraction, gamma, odor_value}]'),
    sa.Column('score', sa.Float(), nullable=True, comment='OV balance, lower is better'),
    sa.Column('engine_version', sa.String(length=20), nullable=False),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.ForeignKeyConstraint(['consultation_id'], ['consultations.id'], ),
    sa.PrimaryKeyConstraint('id')
    )
    with op.batch_alter_table('formulations', schema=None) as batch_op:
        batch_op.create_index(batch_op.f('ix_formulations_consultation_id'), ['consultation_id'], unique=False)

    op.create_table('material_ratings',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('consultation_id', sa.Integer(), nullable=False),
    sa.Column('material_id', sa.Integer(), nullable=False),
    sa.Column('liked', sa.Boolean(), nullable=False),
    sa.Column('score', sa.Integer(), nullable=True, comment='1–5'),
    sa.Column('note', sa.Text(), nullable=True),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.ForeignKeyConstraint(['consultation_id'], ['consultations.id'], ),
    sa.ForeignKeyConstraint(['material_id'], ['materials.id'], ),
    sa.PrimaryKeyConstraint('id')
    )
    with op.batch_alter_table('material_ratings', schema=None) as batch_op:
        batch_op.create_index(batch_op.f('ix_material_ratings_consultation_id'), ['consultation_id'], unique=False)

    op.create_table('orders',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('customer_id', sa.Integer(), nullable=False),
    sa.Column('formulation_id', sa.Integer(), nullable=False),
    sa.Column('volume_ml', sa.Float(), nullable=False),
    sa.Column('concentration_pct', sa.Float(), nullable=False, comment='fragrance oil % in final product'),
    sa.Column('price', sa.Float(), nullable=True),
    sa.Column('status', sa.Enum('pending', 'paid', 'macerating', 'ready', 'delivered', 'cancelled', name='orderstatus'), nullable=False),
    sa.Column('maceration_start', sa.Date(), nullable=True),
    sa.Column('ready_date', sa.Date(), nullable=True),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.ForeignKeyConstraint(['customer_id'], ['customers.id'], ),
    sa.ForeignKeyConstraint(['formulation_id'], ['formulations.id'], ),
    sa.PrimaryKeyConstraint('id')
    )
    with op.batch_alter_table('orders', schema=None) as batch_op:
        batch_op.create_index(batch_op.f('ix_orders_customer_id'), ['customer_id'], unique=False)

    op.create_table('feedback',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('order_id', sa.Integer(), nullable=False),
    sa.Column('rating', sa.Integer(), nullable=False, comment='1–5 overall'),
    sa.Column('longevity_rating', sa.Integer(), nullable=True),
    sa.Column('matches_brief', sa.Integer(), nullable=True, comment='1–5: does it smell like what they asked for'),
    sa.Column('would_reorder', sa.Boolean(), nullable=True),
    sa.Column('comments', sa.Text(), nullable=True),
    sa.Column('created_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.Column('updated_at', sa.DateTime(timezone=True), server_default=sa.func.now(), nullable=False),
    sa.ForeignKeyConstraint(['order_id'], ['orders.id'], ),
    sa.PrimaryKeyConstraint('id'),
    sa.UniqueConstraint('order_id')
    )
    


def downgrade() -> None:
    
    op.drop_table('feedback')
    with op.batch_alter_table('orders', schema=None) as batch_op:
        batch_op.drop_index(batch_op.f('ix_orders_customer_id'))

    op.drop_table('orders')
    with op.batch_alter_table('material_ratings', schema=None) as batch_op:
        batch_op.drop_index(batch_op.f('ix_material_ratings_consultation_id'))

    op.drop_table('material_ratings')
    with op.batch_alter_table('formulations', schema=None) as batch_op:
        batch_op.drop_index(batch_op.f('ix_formulations_consultation_id'))

    op.drop_table('formulations')
    with op.batch_alter_table('materials', schema=None) as batch_op:
        batch_op.drop_index(batch_op.f('ix_materials_name'))

    op.drop_table('materials')
    with op.batch_alter_table('consultations', schema=None) as batch_op:
        batch_op.drop_index(batch_op.f('ix_consultations_customer_id'))

    op.drop_table('consultations')
    op.drop_table('customers')
    op.drop_table('abc_families')
    sa.Enum(name='orderstatus').drop(op.get_bind(), checkfirst=True)
