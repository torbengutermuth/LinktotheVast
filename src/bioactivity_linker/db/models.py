"""Declarative base for the ``core`` and ``derived`` schemas, managed by Alembic.

Tables follow ``docs/data-model.md`` and are added here as the schema is
implemented. Each model sets its schema explicitly, for example::

    class Molecule(Base):
        __tablename__ = "molecules"
        __table_args__ = {"schema": CORE_SCHEMA}

Staging tables (``pdb_staging``, the ChEMBL databases) are not modelled here:
they are rebuilt by the loaders and are invisible to Alembic.
"""

from sqlalchemy import MetaData
from sqlalchemy.orm import DeclarativeBase

#: Deterministic constraint names, so migrations can refer to them.
NAMING_CONVENTION = {
    "ix": "ix_%(column_0_label)s",
    "uq": "uq_%(table_name)s_%(column_0_name)s",
    "ck": "ck_%(table_name)s_%(constraint_name)s",
    "fk": "fk_%(table_name)s_%(column_0_name)s_%(referred_table_name)s",
    "pk": "pk_%(table_name)s",
}


class Base(DeclarativeBase):
    metadata = MetaData(naming_convention=NAMING_CONVENTION)
