"""Tables of the ``core`` and ``derived`` schemas, managed by Alembic.

``core`` holds two parallel sets of tables, one per kind of entry (decided
2026-12-01, replacing the shared registry first proposed in
``docs/data-model.md``):

- **structure side** (PDB): ``structure_molecules``, ``structure_sequences``,
  ``structure_targets``, ``structure_entries``;
- **activity side** (ChEMBL): ``activity_molecules``, ``activity_sequences``,
  ``activity_targets``, ``activity_entries`` (+ ``activity_entry_details``),
  plus the assays and documents the activities come from.

A molecule is one standard InChI per side (deduplicated by InChIKey; the
``*_molecule_sources`` tables say which source molecules it came from), with
a CXSMILES and mixture annotation; its fragments are in ``*_molecule_parts``,
each isotope-free and neutralized with its own InChI, CXSMILES, and scaffold
(decision D11). A
target is one or more protein sequences, linked through
``*_target_sequences``. The tables are filled by ``bioactivity-linker build
structure|activity`` (``ingestion/sources/pdb/entries.py``,
``ingestion/sources/chembl_entries.py``), which rebuild a side completely, so
generated keys are only stable within one build.

Key names: every key is ``<table singular>_id`` (:func:`key_name`), and a
foreign key has the same name as the key it points to, so a column says which
table it belongs to and joins can use ``USING``. Source identifiers keep the
source's name (``chembl_activity_id``, ``comp_id``, ``pdb_id``).

Staging tables (``pdb_staging``, the ChEMBL databases) are not modelled here:
they are rebuilt by the loaders and are invisible to Alembic.
"""

from __future__ import annotations

from sqlalchemy import (
    BigInteger,
    Boolean,
    ForeignKey,
    Index,
    Integer,
    MetaData,
    Numeric,
    SmallInteger,
    String,
    Text,
    UniqueConstraint,
)
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column

from bioactivity_linker.db.engine import CORE_SCHEMA, DERIVED_SCHEMA

#: Deterministic constraint names, so migrations can refer to them.
NAMING_CONVENTION = {
    "ix": "ix_%(column_0_label)s",
    "uq": "uq_%(table_name)s_%(column_0_name)s",
    "ck": "ck_%(table_name)s_%(constraint_name)s",
    "fk": "fk_%(table_name)s_%(column_0_name)s_%(referred_table_name)s",
    "pk": "pk_%(table_name)s",
}

#: An InChIKey: 14 + 1 + 10 + 1 + 1 characters.
InchiKey = String(27)
#: Hex MD5 of a sequence or sequence set; unique keys on long text would exceed
#: PostgreSQL's B-tree entry limit.
Md5 = String(32)


class Base(DeclarativeBase):
    metadata = MetaData(naming_convention=NAMING_CONVENTION)


def key_name(table: str) -> str:
    """The key column of ``table``: its singular plus ``_id`` (``structure_entries`` →
    ``structure_entry_id``). Foreign keys carry the same name as the key they point to."""
    singular = table[:-3] + "y" if table.endswith("ies") else table[:-1]
    return f"{singular}_id"


def _key() -> Mapped[int]:
    return mapped_column(BigInteger, primary_key=True, autoincrement=False)


def _fk(table: str, *, nullable: bool = False, **kwargs: object) -> Mapped[int]:
    return mapped_column(
        BigInteger,
        ForeignKey(f"{CORE_SCHEMA}.{table}.{key_name(table)}"),
        nullable=nullable,
        index=kwargs.pop("index", True),
        **kwargs,
    )


SCHEMA = {"schema": CORE_SCHEMA}


class MoleculeRepresentationColumns:
    """Columns shared by both molecule tables (decision D11)."""

    #: Canonical CXSMILES with enhanced stereo of the whole standardized molecule.
    smiles: Mapped[str | None] = mapped_column(Text)
    #: More than one disconnected fragment (salt, hydrate, mixture).
    is_mixture: Mapped[bool | None] = mapped_column(Boolean)
    #: Disconnected fragments, counting repeated ones.
    n_fragments: Mapped[int | None] = mapped_column(Integer)
    #: Distinct fragments (rows in the parts table).
    n_parts: Mapped[int | None] = mapped_column(Integer)
    #: Distinct fragments containing carbon.
    n_organic_parts: Mapped[int | None] = mapped_column(Integer)
    #: Parts used for linking (``is_linkable``); molecules without any are not stored.
    n_linkable_parts: Mapped[int | None] = mapped_column(Integer)


class MoleculePartColumns:
    """Columns shared by both parts tables (decision D11).

    A part is one distinct fragment of a molecule with isotope labels removed
    and charges neutralized; organic parts are the ones used for linking.
    """

    #: 1-based; organic parts first, larger first.
    part_index: Mapped[int] = mapped_column(Integer)
    inchi: Mapped[str | None] = mapped_column(Text)
    inchikey: Mapped[str | None] = mapped_column(InchiKey, index=True)
    #: Canonical CXSMILES with enhanced stereo.
    smiles: Mapped[str | None] = mapped_column(Text)
    #: Canonical Bemis–Murcko scaffold SMILES without stereo; NULL without rings.
    scaffold_smiles: Mapped[str | None] = mapped_column(Text)
    is_organic: Mapped[bool] = mapped_column(Boolean)
    #: How often the fragment occurs in the molecule (2 for a dihydrochloride's HCl).
    n_copies: Mapped[int] = mapped_column(Integer)
    n_heavy_atoms: Mapped[int] = mapped_column(Integer)
    #: Why an InChI could not be generated, if it could not.
    error: Mapped[str | None] = mapped_column(Text)
    #: On ChEMBL's salt/solvent list while the molecule has another organic part (D12).
    is_counterion: Mapped[bool] = mapped_column(Boolean, server_default="false")
    #: Same structure as a CCD code with status ``exclude`` on the unwanted list (D12).
    is_unwanted: Mapped[bool] = mapped_column(Boolean, server_default="false")
    #: Used for linking: organic (or the molecule has no organic part), has an InChI,
    #: and is neither a counter-ion nor an unwanted ligand.
    is_linkable: Mapped[bool] = mapped_column(Boolean, server_default="false")
    #: The counter-ion name or the unwanted CCD code it matched.
    excluded_as: Mapped[str | None] = mapped_column(Text)
    #: Canonical SMILES of the canonical tautomer without any stereo (D13).
    smiles_without_stereo: Mapped[str | None] = mapped_column(Text)
    #: Rows in the stereoisomer table; NULL if not enumerated.
    n_stereoisomers: Mapped[int | None] = mapped_column(Integer)
    #: More than 1,024 possible stereoisomers, so none were enumerated (D13).
    stereo_capped: Mapped[bool] = mapped_column(Boolean, server_default="false")


def _hash_index(table: str, column: str) -> Index:
    """Hash, not B-tree: SMILES of large molecules can exceed the B-tree entry
    limit, and equality joins are all that molecule linking needs."""
    return Index(f"ix_{table}_{column}", column, postgresql_using="hash")


def _part_table_args(table: str, molecules: str) -> tuple:
    return (
        UniqueConstraint(key_name(molecules), "part_index"),
        _hash_index(table, "scaffold_smiles"),
        _hash_index(table, "smiles"),
        _hash_index(table, "smiles_without_stereo"),
        SCHEMA,
    )


# --- Build provenance --------------------------------------------------------


class BuildInfo(Base):
    """Which source releases and tool versions the current tables of a side came from."""

    __tablename__ = "build_info"
    __table_args__ = SCHEMA

    side: Mapped[str] = mapped_column(Text, primary_key=True)  # structure | activity
    key: Mapped[str] = mapped_column(Text, primary_key=True)
    value: Mapped[str | None] = mapped_column(Text)


# --- Structure side (PDB) ----------------------------------------------------


class StructureMolecule(MoleculeRepresentationColumns, Base):
    """A standardized ligand: one row per distinct InChIKey."""

    __tablename__ = "structure_molecules"
    __table_args__ = (_hash_index("structure_molecules", "smiles"), SCHEMA)

    structure_molecule_id: Mapped[int] = _key()
    inchi: Mapped[str] = mapped_column(Text)
    inchikey: Mapped[str] = mapped_column(InchiKey, unique=True)


class StructureMoleculePart(MoleculePartColumns, Base):
    __tablename__ = "structure_molecule_parts"
    __table_args__ = _part_table_args("structure_molecule_parts", "structure_molecules")

    structure_molecule_part_id: Mapped[int] = _key()
    structure_molecule_id: Mapped[int] = _fk("structure_molecules")


class StructureMoleculePartStereoisomer(Base):
    """Every stereoisomer a structure part's stereo description allows (D13)."""

    __tablename__ = "structure_molecule_part_stereoisomers"
    __table_args__ = (_hash_index("structure_molecule_part_stereoisomers", "stereo_smiles"), SCHEMA)

    structure_molecule_part_id: Mapped[int] = _fk(
        "structure_molecule_parts", primary_key=True, index=False
    )
    stereoisomer_index: Mapped[int] = mapped_column(Integer, primary_key=True)
    #: Canonical isomeric SMILES of the canonical tautomer, without stereo groups.
    stereo_smiles: Mapped[str] = mapped_column(Text)


class StructureMoleculeSource(Base):
    """CCD component → molecule; several components can share one molecule."""

    __tablename__ = "structure_molecule_sources"
    __table_args__ = SCHEMA

    comp_id: Mapped[str] = mapped_column(String(5), primary_key=True)
    structure_molecule_id: Mapped[int] = _fk("structure_molecules")


class StructureSequence(Base):
    """A unique protein sequence (SEQRES) from the PDB."""

    __tablename__ = "structure_sequences"
    __table_args__ = SCHEMA

    structure_sequence_id: Mapped[int] = _key()
    sequence: Mapped[str] = mapped_column(Text)
    length: Mapped[int] = mapped_column(Integer)
    sequence_md5: Mapped[str] = mapped_column(Md5, unique=True)


class StructureTarget(Base):
    """All protein chains of a PDB entry (decision D1), as a set of distinct sequences.

    Entries with the same set of chain sequences share one target.
    """

    __tablename__ = "structure_targets"
    __table_args__ = SCHEMA

    structure_target_id: Mapped[int] = _key()
    #: MD5 of the sorted, comma-joined MD5s of the target's sequences.
    sequence_set_md5: Mapped[str] = mapped_column(Md5, unique=True)
    n_sequences: Mapped[int] = mapped_column(Integer)


class StructureTargetSequence(Base):
    __tablename__ = "structure_target_sequences"
    __table_args__ = SCHEMA

    structure_target_id: Mapped[int] = _fk("structure_targets", primary_key=True, index=False)
    structure_sequence_id: Mapped[int] = _fk("structure_sequences", primary_key=True)


class StructureEntry(Base):
    """A molecule bound in a PDB entry, with the entry's target (one row per ligand molecule)."""

    __tablename__ = "structure_entries"
    __table_args__ = (UniqueConstraint("pdb_id", "structure_molecule_id"), SCHEMA)

    structure_entry_id: Mapped[int] = _key()
    pdb_id: Mapped[str] = mapped_column(String(12), index=True)
    structure_molecule_id: Mapped[int] = _fk("structure_molecules")
    structure_target_id: Mapped[int] = _fk("structure_targets")
    #: Copies of the ligand in the entry (ligand instances).
    n_instances: Mapped[int] = mapped_column(Integer)
    #: True if any instance is flagged as RCSB "ligand of interest"; NULL if none is flagged.
    is_subject_of_investigation: Mapped[bool | None] = mapped_column(Boolean)
    #: True if any instance is covalently bound to a polymer chain.
    is_covalent: Mapped[bool] = mapped_column(Boolean)


# --- Activity side (ChEMBL) --------------------------------------------------


class ActivityMolecule(MoleculeRepresentationColumns, Base):
    """A standardized ChEMBL compound: one row per distinct InChIKey."""

    __tablename__ = "activity_molecules"
    __table_args__ = (_hash_index("activity_molecules", "smiles"), SCHEMA)

    activity_molecule_id: Mapped[int] = _key()
    inchi: Mapped[str] = mapped_column(Text)
    inchikey: Mapped[str] = mapped_column(InchiKey, unique=True)


class ActivityMoleculePart(MoleculePartColumns, Base):
    __tablename__ = "activity_molecule_parts"
    __table_args__ = _part_table_args("activity_molecule_parts", "activity_molecules")

    activity_molecule_part_id: Mapped[int] = _key()
    activity_molecule_id: Mapped[int] = _fk("activity_molecules")


class ActivityMoleculePartStereoisomer(Base):
    """Every stereoisomer an activity part's stereo description allows (D13)."""

    __tablename__ = "activity_molecule_part_stereoisomers"
    __table_args__ = (_hash_index("activity_molecule_part_stereoisomers", "stereo_smiles"), SCHEMA)

    activity_molecule_part_id: Mapped[int] = _fk(
        "activity_molecule_parts", primary_key=True, index=False
    )
    stereoisomer_index: Mapped[int] = mapped_column(Integer, primary_key=True)
    #: Canonical isomeric SMILES of the canonical tautomer, without stereo groups.
    stereo_smiles: Mapped[str] = mapped_column(Text)


class ActivityMoleculeSource(Base):
    """ChEMBL compound (molregno) → molecule; several compounds can share one molecule."""

    __tablename__ = "activity_molecule_sources"
    __table_args__ = SCHEMA

    #: ChEMBL's ID, not generated here (no sequence).
    chembl_molregno: Mapped[int] = mapped_column(BigInteger, primary_key=True, autoincrement=False)
    chembl_id: Mapped[str | None] = mapped_column(Text)
    activity_molecule_id: Mapped[int] = _fk("activity_molecules")


class ActivitySequence(Base):
    """A unique protein sequence from ChEMBL (target component or variant)."""

    __tablename__ = "activity_sequences"
    __table_args__ = SCHEMA

    activity_sequence_id: Mapped[int] = _key()
    sequence: Mapped[str] = mapped_column(Text)
    length: Mapped[int] = mapped_column(Integer)
    sequence_md5: Mapped[str] = mapped_column(Md5, unique=True)


class ActivityTarget(Base):
    """A ChEMBL target, or a target with a variant (one target per variant sequence)."""

    __tablename__ = "activity_targets"
    __table_args__ = (
        UniqueConstraint("chembl_tid", "chembl_variant_id", postgresql_nulls_not_distinct=True),
        SCHEMA,
    )

    activity_target_id: Mapped[int] = _key()
    chembl_tid: Mapped[int] = mapped_column(BigInteger)
    chembl_id: Mapped[str | None] = mapped_column(Text)
    #: NULL for the target as defined in ChEMBL; set for a variant target.
    chembl_variant_id: Mapped[int | None] = mapped_column(BigInteger)
    mutation: Mapped[str | None] = mapped_column(Text)
    pref_name: Mapped[str | None] = mapped_column(Text)
    target_type: Mapped[str | None] = mapped_column(Text)
    organism: Mapped[str | None] = mapped_column(Text)
    tax_id: Mapped[int | None] = mapped_column(BigInteger)
    n_sequences: Mapped[int] = mapped_column(Integer)


class ActivityTargetSequence(Base):
    __tablename__ = "activity_target_sequences"
    __table_args__ = SCHEMA

    activity_target_id: Mapped[int] = _fk("activity_targets", primary_key=True, index=False)
    activity_sequence_id: Mapped[int] = _fk("activity_sequences", primary_key=True)
    #: The ChEMBL target component the sequence belongs to (NULL for an added variant).
    chembl_component_id: Mapped[int | None] = mapped_column(BigInteger)
    accession: Mapped[str | None] = mapped_column(Text)
    #: True if this is the variant sequence, which replaced or joined the components.
    is_variant: Mapped[bool] = mapped_column(Boolean)


class ActivityDocument(Base):
    """A ChEMBL document (publication, patent, or deposited dataset)."""

    __tablename__ = "activity_documents"
    __table_args__ = SCHEMA

    activity_document_id: Mapped[int] = _key()
    chembl_doc_id: Mapped[int] = mapped_column(BigInteger, unique=True)
    chembl_id: Mapped[str | None] = mapped_column(Text)
    doc_type: Mapped[str | None] = mapped_column(Text)
    journal: Mapped[str | None] = mapped_column(Text)
    year: Mapped[int | None] = mapped_column(Integer)
    volume: Mapped[str | None] = mapped_column(Text)
    issue: Mapped[str | None] = mapped_column(Text)
    first_page: Mapped[str | None] = mapped_column(Text)
    last_page: Mapped[str | None] = mapped_column(Text)
    title: Mapped[str | None] = mapped_column(Text)
    authors: Mapped[str | None] = mapped_column(Text)
    abstract: Mapped[str | None] = mapped_column(Text)
    doi: Mapped[str | None] = mapped_column(Text, index=True)
    pubmed_id: Mapped[int | None] = mapped_column(BigInteger)
    patent_id: Mapped[str | None] = mapped_column(Text)
    src_id: Mapped[int | None] = mapped_column(Integer)
    src_short_name: Mapped[str | None] = mapped_column(Text)


class ActivityAssay(Base):
    """A ChEMBL assay with its description, classification, and lookup texts."""

    __tablename__ = "activity_assays"
    __table_args__ = SCHEMA

    activity_assay_id: Mapped[int] = _key()
    chembl_assay_id: Mapped[int] = mapped_column(BigInteger, unique=True)
    chembl_id: Mapped[str | None] = mapped_column(Text)
    activity_document_id: Mapped[int | None] = _fk("activity_documents", nullable=True)
    activity_target_id: Mapped[int] = _fk("activity_targets")
    description: Mapped[str | None] = mapped_column(Text)
    assay_type: Mapped[str | None] = mapped_column(Text)
    assay_type_description: Mapped[str | None] = mapped_column(Text)
    assay_test_type: Mapped[str | None] = mapped_column(Text)
    assay_category: Mapped[str | None] = mapped_column(Text)
    assay_organism: Mapped[str | None] = mapped_column(Text)
    assay_tax_id: Mapped[int | None] = mapped_column(BigInteger)
    assay_strain: Mapped[str | None] = mapped_column(Text)
    assay_tissue: Mapped[str | None] = mapped_column(Text)
    assay_cell_type: Mapped[str | None] = mapped_column(Text)
    assay_subcellular_fraction: Mapped[str | None] = mapped_column(Text)
    bao_format: Mapped[str | None] = mapped_column(Text)
    bao_format_label: Mapped[str | None] = mapped_column(Text)
    confidence_score: Mapped[int | None] = mapped_column(SmallInteger)
    confidence_description: Mapped[str | None] = mapped_column(Text)
    relationship_type: Mapped[str | None] = mapped_column(Text)
    relationship_description: Mapped[str | None] = mapped_column(Text)
    chembl_tid: Mapped[int | None] = mapped_column(BigInteger)
    chembl_variant_id: Mapped[int | None] = mapped_column(BigInteger)
    chembl_cell_id: Mapped[int | None] = mapped_column(BigInteger)
    chembl_tissue_id: Mapped[int | None] = mapped_column(BigInteger)
    src_id: Mapped[int | None] = mapped_column(Integer)
    src_short_name: Mapped[str | None] = mapped_column(Text)
    src_assay_id: Mapped[str | None] = mapped_column(Text)
    assay_group: Mapped[str | None] = mapped_column(Text)
    aidx: Mapped[str | None] = mapped_column(Text)


class ActivityEntry(Base):
    """One ChEMBL activity: molecule + target + measurement (the ChEMBL activity ID).

    Deliberately narrow, for linking; everything else about the activity is in
    :class:`ActivityEntryDetail` (1:1, ``activity_entry_details.activity_entry_id``).
    """

    __tablename__ = "activity_entries"
    __table_args__ = SCHEMA

    activity_entry_id: Mapped[int] = _key()
    chembl_activity_id: Mapped[int] = mapped_column(BigInteger, unique=True)
    activity_molecule_id: Mapped[int] = _fk("activity_molecules")
    activity_target_id: Mapped[int] = _fk("activity_targets")


class ActivityEntryDetail(Base):
    """Everything else about an activity entry: assay, document, measurement, curation."""

    __tablename__ = "activity_entry_details"
    __table_args__ = SCHEMA

    activity_entry_id: Mapped[int] = _fk("activity_entries", primary_key=True, index=False)
    activity_assay_id: Mapped[int] = _fk("activity_assays")
    activity_document_id: Mapped[int | None] = _fk("activity_documents", nullable=True)
    chembl_molregno: Mapped[int] = mapped_column(BigInteger)
    chembl_record_id: Mapped[int | None] = mapped_column(BigInteger)
    # Measurement as published.
    type: Mapped[str | None] = mapped_column(Text)
    relation: Mapped[str | None] = mapped_column(Text)
    value: Mapped[float | None] = mapped_column(Numeric)
    upper_value: Mapped[float | None] = mapped_column(Numeric)
    units: Mapped[str | None] = mapped_column(Text)
    text_value: Mapped[str | None] = mapped_column(Text)
    # Measurement as standardized by ChEMBL.
    standard_type: Mapped[str | None] = mapped_column(Text, index=True)
    standard_relation: Mapped[str | None] = mapped_column(Text)
    standard_value: Mapped[float | None] = mapped_column(Numeric)
    standard_upper_value: Mapped[float | None] = mapped_column(Numeric)
    standard_units: Mapped[str | None] = mapped_column(Text)
    standard_text_value: Mapped[str | None] = mapped_column(Text)
    standard_flag: Mapped[int | None] = mapped_column(SmallInteger)
    pchembl_value: Mapped[float | None] = mapped_column(Numeric)
    uo_units: Mapped[str | None] = mapped_column(Text)
    qudt_units: Mapped[str | None] = mapped_column(Text)
    bao_endpoint: Mapped[str | None] = mapped_column(Text)
    # Curation and context.
    activity_comment: Mapped[str | None] = mapped_column(Text)
    data_validity_comment: Mapped[str | None] = mapped_column(Text)
    data_validity_description: Mapped[str | None] = mapped_column(Text)
    potential_duplicate: Mapped[int | None] = mapped_column(SmallInteger)
    action_type: Mapped[str | None] = mapped_column(Text)
    modality: Mapped[str | None] = mapped_column(Text)
    toid: Mapped[int | None] = mapped_column(Integer)
    src_id: Mapped[int | None] = mapped_column(Integer)


# --- Derived: molecule links (decision D2, D13) --------------------------------

DERIVED = {"schema": DERIVED_SCHEMA}


def _core_fk(table: str, *, nullable: bool = False, **kwargs: object) -> Mapped[int]:
    return mapped_column(
        BigInteger,
        ForeignKey(f"{CORE_SCHEMA}.{table}.{key_name(table)}"),
        nullable=nullable,
        **kwargs,
    )


class MoleculeLinkType(Base):
    """The molecule link types, most specific first (``molecule_link_type_id`` is the rank)."""

    __tablename__ = "molecule_link_types"
    __table_args__ = DERIVED

    molecule_link_type_id: Mapped[int] = mapped_column(
        SmallInteger, primary_key=True, autoincrement=False
    )
    name: Mapped[str] = mapped_column(Text, unique=True)
    description: Mapped[str] = mapped_column(Text)


class MoleculeLink(Base):
    """A structure molecule and an activity molecule, with their most specific link type.

    Rebuilt by ``bioactivity-linker link molecules``; a build of either side
    empties it (its keys change), so link again after building.
    """

    __tablename__ = "molecule_links"
    __table_args__ = DERIVED

    structure_molecule_id: Mapped[int] = _core_fk("structure_molecules", primary_key=True)
    activity_molecule_id: Mapped[int] = _core_fk("activity_molecules", primary_key=True, index=True)
    molecule_link_type_id: Mapped[int] = mapped_column(
        SmallInteger,
        ForeignKey(f"{DERIVED_SCHEMA}.molecule_link_types.molecule_link_type_id"),
        index=True,
    )
    #: The linkable parts that matched (NULL for ``identical``, which compares whole molecules).
    structure_molecule_part_id: Mapped[int | None] = _core_fk(
        "structure_molecule_parts", nullable=True
    )
    activity_molecule_part_id: Mapped[int | None] = _core_fk(
        "activity_molecule_parts", nullable=True
    )
    #: For ``set_subset``: ``structure_in_activity``, ``activity_in_structure``, or ``equal``.
    subset_direction: Mapped[str | None] = mapped_column(Text)
    #: The compared molecules (``identical``) or parts have the same standard InChI.
    same_inchi: Mapped[bool] = mapped_column(Boolean)
