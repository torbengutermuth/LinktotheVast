"""Tables of the ``core`` and ``derived`` schemas, managed by Alembic.

``core`` holds two parallel sets of tables, one per kind of entry (decided
2026-12-01, replacing the shared registry first proposed in
``docs/data-model.md``):

- **structure side** (PDB): ``structure_molecules``, ``structure_sequences``,
  ``structure_targets``, ``structure_entries``;
- **activity side** (ChEMBL and, since D17, PDBbind): ``activity_molecules``,
  ``activity_sequences``, ``activity_targets``, ``activity_entries``
  (+ ``activity_entry_details``), plus the assays and documents the ChEMBL
  activities come from. Rows that come from a source have a ``source`` column.

A molecule is one standard InChI per side (deduplicated by InChIKey; the
``*_molecule_sources`` tables say which source molecules it came from), with
a CXSMILES and mixture annotation; its fragments are in ``*_molecule_parts``,
each isotope-free and neutralized with its own InChI, CXSMILES, and scaffold
(decision D11). A
target is one or more protein sequences, linked through
``*_target_sequences``. The tables are filled by ``linktothevast build
structure|activity`` (``ingestion/sources/pdb/entries.py``,
``ingestion/sources/chembl_entries.py``), which rebuild a side completely, so
generated keys are only stable within one build.

Key names: every key is ``<table singular>_id`` (:func:`key_name`), and a
foreign key has the same name as the key it points to, so a column says which
table it belongs to and joins can use ``USING``. Source identifiers keep the
source's name (``chembl_activity_id``, ``comp_id``, ``pdb_id``).

Schema ``ids`` (D20) holds the stable public IDs (``VASTMOL``, ``VASTTAR``,
``VASTACT``): rows are only added, never truncated by a build, and ``core`` rows
point to them (``public_molecule_id``, ``public_target_id``, ``public_activity_id``).

Staging tables (``pdb_staging``, the ChEMBL databases) are not modelled here:
they are rebuilt by the loaders and are invisible to Alembic.
"""

from __future__ import annotations

from datetime import datetime

from sqlalchemy import (
    BigInteger,
    Boolean,
    CheckConstraint,
    DateTime,
    Float,
    ForeignKey,
    Identity,
    Index,
    Integer,
    MetaData,
    Numeric,
    SmallInteger,
    String,
    Text,
    UniqueConstraint,
    func,
    text,
)
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column

from linktothevast.db.engine import CORE_SCHEMA, DERIVED_SCHEMA, IDS_SCHEMA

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
IDS = {"schema": IDS_SCHEMA}


def _public_fk(table: str) -> Mapped[int | None]:
    """A ``core`` row's public ID (D20), filled by the build after the rows exist."""
    return mapped_column(
        BigInteger, ForeignKey(f"{IDS_SCHEMA}.{table}.{key_name(table)}"), index=True
    )


#: Where an activity-side row comes from (D17, D18); the default keeps ChEMBL's SQL unchanged.
ACTIVITY_SOURCES = ("chembl", "pdbbind", "bindingdb")


def _source() -> Mapped[str]:
    return mapped_column(Text, server_default=ACTIVITY_SOURCES[0])


class MoleculeRepresentationColumns:
    """Columns shared by both molecule tables (decision D11)."""

    #: Canonical CXSMILES with enhanced stereo of the whole standardized molecule.
    smiles: Mapped[str | None] = mapped_column(Text)
    #: RDKit registration hash of the whole molecule (D19): its identity, unique per
    #: side (per source on the activity side); ``identical`` links join on it.
    registration_hash: Mapped[str | None] = mapped_column(Text)
    #: The canonical tautomer lost defined stereo, so the hash is of the drawn form (D19).
    registered_drawn_form: Mapped[bool | None] = mapped_column(Boolean)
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
    #: RDKit registration hash of the part (D19); ``processed_identical`` links join on it.
    registration_hash: Mapped[str | None] = mapped_column(Text, index=True)
    #: The canonical tautomer's tautomer hash layer (v2): stereo of tautomeric atoms
    #: and bonds removed; sets ``molecule_links.tautomeric_stereo_only``.
    tautomer_hash: Mapped[str | None] = mapped_column(Text)
    #: The canonical tautomer lost defined stereo, so the hash is of the drawn form
    #: (D19); ``smiles_without_stereo`` and the stereoisomers stay the tautomer's.
    registered_drawn_form: Mapped[bool | None] = mapped_column(Boolean)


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
    """A registered ligand: one row per distinct registration hash (D19; per InChIKey
    before 2026-12-09)."""

    __tablename__ = "structure_molecules"
    __table_args__ = (
        _hash_index("structure_molecules", "smiles"),
        UniqueConstraint("registration_hash"),
        SCHEMA,
    )

    structure_molecule_id: Mapped[int] = _key()
    public_molecule_id: Mapped[int | None] = _public_fk("public_molecules")
    inchi: Mapped[str] = mapped_column(Text)
    inchikey: Mapped[str] = mapped_column(InchiKey, index=True)


class StructureMoleculePart(MoleculePartColumns, Base):
    __tablename__ = "structure_molecule_parts"
    __table_args__ = _part_table_args("structure_molecule_parts", "structure_molecules")

    structure_molecule_part_id: Mapped[int] = _key()
    public_molecule_id: Mapped[int | None] = _public_fk("public_molecules")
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


class StructureChain(Base):
    """A polymer chain of a PDB entry, with the sequence it carries.

    The bridge from ligand contacts to sequences: ``pdb_staging``'s contacts
    name the chain by its *label* ID (``asym_id``) and a neighbouring residue
    by its position in the entity sequence, while ``structure_sequences`` holds
    each distinct sequence once. Non-protein chains (DNA, RNA) are kept with
    ``structure_sequence_id`` NULL, so a contact to one can still be explained.
    """

    __tablename__ = "structure_chains"
    __table_args__ = (UniqueConstraint("pdb_id", "auth_asym_id"), SCHEMA)

    pdb_id: Mapped[str] = mapped_column(String(12), primary_key=True)
    #: Label chain ID, as used by the contact tables.
    asym_id: Mapped[str] = mapped_column(Text, primary_key=True)
    #: Author chain ID, as used by SEQRES and the ligand instances.
    auth_asym_id: Mapped[str] = mapped_column(Text)
    entity_id: Mapped[str | None] = mapped_column(Text)
    polymer_type: Mapped[str | None] = mapped_column(Text)
    #: NULL for chains that are not protein or have no sequence.
    structure_sequence_id: Mapped[int | None] = _fk("structure_sequences", nullable=True)
    organisms: Mapped[str | None] = mapped_column(Text)
    taxonomy_ids: Mapped[str | None] = mapped_column(Text)


class StructureTarget(Base):
    """All protein chains of a PDB entry (decision D1), as a set of distinct sequences.

    Entries with the same set of chain sequences share one target.
    """

    __tablename__ = "structure_targets"
    __table_args__ = SCHEMA

    structure_target_id: Mapped[int] = _key()
    public_target_id: Mapped[int | None] = _public_fk("public_targets")
    #: MD5 of the sorted, comma-joined MD5s of the target's sequences.
    sequence_set_md5: Mapped[str] = mapped_column(Md5, unique=True)
    n_sequences: Mapped[int] = mapped_column(Integer)


class StructureTargetSequence(Base):
    __tablename__ = "structure_target_sequences"
    __table_args__ = SCHEMA

    structure_target_id: Mapped[int] = _fk("structure_targets", primary_key=True, index=False)
    structure_sequence_id: Mapped[int] = _fk("structure_sequences", primary_key=True)


class StructurePdbEntry(Base):
    """A PDB entry with a protein chain, and its target (D23), whether or not it has a ligand.

    The structure build keeps every entry with a protein chain, so that entries without a
    usable ligand (apo structures, or only excluded ligands such as buffer components)
    still get target links. ``structure_entries`` has a row only per usable ligand
    molecule; this table is the entry -> target map for all entries.
    """

    __tablename__ = "structure_pdb_entries"
    __table_args__ = SCHEMA

    pdb_id: Mapped[str] = mapped_column(String(12), primary_key=True)
    structure_target_id: Mapped[int] = _fk("structure_targets")
    #: Usable ligand molecules of the entry (its ``structure_entries`` rows); 0 for none.
    n_structure_entries: Mapped[int] = mapped_column(Integer)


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


class StructureLigandInstance(Base):
    """One copy of an entry's ligand (``pdb_staging.ligand_instances``).

    Entry links are made per instance (D4, 2026-12-03), because the residues
    around two copies of a ligand can differ, and with them the binding-site
    mutations. ``asym_id`` is the *label* chain ID of the ligand, which the
    contact tables use (``ligand_chain_contacts.ligand_asym_id``).
    """

    __tablename__ = "structure_ligand_instances"
    __table_args__ = (UniqueConstraint("pdb_id", "asym_id"), SCHEMA)

    structure_ligand_instance_id: Mapped[int] = _key()
    structure_entry_id: Mapped[int] = _fk("structure_entries")
    pdb_id: Mapped[str] = mapped_column(String(12))
    asym_id: Mapped[str] = mapped_column(Text)
    auth_asym_id: Mapped[str | None] = mapped_column(Text)
    auth_seq_id: Mapped[str | None] = mapped_column(Text)
    comp_id: Mapped[str] = mapped_column(String(5))
    is_subject_of_investigation: Mapped[bool | None] = mapped_column(Boolean)
    is_covalent: Mapped[bool | None] = mapped_column(Boolean)
    #: Residues RCSB lists within ~5 A of this copy.
    n_neighbor_residues: Mapped[int | None] = mapped_column(Integer)


# --- Activity side (ChEMBL, PDBbind) ------------------------------------------


class ActivityMolecule(MoleculeRepresentationColumns, Base):
    """A registered compound: one row per (source, registration hash) (D19; per
    InChIKey before 2026-12-09).

    Molecules of different sources are not merged (D17): a PDBbind ligand keeps
    the CCD's stereo description even if a ChEMBL compound has the same structure.
    """

    __tablename__ = "activity_molecules"
    __table_args__ = (
        _hash_index("activity_molecules", "smiles"),
        UniqueConstraint("source", "registration_hash"),
        SCHEMA,
    )

    activity_molecule_id: Mapped[int] = _key()
    public_molecule_id: Mapped[int | None] = _public_fk("public_molecules")
    #: ``chembl``, ``pdbbind``, or ``bindingdb`` (:data:`ACTIVITY_SOURCES`).
    source: Mapped[str] = _source()
    inchi: Mapped[str] = mapped_column(Text)
    inchikey: Mapped[str] = mapped_column(InchiKey, index=True)


class ActivityMoleculePart(MoleculePartColumns, Base):
    __tablename__ = "activity_molecule_parts"
    __table_args__ = _part_table_args("activity_molecule_parts", "activity_molecules")

    activity_molecule_part_id: Mapped[int] = _key()
    public_molecule_id: Mapped[int | None] = _public_fk("public_molecules")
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
    """Source molecule → molecule: a ChEMBL compound (molregno), for PDBbind the CCD
    component (``comp_id``, D17), for BindingDB its monomer (D18); several source
    molecules can share one molecule."""

    __tablename__ = "activity_molecule_sources"
    __table_args__ = SCHEMA

    activity_molecule_source_id: Mapped[int] = _key()
    source: Mapped[str] = _source()
    chembl_molregno: Mapped[int | None] = mapped_column(BigInteger, unique=True)
    chembl_id: Mapped[str | None] = mapped_column(Text)
    comp_id: Mapped[str | None] = mapped_column(String(5), unique=True)
    bindingdb_monomer_id: Mapped[int | None] = mapped_column(BigInteger, unique=True)
    activity_molecule_id: Mapped[int] = _fk("activity_molecules")


class ActivityChemblMolecule(Base):
    """A ChEMBL compound in the family (``molecule_hierarchy``) of a kept ChEMBL source
    molecule: the parent and all its salt and other forms, whether or not they are in
    the build themselves. Copied by ``build activity`` (2026-12-11), so the explorer's
    name search and its parent/salt-form table need no ChEMBL database."""

    __tablename__ = "activity_chembl_molecules"
    __table_args__ = SCHEMA

    activity_chembl_molecule_id: Mapped[int] = _key()
    chembl_molregno: Mapped[int] = mapped_column(BigInteger, unique=True)
    chembl_id: Mapped[str] = mapped_column(Text)
    pref_name: Mapped[str | None] = mapped_column(Text)
    #: ChEMBL's parent (``molecule_hierarchy.parent_molregno``); NULL without a hierarchy row.
    parent_molregno: Mapped[int | None] = mapped_column(BigInteger, index=True)
    molecule_type: Mapped[str | None] = mapped_column(Text)
    max_phase: Mapped[float | None] = mapped_column(Numeric)
    full_mwt: Mapped[float | None] = mapped_column(Numeric)
    #: ChEMBL's ``canonical_smiles`` and ``standard_inchi_key`` as ChEMBL has them.
    smiles: Mapped[str | None] = mapped_column(Text)
    inchikey: Mapped[str | None] = mapped_column(Text)


class ActivityMoleculeName(Base):
    """A ChEMBL name of a compound in ``activity_chembl_molecules``: its preferred name
    (``name_type`` ``PREFERRED``) or a synonym with ChEMBL's ``syn_type`` (``TRADE_NAME``,
    ``INN``, ...)."""

    __tablename__ = "activity_molecule_names"
    __table_args__ = SCHEMA

    activity_molecule_name_id: Mapped[int] = _key()
    activity_chembl_molecule_id: Mapped[int] = _fk("activity_chembl_molecules")
    name: Mapped[str] = mapped_column(Text)
    name_type: Mapped[str] = mapped_column(Text)


class ActivitySequence(Base):
    """A unique protein sequence from ChEMBL (target component or variant)."""

    __tablename__ = "activity_sequences"
    __table_args__ = SCHEMA

    activity_sequence_id: Mapped[int] = _key()
    sequence: Mapped[str] = mapped_column(Text)
    length: Mapped[int] = mapped_column(Integer)
    sequence_md5: Mapped[str] = mapped_column(Md5, unique=True)


class ActivityTarget(Base):
    """A ChEMBL target, or a variant target: one per (ChEMBL target, variant sequence) (D16);
    a PDBbind target: the distinct protein sequences of a PDB entry (D17); or a BindingDB
    target: one per (target name, distinct chain sequences) (D18)."""

    __tablename__ = "activity_targets"
    __table_args__ = (
        # PDBbind and BindingDB targets have no ChEMBL IDs; their sequence set (and for
        # BindingDB the name) tells them apart, separately per source.
        UniqueConstraint(
            "source",
            "chembl_tid",
            "chembl_variant_id",
            "sequence_set_md5",
            "name",
            postgresql_nulls_not_distinct=True,
        ),
        SCHEMA,
    )

    activity_target_id: Mapped[int] = _key()
    public_target_id: Mapped[int | None] = _public_fk("public_targets")
    source: Mapped[str] = _source()
    chembl_tid: Mapped[int | None] = mapped_column(BigInteger)
    chembl_id: Mapped[str | None] = mapped_column(Text)
    #: NULL for the target as defined in ChEMBL; for a variant target the smallest ChEMBL
    #: variant_id with its sequence (several only if ChEMBL repeats a sequence).
    chembl_variant_id: Mapped[int | None] = mapped_column(BigInteger)
    #: ChEMBL's mutation names of the variant(s), comma separated; for BindingDB the point
    #: mutations its target name lists (not necessarily in its sequences, D18).
    mutation: Mapped[str | None] = mapped_column(Text)
    #: ChEMBL's pref_name, or ``<pref_name>_variant<n>`` for a variant target (D16).
    name: Mapped[str | None] = mapped_column(Text)
    #: n of ``_variant<n>``: 1, 2, ... per ChEMBL target in variant_id order.
    variant_number: Mapped[int | None] = mapped_column(SmallInteger)
    #: ChEMBL's pref_name of the original target (unchanged for variant targets).
    pref_name: Mapped[str | None] = mapped_column(Text)
    target_type: Mapped[str | None] = mapped_column(Text)
    organism: Mapped[str | None] = mapped_column(Text)
    tax_id: Mapped[int | None] = mapped_column(BigInteger)
    n_sequences: Mapped[int] = mapped_column(Integer)
    #: PDBbind and BindingDB targets: MD5 of the sorted sequence MD5s, as
    #: ``structure_targets`` (D17, D18).
    sequence_set_md5: Mapped[str | None] = mapped_column(Md5, index=True)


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
    """A ChEMBL document (publication, patent, or deposited dataset), or a BindingDB
    curation set: the measurements BindingDB took from one article or patent, identified
    by its ``BindingDB Entry DOI`` (D18)."""

    __tablename__ = "activity_documents"
    __table_args__ = SCHEMA

    activity_document_id: Mapped[int] = _key()
    source: Mapped[str] = _source()
    chembl_doc_id: Mapped[int | None] = mapped_column(BigInteger, unique=True)
    bindingdb_entry_doi: Mapped[str | None] = mapped_column(Text, unique=True)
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
    """One activity: molecule + target + measurement (a ChEMBL activity ID, the PDB
    code of a PDBbind complex, D17, or a BindingDB reactant set, D18: one entry per
    measurement type of the set).

    Deliberately narrow, for linking; everything else about the activity is in
    :class:`ActivityEntryDetail` (1:1, ``activity_entry_details.activity_entry_id``).
    """

    __tablename__ = "activity_entries"
    __table_args__ = (
        CheckConstraint(
            "num_nonnulls(chembl_activity_id, pdbbind_pdb_id, bindingdb_reactant_set_id) = 1",
            name="one_source_id",
        ),
        SCHEMA,
    )

    activity_entry_id: Mapped[int] = _key()
    public_activity_id: Mapped[int | None] = _public_fk("public_activities")
    source: Mapped[str] = _source()
    chembl_activity_id: Mapped[int | None] = mapped_column(BigInteger, unique=True)
    #: The PDBbind complex the measurement belongs to.
    pdbbind_pdb_id: Mapped[str | None] = mapped_column(String(12), unique=True)
    #: The BindingDB reactant set (not unique: one entry per measurement type, D18).
    bindingdb_reactant_set_id: Mapped[int | None] = mapped_column(BigInteger, index=True)
    activity_molecule_id: Mapped[int] = _fk("activity_molecules")
    activity_target_id: Mapped[int] = _fk("activity_targets")


class ActivityEntryDetail(Base):
    """Everything else about an activity entry: assay, document, measurement, curation."""

    __tablename__ = "activity_entry_details"
    __table_args__ = SCHEMA

    activity_entry_id: Mapped[int] = _fk("activity_entries", primary_key=True, index=False)
    #: NULL for PDBbind, which has no assays or documents (D17).
    activity_assay_id: Mapped[int | None] = _fk("activity_assays", nullable=True)
    activity_document_id: Mapped[int | None] = _fk("activity_documents", nullable=True)
    chembl_molregno: Mapped[int | None] = mapped_column(BigInteger)
    #: The CCD component of a PDBbind activity.
    comp_id: Mapped[str | None] = mapped_column(String(5))
    #: The BindingDB monomer of a BindingDB activity.
    bindingdb_monomer_id: Mapped[int | None] = mapped_column(BigInteger)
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


# --- Public IDs (decision D20) ---------------------------------------------------


def _identity_key() -> Mapped[int]:
    return mapped_column(BigInteger, Identity(), primary_key=True)


class PublicMolecule(Base):
    """``VASTMOL<n>``: one per registration hash (D19), whole molecules and parts alike,
    shared by both sides and all sources. Never deleted or reused; ``replaced_by`` names
    the ID that took over when no source molecule uses this one any more."""

    __tablename__ = "public_molecules"
    __table_args__ = IDS

    public_molecule_id: Mapped[int] = _identity_key()
    registration_hash: Mapped[str] = mapped_column(Text, unique=True)
    #: ``build_info.standardization`` of the build that allocated it.
    standardization: Mapped[str | None] = mapped_column(Text)
    first_seen: Mapped[datetime] = mapped_column(DateTime(timezone=True), server_default=func.now())
    replaced_by: Mapped[int | None] = mapped_column(
        BigInteger, ForeignKey(f"{IDS_SCHEMA}.public_molecules.public_molecule_id")
    )


class PublicMoleculeSource(Base):
    """The current ``VASTMOL`` of each source molecule (whole molecule), per side.

    Replaced by every build of the side; the changes are kept in
    :class:`PublicMoleculeChange`.
    """

    __tablename__ = "public_molecule_sources"
    __table_args__ = IDS

    side: Mapped[str] = mapped_column(Text, primary_key=True)
    source: Mapped[str] = mapped_column(Text, primary_key=True)
    #: CCD code (structure side, PDBbind), ChEMBL ID, or BindingDB monomer ID.
    source_id: Mapped[str] = mapped_column(Text, primary_key=True)
    public_molecule_id: Mapped[int] = mapped_column(
        BigInteger, ForeignKey(f"{IDS_SCHEMA}.public_molecules.public_molecule_id"), index=True
    )


class PublicMoleculeChange(Base):
    """A source molecule whose ``VASTMOL`` changed between two builds (e.g. a new
    standardization changed its registration hash)."""

    __tablename__ = "public_molecule_changes"
    __table_args__ = IDS

    public_molecule_change_id: Mapped[int] = _identity_key()
    side: Mapped[str] = mapped_column(Text)
    source: Mapped[str] = mapped_column(Text)
    source_id: Mapped[str] = mapped_column(Text)
    old_public_molecule_id: Mapped[int] = mapped_column(
        BigInteger, ForeignKey(f"{IDS_SCHEMA}.public_molecules.public_molecule_id")
    )
    new_public_molecule_id: Mapped[int] = mapped_column(
        BigInteger, ForeignKey(f"{IDS_SCHEMA}.public_molecules.public_molecule_id")
    )
    changed_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), server_default=func.now())


class PublicTarget(Base):
    """``VASTTAR<n>``: one per set of distinct protein sequences (MD5 of the sorted,
    comma-joined sequence MD5s), shared by structure and activity targets of every
    source."""

    __tablename__ = "public_targets"
    __table_args__ = IDS

    public_target_id: Mapped[int] = _identity_key()
    sequence_set_md5: Mapped[str] = mapped_column(Md5, unique=True)
    n_sequences: Mapped[int] = mapped_column(Integer)
    first_seen: Mapped[datetime] = mapped_column(DateTime(timezone=True), server_default=func.now())


class PublicTargetAccession(Base):
    """A UniProt accession annotated to one of a ``VASTTAR``'s sequences (D21).

    ``source`` says who annotated it: ``chembl`` (target component), ``bindingdb``
    (target chain, SwissProt before TrEMBL) or ``sifts`` (EBI's mapping of the PDB
    chains with that sequence). Replaced per side by every build. A sequence can carry
    several accessions (identical sequences in several UniProt entries, chimeras).
    """

    __tablename__ = "public_target_accessions"
    __table_args__ = IDS

    public_target_id: Mapped[int] = mapped_column(
        BigInteger, ForeignKey(f"{IDS_SCHEMA}.public_targets.public_target_id"), primary_key=True
    )
    sequence_md5: Mapped[str] = mapped_column(Md5, primary_key=True)
    accession: Mapped[str] = mapped_column(Text, primary_key=True, index=True)
    side: Mapped[str] = mapped_column(Text, primary_key=True)
    source: Mapped[str] = mapped_column(Text, primary_key=True)
    #: The sequence is a mutant of the accession's (ChEMBL/BindingDB variants); NULL for
    #: SIFTS, which doesn't say.
    is_variant: Mapped[bool | None] = mapped_column(Boolean)


class PublicActivity(Base):
    """``VASTACT<n>``: one per source measurement: ``chembl``/``<activity_id>``,
    ``pdbbind``/``<pdb_id>``, ``bindingdb``/``<reactant_set_id>:<type>``."""

    __tablename__ = "public_activities"
    __table_args__ = (UniqueConstraint("source", "source_key"), IDS)

    public_activity_id: Mapped[int] = _identity_key()
    source: Mapped[str] = mapped_column(Text)
    source_key: Mapped[str] = mapped_column(Text)
    first_seen: Mapped[datetime] = mapped_column(DateTime(timezone=True), server_default=func.now())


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

    Rebuilt by ``linktothevast link molecules``; a build of either side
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
    #: For ``stereo_subset``: whose stereoisomers are contained in the other's,
    #: ``structure_in_activity``, ``activity_in_structure``, or ``equal``.
    subset_direction: Mapped[str | None] = mapped_column(Text)
    #: The compared molecules (``identical``) or parts have the same standard InChI.
    same_inchi: Mapped[bool] = mapped_column(Boolean)
    #: For ``stereo_different``: the parts' stereo differs only at tautomeric atoms and
    #: bonds (same RDKit tautomer hash v2, e.g. bupropion's (R)/(S)); NULL otherwise.
    tautomeric_stereo_only: Mapped[bool | None] = mapped_column(Boolean)
    #: Tanimoto coefficient of the compared parts' Morgan fingerprints (radius 2, 2048
    #: bits, stereo-free canonical tautomer; ``molecules/similarity.py``): 1.000 at
    #: levels 1-4, the compared parts' value for ``scaffold``, and for ``similar`` the
    #: highest of any linkable part pair (at least the floor in ``derived.run_info``).
    tanimoto: Mapped[float | None] = mapped_column(Numeric(4, 3))


# --- Derived: sequence alignments and target links (decision D3) ---------------


class RunInfo(Base):
    """What produced the current rows of a ``derived`` component (as ``core.build_info``).

    One row per ``(component, key)``, replaced when the component is rebuilt:
    tool versions, parameters, thresholds, and row counts. The ``derived``
    tables are rebuilt completely, so there is no history to keep and no run
    key on the rows themselves (which would cost eight bytes on tens of
    millions of alignments).
    """

    __tablename__ = "run_info"
    __table_args__ = DERIVED

    component: Mapped[str] = mapped_column(Text, primary_key=True)
    key: Mapped[str] = mapped_column(Text, primary_key=True)
    value: Mapped[str | None] = mapped_column(Text)


class SequenceAlignment(Base):
    """One BLAST alignment (HSP) between a structure and an activity sequence.

    Written by ``linktothevast link sequences``; only hits at or above the
    storage thresholds of ``sequences/rules.py`` are kept. ``btop`` is BLAST's
    trace-back: with the start positions it reproduces the alignment residue by
    residue (``sequences/btop.py``), which the binding-site comparison needs.
    """

    __tablename__ = "sequence_alignments"
    __table_args__ = (
        Index("ix_derived_sequence_alignments_activity_sequence_id", "activity_sequence_id"),
        DERIVED,
    )

    structure_sequence_id: Mapped[int] = _core_fk("structure_sequences", primary_key=True)
    activity_sequence_id: Mapped[int] = _core_fk("activity_sequences", primary_key=True)
    #: 1 is the best alignment of this pair (by bit score).
    hsp_index: Mapped[int] = mapped_column(SmallInteger, primary_key=True)
    #: Percent identity over the aligned columns, as BLAST reports it.
    identity: Mapped[float] = mapped_column(Numeric(6, 3))
    n_identical: Mapped[int] = mapped_column(Integer)
    alignment_length: Mapped[int] = mapped_column(Integer)
    n_mismatches: Mapped[int] = mapped_column(Integer)
    n_gap_opens: Mapped[int] = mapped_column(Integer)
    n_gaps: Mapped[int] = mapped_column(Integer)
    #: 1-based, inclusive, in the structure sequence (BLAST's query).
    structure_start: Mapped[int] = mapped_column(Integer)
    structure_end: Mapped[int] = mapped_column(Integer)
    #: 1-based, inclusive, in the activity sequence (BLAST's subject).
    activity_start: Mapped[int] = mapped_column(Integer)
    activity_end: Mapped[int] = mapped_column(Integer)
    evalue: Mapped[float] = mapped_column(Float)
    bit_score: Mapped[float] = mapped_column(Float)
    score: Mapped[int] = mapped_column(Integer)
    btop: Mapped[str | None] = mapped_column(Text)
    #: Part of the pair's chain of collinear HSPs (``sequences/hsp_chain.py``), which
    #: ``sequence_matches`` merges and the binding-site comparison reads.
    is_chained: Mapped[bool] = mapped_column(Boolean, server_default="false")


class SequenceMatch(Base):
    """The (chained) alignment of a sequence pair, with the coverages, for querying.

    One row per (structure sequence, activity sequence) pair that has a stored
    alignment. Since the D3 amendment of 2026-12-11 the numbers are those of the
    pair's chain of collinear HSPs (``sequences/hsp_chain.py``): identity over
    all chained columns, coverage as the union of their spans, bit score summed,
    the best HSP's E-value; for a pair with one HSP, that HSP's. The best HSP
    alone is kept in ``best_hsp_*``. ``is_linked`` is set by ``link targets``
    from the thresholds it ran with.
    """

    __tablename__ = "sequence_matches"
    __table_args__ = (
        Index("ix_derived_sequence_matches_activity_sequence_id", "activity_sequence_id"),
        Index(
            "ix_derived_sequence_matches_linked",
            "structure_sequence_id",
            "activity_sequence_id",
            postgresql_where=text("is_linked"),
        ),
        DERIVED,
    )

    structure_sequence_id: Mapped[int] = _core_fk("structure_sequences", primary_key=True)
    activity_sequence_id: Mapped[int] = _core_fk("activity_sequences", primary_key=True)
    identity: Mapped[float] = mapped_column(Numeric(6, 3))
    alignment_length: Mapped[int] = mapped_column(Integer)
    n_mismatches: Mapped[int] = mapped_column(Integer)
    n_gaps: Mapped[int] = mapped_column(Integer)
    #: Alignment span on the structure sequence, in percent of its length.
    structure_coverage: Mapped[float] = mapped_column(Numeric(6, 3))
    activity_coverage: Mapped[float] = mapped_column(Numeric(6, 3))
    #: Coverage of the shorter of the two sequences (the rule of D3).
    shorter_coverage: Mapped[float] = mapped_column(Numeric(6, 3))
    evalue: Mapped[float] = mapped_column(Float)
    bit_score: Mapped[float] = mapped_column(Float)
    #: Identical columns over the chained HSPs.
    n_identical: Mapped[int | None] = mapped_column(Integer)
    #: Stored alignments of this pair.
    n_hsps: Mapped[int] = mapped_column(SmallInteger)
    #: HSPs in the pair's chain (1: the best HSP alone).
    n_chained_hsps: Mapped[int | None] = mapped_column(SmallInteger)
    #: The best HSP's own identity and coverage of the shorter sequence.
    best_hsp_identity: Mapped[float | None] = mapped_column(Numeric(6, 3))
    best_hsp_shorter_coverage: Mapped[float | None] = mapped_column(Numeric(6, 3))
    #: Passes the identity rule of D3 with the thresholds of the last `link targets`.
    is_linked: Mapped[bool] = mapped_column(Boolean, server_default="false")
    #: The pair is this structure sequence's best match (by bit score), or the
    #: activity sequence's; both are convenience flags for queries.
    is_best_for_structure: Mapped[bool] = mapped_column(Boolean, server_default="false")
    is_best_for_activity: Mapped[bool] = mapped_column(Boolean, server_default="false")


class TargetLink(Base):
    """A structure target and an activity target with at least one linked sequence pair (D3).

    Rebuilt by ``linktothevast link targets``. ``best_*`` describes the
    strongest linked sequence pair; the others are reachable through
    ``sequence_matches`` where ``is_linked``. The counts say how much of each
    target is matched, which is what tells a single-protein match from a
    complete complex.
    """

    __tablename__ = "target_links"
    __table_args__ = (
        Index("ix_derived_target_links_activity_target_id", "activity_target_id"),
        DERIVED,
    )

    structure_target_id: Mapped[int] = _core_fk("structure_targets", primary_key=True)
    activity_target_id: Mapped[int] = _core_fk("activity_targets", primary_key=True)
    best_identity: Mapped[float] = mapped_column(Numeric(6, 3))
    best_coverage: Mapped[float] = mapped_column(Numeric(6, 3))
    best_evalue: Mapped[float] = mapped_column(Float)
    best_bit_score: Mapped[float] = mapped_column(Float)
    best_structure_sequence_id: Mapped[int] = _core_fk("structure_sequences")
    best_activity_sequence_id: Mapped[int] = _core_fk("activity_sequences")
    #: Linked (structure sequence, activity sequence) pairs between the targets.
    n_sequence_pairs: Mapped[int] = mapped_column(Integer)
    n_linked_structure_sequences: Mapped[int] = mapped_column(Integer)
    n_linked_activity_sequences: Mapped[int] = mapped_column(Integer)
    #: Sequences the targets have in total (``*_targets.n_sequences``).
    n_structure_sequences: Mapped[int] = mapped_column(Integer)
    n_activity_sequences: Mapped[int] = mapped_column(Integer)


class EntryLink(Base):
    """A structure entry (one ligand copy) linked to an activity entry (D4).

    Linked when the molecules are linked (``molecule_links``) and a sequence
    pair that passes the identity rule (``sequence_matches.is_linked``) joins a
    chain the ligand copy touches to a sequence of the activity's target.
    Nothing but the link; everything about it is in ``entry_link_details``.
    Rebuilt by ``linktothevast link entries``.
    """

    __tablename__ = "entry_links"
    __table_args__ = (
        UniqueConstraint("structure_ligand_instance_id", "activity_entry_id"),
        Index("ix_derived_entry_links_structure_entry_id", "structure_entry_id"),
        Index("ix_derived_entry_links_activity_entry_id", "activity_entry_id"),
        DERIVED,
    )

    entry_link_id: Mapped[int] = _key()
    structure_entry_id: Mapped[int] = _core_fk("structure_entries")
    structure_ligand_instance_id: Mapped[int] = _core_fk("structure_ligand_instances")
    activity_entry_id: Mapped[int] = _core_fk("activity_entries")


class EntryLinkDetail(Base):
    """Everything about an entry link in one row, for lookups without joins (1:1).

    Denormalized on purpose: the identifiers people filter by, the molecule
    link, the target identity of the best compared sequence pair, and the
    binding-site comparison of the ligand copy against the activity's target.

    Binding site: the residues RCSB lists within ~5 A of the ligand copy, on
    the chains that carry a sequence linked to the activity target ("compared
    chains"; per chain its best linked activity sequence). Each residue is
    looked up in the best alignment (``btop``): ``identical``, ``substituted``
    (another residue, ``X`` included), ``gap`` (no residue in the activity
    sequence), or ``unaligned`` (outside the alignment, or without a position).
    Substitutions and gaps are binding-site mutations (``site_mutations``,
    ``chain:<structure residue><PDB number><activity residue>``, ``-`` for a
    gap). Residues on contacted chains without a linked sequence are only
    counted (``n_site_other_chain_residues``).
    """

    __tablename__ = "entry_link_details"
    __table_args__ = (
        Index("ix_derived_entry_link_details_pdb_id", "pdb_id"),
        Index("ix_derived_entry_link_details_chembl_activity_id", "chembl_activity_id"),
        Index("ix_derived_entry_link_details_pdbbind_pdb_id", "pdbbind_pdb_id"),
        Index(
            "ix_derived_entry_link_details_bindingdb_reactant_set_id", "bindingdb_reactant_set_id"
        ),
        Index("ix_derived_entry_link_details_activity_entry_id", "activity_entry_id"),
        Index("ix_derived_entry_link_details_structure_entry_id", "structure_entry_id"),
        # The best link remaining after a filter on the level or on tanimoto (explorer).
        Index(
            "ix_derived_entry_link_details_copy_level",
            "structure_ligand_instance_id",
            "activity_source",
            "molecule_link_type_id",
        ),
        Index(
            "ix_derived_entry_link_details_best",
            "structure_ligand_instance_id",
            postgresql_where=text("is_best_link"),
        ),
        DERIVED,
    )

    entry_link_id: Mapped[int] = mapped_column(
        BigInteger, ForeignKey(f"{DERIVED_SCHEMA}.entry_links.entry_link_id"), primary_key=True
    )
    structure_entry_id: Mapped[int] = mapped_column(BigInteger)
    structure_ligand_instance_id: Mapped[int] = mapped_column(BigInteger)
    activity_entry_id: Mapped[int] = mapped_column(BigInteger)
    # Identifiers.
    pdb_id: Mapped[str] = mapped_column(String(12))
    comp_id: Mapped[str] = mapped_column(String(5))
    ligand_asym_id: Mapped[str] = mapped_column(Text)
    ligand_auth_asym_id: Mapped[str | None] = mapped_column(Text)
    ligand_auth_seq_id: Mapped[str | None] = mapped_column(Text)
    #: Of the ligand copy (structure_ligand_instances), for filtering without a join:
    #: RCSB's "ligand of interest" flag (NULL if RCSB gives none), and whether the
    #: copy is covalently bound to a polymer chain. Recorded only; they do not
    #: affect linking or the best-link selection (decided 2026-12-03).
    is_subject_of_investigation: Mapped[bool | None] = mapped_column(Boolean)
    is_covalent: Mapped[bool | None] = mapped_column(Boolean)
    #: The activity entry's source (``chembl``, ``pdbbind``, ``bindingdb``) and source ID
    #: (D17, D18).
    activity_source: Mapped[str] = _source()
    chembl_activity_id: Mapped[int | None] = mapped_column(BigInteger)
    pdbbind_pdb_id: Mapped[str | None] = mapped_column(String(12))
    bindingdb_reactant_set_id: Mapped[int | None] = mapped_column(BigInteger)
    # Molecules (D2).
    structure_molecule_id: Mapped[int] = mapped_column(BigInteger)
    activity_molecule_id: Mapped[int] = mapped_column(BigInteger)
    molecule_link_type_id: Mapped[int] = mapped_column(
        SmallInteger, ForeignKey(f"{DERIVED_SCHEMA}.molecule_link_types.molecule_link_type_id")
    )
    subset_direction: Mapped[str | None] = mapped_column(Text)
    same_inchi: Mapped[bool | None] = mapped_column(Boolean)
    #: The molecule link's Tanimoto coefficient (``molecule_links.tanimoto``).
    tanimoto: Mapped[float | None] = mapped_column(Numeric(4, 3))
    # Targets (D3). The compared sequence pairs (one per touched chain with a linked
    # sequence, distinct pairs counted once) merged as one (sequences/merge.py).
    structure_target_id: Mapped[int] = mapped_column(BigInteger)
    activity_target_id: Mapped[int] = mapped_column(BigInteger)
    #: ChEMBL's target type; decides whether several sequences may count (D4).
    target_type: Mapped[str | None] = mapped_column(Text)
    #: The strongest single compared pair (by bit score).
    structure_sequence_id: Mapped[int] = mapped_column(BigInteger)
    activity_sequence_id: Mapped[int] = mapped_column(BigInteger)
    best_pair_identity: Mapped[float] = mapped_column(Numeric(6, 3))
    #: Merged: identical residues / alignment length over the distinct compared pairs.
    identity: Mapped[float] = mapped_column(Numeric(6, 3))
    #: Merged: covered / total residues of the shorter sequence of each pair.
    shorter_coverage: Mapped[float] = mapped_column(Numeric(6, 3))
    #: The weakest (largest) E-value of the compared pairs.
    evalue: Mapped[float] = mapped_column(Float)
    #: Merged: sum of the bit scores of the distinct compared pairs.
    bit_score: Mapped[float] = mapped_column(Float)
    #: Completeness of the query: distinct structure sequences used, of all protein
    #: sequences of the PDB entry (its structure target).
    n_matched_structure_sequences: Mapped[int] = mapped_column(SmallInteger)
    n_structure_sequences: Mapped[int] = mapped_column(SmallInteger)
    #: Completeness of the target: distinct activity sequences used, of the target's.
    n_matched_activity_sequences: Mapped[int] = mapped_column(SmallInteger)
    n_activity_sequences: Mapped[int] = mapped_column(SmallInteger)
    #: Per compared chain ``chain:accession identity``, e.g. ``A:P49354 93.1 B:P49356 96.6``.
    compared_pairs: Mapped[str] = mapped_column(Text)
    #: Protein chains with a sequence that the ligand copy touches, and those of
    #: them with a sequence linked to the activity target.
    n_contact_chains: Mapped[int] = mapped_column(SmallInteger)
    n_compared_chains: Mapped[int] = mapped_column(SmallInteger)
    # Binding site.
    n_site_residues: Mapped[int] = mapped_column(Integer)
    n_site_identical: Mapped[int] = mapped_column(Integer)
    n_site_substituted: Mapped[int] = mapped_column(Integer)
    n_site_gaps: Mapped[int] = mapped_column(Integer)
    n_site_unaligned: Mapped[int] = mapped_column(Integer)
    n_site_other_chain_residues: Mapped[int] = mapped_column(Integer)
    #: Share of the binding-site residues on protein chains that were compared
    #: (identical, substituted, or gap): 1.0 when the target accounts for the
    #: whole protein part of the site. NULL if the site has no protein residue.
    site_coverage: Mapped[float | None] = mapped_column(Numeric(4, 3))
    #: ``site_coverage`` is 0: none of the binding-site residues lies in the aligned part
    #: of the matched protein (the ligand sits on another part of the chain, e.g. a fusion
    #: partner; ``docs/cases.md`` case 22). Flagged, not removed (2026-12-11).
    site_outside_match: Mapped[bool | None] = mapped_column(Boolean)
    has_site_mutation: Mapped[bool] = mapped_column(Boolean)
    #: Space separated, e.g. ``A:I315T B:I315T``; NULL without mutations.
    site_mutations: Mapped[str | None] = mapped_column(Text)
    # Best link (linking/selection.py). At the copy's most specific molecule link
    # type, the rank of this link's target (1 = best; equal targets share a rank);
    # NULL for links at a less specific molecule link type.
    target_rank: Mapped[int | None] = mapped_column(SmallInteger)
    #: True for every link of a rank-1 target at the copy's best molecule level.
    is_best_link: Mapped[bool] = mapped_column(Boolean, server_default="false")
    #: How many targets share rank 1 for this copy (NULL where target_rank is NULL).
    n_best_targets: Mapped[int | None] = mapped_column(SmallInteger)
    #: Rank within the copy, activity source and molecule link type, at every level
    #: (``linking/selection.py``: Tanimoto band, then the target order, then Tanimoto).
    #: Equals ``target_rank`` at the copy's best level. A filter on ``tanimoto`` at a
    #: band edge removes whole bands from the end, so rank 1 at the most specific
    #: remaining level is the best link under the filter.
    level_rank: Mapped[int | None] = mapped_column(Integer)
