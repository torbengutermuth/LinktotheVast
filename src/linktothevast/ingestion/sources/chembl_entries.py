"""Build the activity side of ``core`` from a restored ChEMBL database.

Tables: ``activity_molecules`` (+ ``activity_molecule_sources``, and
``activity_chembl_molecules`` / ``activity_molecule_names``: the ChEMBL family -- parent
and salt forms -- of every kept compound with ChEMBL's names and synonyms, so the
explorer needs no ChEMBL database),
``activity_sequences``, ``activity_targets`` (+ ``activity_target_sequences``),
``activity_documents``, ``activity_assays``, ``activity_entries`` (molecule,
target, ChEMBL activity ID), and ``activity_entry_details`` (everything else).

Which activities (decided 2026-12-01): every activity that could possibly be
linked to a structure entry, i.e.

- its compound has a structure (``canonical_smiles``) that can be registered, and
- its assay's target has at least one protein sequence: a ChEMBL target with
  protein components, or a variant with a sequence.

Activities without a molecule, or on targets without protein sequences (cell
lines, organisms, ...), are left out. So are the assays of the ChEMBL sources in
:data:`EXCLUDED_SOURCES` (decision D18): ChEMBL's import of BindingDB's patent
data, whose measurements BindingDB itself supplies. Nothing else is filtered:
endpoint, assay type, confidence, and validity comments are copied for later
filtering.

Targets (:func:`define_targets`, decision D16): one per ChEMBL target with
protein components, and one more per (target, distinct variant sequence) used
by an assay (D3: "for ChEMBL activities on variants, the variant sequence is
used"). In a variant target the variant sequence replaces the component with
the same UniProt accession; if none matches it replaces the only component,
or is added when there are several. A variant target is named
``<pref_name>_variant<n>``, numbered per ChEMBL target in ``variant_id``
order; ChEMBL variants of one target with the same sequence share one variant
target. An assay on a variant with a sequence is linked to its variant target
only, never to the original target; variants without a sequence (ChEMBL's
``UNDEFINED MUTATION``) are ignored, so their assays keep the original target.

ChEMBL lives in another database, so rows are streamed with ``COPY ... TO
STDOUT`` into temporary tables of the ``linker`` session and joined there
(decision D6a). Molecules are registered like the structure side's (D19), from
``canonical_smiles`` (the molfile's structure) with drawn stereo read as absolute;
only a curated racemate (``molecule_dictionary.chirality = 0``) gets an AND group.
The molfile's chiral flag is not used: it follows the depositor, not the chemistry
(``docs/cases.md`` case 17).

PDBbind (decision D17), if ``pdbbind_staging`` is loaded, is the second source
of the same build: its targets join ChEMBL's in ``tmp_targets``, its ligands
are registered in the same pass, and its rows are filled after ChEMBL's in
the same transaction (:mod:`linktothevast.ingestion.sources.pdbbind.entries`).
BindingDB (D18), if ``bindingdb_staging`` is loaded, is the third, in the same
way and numbered after PDBbind
(:mod:`linktothevast.ingestion.sources.bindingdb.entries`). Every
activity-side row has a ``source``; molecules are deduplicated per source.
"""

from __future__ import annotations

import hashlib
import logging
import time
from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path

from sqlalchemy import Connection, text

from linktothevast.db.engine import CORE_SCHEMA, PDB_STAGING_SCHEMA, make_engine
from linktothevast.ingestion import public_ids
from linktothevast.ingestion.entries import (
    BuildResult,
    SampleExtras,
    analyze,
    copy_rows,
    default_data_release,
    default_workers,
    insert_molecules,
    molecule_reports,
    record_build_info,
    require_core_tables,
    sample_label,
    standardize_into_temp,
    table_counts,
    transfer,
)
from linktothevast.ingestion.sources.bindingdb import entries as bindingdb
from linktothevast.ingestion.sources.pdbbind import entries as pdbbind
from linktothevast.molecules.registration import chembl_kind
from linktothevast.molecules.representations import DEFAULT_MAX_TAUTOMERS

logger = logging.getLogger(__name__)

SIDE = "activity"
SOURCE = "chembl"
#: Memory per sort/hash step in the build session.
WORK_MEM = "256MB"
#: In dependency order (referenced tables first).
TABLES = (
    "activity_molecules",
    "activity_molecule_parts",
    "activity_molecule_part_stereoisomers",
    "activity_molecule_sources",
    "activity_chembl_molecules",
    "activity_molecule_names",
    "activity_sequences",
    "activity_targets",
    "activity_target_sequences",
    "activity_documents",
    "activity_assays",
    "activity_entries",
    "activity_entry_details",
)
C = CORE_SCHEMA

# --- Targets -------------------------------------------------------------------


@dataclass(frozen=True)
class TargetInfo:
    tid: int
    chembl_id: str | None
    pref_name: str | None
    target_type: str | None
    organism: str | None
    tax_id: int | None


@dataclass(frozen=True)
class Component:
    tid: int
    component_id: int
    accession: str | None
    sequence: str


@dataclass(frozen=True)
class Variant:
    tid: int
    variant_id: int
    mutation: str | None
    accession: str | None
    sequence: str


@dataclass(frozen=True)
class TargetSequence:
    sequence: str
    component_id: int | None
    accession: str | None
    is_variant: bool

    @property
    def md5(self) -> str:
        return sequence_md5(self.sequence)


@dataclass(frozen=True)
class TargetDefinition:
    activity_target_id: int
    info: TargetInfo
    #: The smallest ChEMBL ``variant_id`` of a variant target; None for the original target.
    variant_id: int | None
    mutation: str | None
    sequences: tuple[TargetSequence, ...] = field(default_factory=tuple)
    #: All ChEMBL variants with this target and variant sequence (D16).
    variant_ids: tuple[int, ...] = ()
    #: 1, 2, ... per ChEMBL target, in ``variant_id`` order; None for the original target.
    variant_number: int | None = None

    @property
    def name(self) -> str | None:
        """ChEMBL's name, or ``<pref_name>_variant<n>`` for a variant target (D16)."""
        if self.variant_number is None:
            return self.info.pref_name
        return f"{self.info.pref_name or self.info.chembl_id}_variant{self.variant_number}"


def sequence_md5(sequence: str) -> str:
    """Hex MD5 of a sequence, as PostgreSQL's ``md5()`` computes it (structure side)."""
    return hashlib.md5(sequence.encode("utf-8")).hexdigest()


def _unique(sequences: Iterable[TargetSequence]) -> tuple[TargetSequence, ...]:
    seen: set[str] = set()
    kept = []
    for s in sequences:
        if s.md5 not in seen:
            seen.add(s.md5)
            kept.append(s)
    return tuple(kept)


def variant_sequences(components: list[Component], variant: Variant) -> tuple[TargetSequence, ...]:
    """The sequences of ``variant``'s target with the variant applied (module docstring)."""
    mutated = TargetSequence(variant.sequence, None, variant.accession, True)
    matching = [c for c in components if variant.accession and c.accession == variant.accession]
    if not matching and len(components) == 1:
        matching = components
    if not matching:
        return _unique(
            [*(TargetSequence(c.sequence, c.component_id, c.accession, False) for c in components)]
            + [mutated]
        )
    replaced = {c.component_id for c in matching}
    return _unique(
        TargetSequence(variant.sequence, c.component_id, c.accession, True)
        if c.component_id in replaced
        else TargetSequence(c.sequence, c.component_id, c.accession, False)
        for c in components
    )


def group_variants(variants: Iterable[Variant]) -> dict[int, list[list[Variant]]]:
    """Per ChEMBL target, its variants grouped by variant sequence, in ``variant_id`` order.

    One group becomes one variant target (D16): ChEMBL occasionally records the
    same sequence under two variants of one target (the same mutation under two
    accessions, or two mutation names), and those are one variant sequence.
    """
    groups: dict[tuple[int, str], list[Variant]] = {}
    for v in sorted(variants, key=lambda v: (v.tid, v.variant_id)):
        groups.setdefault((v.tid, sequence_md5(v.sequence)), []).append(v)
    by_tid: dict[int, list[list[Variant]]] = defaultdict(list)
    for (tid, _md5), group in groups.items():
        by_tid[tid].append(group)
    for groups_of_tid in by_tid.values():
        groups_of_tid.sort(key=lambda g: g[0].variant_id)
    return by_tid


def _mutations(group: list[Variant]) -> str | None:
    names = list(dict.fromkeys(v.mutation for v in group if v.mutation))
    return ", ".join(names) if names else None


def define_targets(
    targets: dict[int, TargetInfo], components: Iterable[Component], variants: Iterable[Variant]
) -> list[TargetDefinition]:
    """All targets with at least one protein sequence, numbered by (tid, smallest variant)."""
    by_tid: dict[int, list[Component]] = defaultdict(list)
    for c in sorted(components, key=lambda c: (c.tid, c.component_id)):
        by_tid[c.tid].append(c)
    keyed: list[tuple[tuple[int, int], dict]] = []
    for tid, comps in by_tid.items():
        sequences = _unique(
            TargetSequence(c.sequence, c.component_id, c.accession, False) for c in comps
        )
        keyed.append(((tid, 0), {"info": targets[tid], "sequences": sequences}))
    for tid, groups in group_variants(variants).items():
        for number, group in enumerate(groups, start=1):
            first = group[0]
            keyed.append(
                (
                    (tid, first.variant_id),
                    {
                        "info": targets[tid],
                        "variant_id": first.variant_id,
                        "mutation": _mutations(group),
                        "sequences": variant_sequences(by_tid.get(tid, []), first),
                        "variant_ids": tuple(v.variant_id for v in group),
                        "variant_number": number,
                    },
                )
            )
    keyed.sort(key=lambda item: item[0])
    return [
        TargetDefinition(
            activity_target_id=i,
            info=fields["info"],
            variant_id=fields.get("variant_id"),
            mutation=fields.get("mutation"),
            sequences=fields["sequences"],
            variant_ids=fields.get("variant_ids", ()),
            variant_number=fields.get("variant_number"),
        )
        for i, (_key, fields) in enumerate(keyed, start=1)
    ]


VERSION_QUERY = r"""
SELECT name FROM version WHERE name ~* '^chembl_[0-9.]+$' ORDER BY name DESC
"""
TARGETS_QUERY = """
SELECT tid, chembl_id, pref_name, target_type, organism, tax_id FROM target_dictionary
"""
COMPONENTS_QUERY = """
SELECT tc.tid, cs.component_id, cs.accession, cs.sequence
FROM target_components tc JOIN component_sequences cs ON cs.component_id = tc.component_id
WHERE cs.component_type = 'PROTEIN' AND cs.sequence IS NOT NULL AND cs.sequence <> ''
"""
VARIANTS_QUERY = """
SELECT DISTINCT a.tid, v.variant_id, v.mutation, v.accession, v.sequence
FROM assays a JOIN variant_sequences v ON v.variant_id = a.variant_id
WHERE a.tid IS NOT NULL AND v.sequence IS NOT NULL AND v.sequence <> ''
"""


def read_targets(chembl: Connection) -> list[TargetDefinition]:
    targets = {row.tid: TargetInfo(*row) for row in chembl.execute(text(TARGETS_QUERY))}
    components = [Component(*row) for row in chembl.execute(text(COMPONENTS_QUERY))]
    variants = [Variant(*row) for row in chembl.execute(text(VARIANTS_QUERY))]
    return define_targets(targets, components, variants)


TARGETS_DDL = """
CREATE TEMP TABLE tmp_targets (
    activity_target_id bigint PRIMARY KEY, tid bigint, variant_id bigint, chembl_id text,
    mutation text,
    pref_name text, target_type text, organism text, tax_id bigint, n_sequences integer,
    name text, variant_number smallint,
    -- PDBbind's targets (D17) are added to the same table.
    source text NOT NULL DEFAULT 'chembl', sequence_set_md5 text
);
CREATE TEMP TABLE tmp_target_variants (
    tid bigint, variant_id bigint, activity_target_id bigint, PRIMARY KEY (tid, variant_id)
);
CREATE TEMP TABLE tmp_target_sequences (
    activity_target_id bigint, sequence_md5 text, sequence text, component_id bigint,
    accession text,
    is_variant boolean
)
"""


def _target_rows(definitions: list[TargetDefinition]) -> Iterator[tuple]:
    for d in definitions:
        i = d.info
        yield (
            d.activity_target_id, i.tid, d.variant_id, i.chembl_id, d.mutation, i.pref_name,
            i.target_type, i.organism, i.tax_id, len(d.sequences), d.name, d.variant_number,
        )  # fmt: skip


def _target_variant_rows(definitions: list[TargetDefinition]) -> Iterator[tuple]:
    """``(tid, variant_id, activity_target_id)`` for every ChEMBL variant with a sequence."""
    for d in definitions:
        for variant_id in d.variant_ids:
            yield d.info.tid, variant_id, d.activity_target_id


def _target_sequence_rows(definitions: list[TargetDefinition]) -> Iterator[tuple]:
    for d in definitions:
        for s in d.sequences:
            yield d.activity_target_id, s.md5, s.sequence, s.component_id, s.accession, s.is_variant


# --- ChEMBL rows ---------------------------------------------------------------

#: ChEMBL sources (``source.src_id``) whose assays are left out (D18): 37 is
#: ``BINDINGDB``, BindingDB's patent curation imported into ChEMBL. BindingDB is an
#: activity source itself, so those measurements come from BindingDB, the way
#: BindingDB's own imports from ChEMBL are left out of BindingDB's rows. Every
#: activity, assay and document of such a source carries its ``src_id``.
EXCLUDED_SOURCES: dict[int, str] = {37: "BINDINGDB"}

#: Assays whose target can have a protein sequence (component or variant), outside
#: :data:`EXCLUDED_SOURCES`. Everything taken from ChEMBL (activities, assays,
#: documents, molecules, families) is selected through these assays.
LINKABLE_ASSAYS = f"""
SELECT s.assay_id FROM assays s
WHERE (s.src_id IS NULL OR s.src_id NOT IN ({", ".join(map(str, EXCLUDED_SOURCES))}))
  AND (EXISTS (
        SELECT 1 FROM target_components tc
        JOIN component_sequences cs ON cs.component_id = tc.component_id
        WHERE tc.tid = s.tid AND cs.component_type = 'PROTEIN'
          AND cs.sequence IS NOT NULL AND cs.sequence <> '')
   OR EXISTS (
        SELECT 1 FROM variant_sequences v
        WHERE v.variant_id = s.variant_id AND v.sequence IS NOT NULL AND v.sequence <> ''))
"""

ACTIVITIES_DDL = """
CREATE TEMP TABLE tmp_activities (
    activity_id bigint, assay_id bigint, doc_id bigint, record_id bigint, molregno bigint,
    type text, relation text, value numeric, upper_value numeric, units text, text_value text,
    standard_type text, standard_relation text, standard_value numeric,
    standard_upper_value numeric, standard_units text, standard_text_value text,
    standard_flag smallint, pchembl_value numeric, uo_units text, qudt_units text,
    bao_endpoint text, activity_comment text, data_validity_comment text,
    data_validity_description text, potential_duplicate smallint, action_type text,
    modality text, toid integer, src_id integer
)
"""
ACTIVITIES_QUERY = f"""
SELECT a.activity_id, a.assay_id, a.doc_id, a.record_id, a.molregno,
       a.type, a.relation, a.value, a.upper_value, a.units, a.text_value,
       a.standard_type, a.standard_relation, a.standard_value,
       a.standard_upper_value, a.standard_units, a.standard_text_value,
       a.standard_flag, a.pchembl_value, a.uo_units, a.qudt_units,
       a.bao_endpoint, a.activity_comment, a.data_validity_comment,
       dv.description, a.potential_duplicate, a.action_type,
       a.modality, a.toid, a.src_id
FROM activities a
LEFT JOIN data_validity_lookup dv ON dv.data_validity_comment = a.data_validity_comment
WHERE a.assay_id IN ({LINKABLE_ASSAYS})
  AND EXISTS (
      SELECT 1 FROM compound_structures cs
      WHERE cs.molregno = a.molregno AND cs.canonical_smiles IS NOT NULL)
  /*SAMPLE*/
"""

#: With ``--sample``: compounds whose ChEMBL *parent* (salt-stripped) InChIKey falls
#: into the sample bucket, so salts and free bases stay together (decision D14),
#: plus ``{extra}``: the activities on the extra targets (``sample_extras.toml``).
SAMPLE_FILTER = """
  AND ({column} IN (
          SELECT cs.molregno FROM compound_structures cs
          LEFT JOIN molecule_hierarchy h ON h.molregno = cs.molregno
          LEFT JOIN compound_structures pcs ON pcs.molregno = h.parent_molregno
          WHERE COALESCE(pcs.standard_inchi_key, cs.standard_inchi_key) IS NOT NULL
            AND {condition})
       OR {extra})
"""
#: Assays on the extra targets, variants included (their tid is the target's).
EXTRA_ASSAYS = """
SELECT xs.assay_id FROM assays xs JOIN target_dictionary xt ON xt.tid = xs.tid
WHERE xt.chembl_id IN ({targets})
"""
#: The sample's extra activities, and the molecules they need.
EXTRA_ACTIVITIES = "a.assay_id IN ({assays})"
EXTRA_MOLECULES = "cs.molregno IN (SELECT molregno FROM activities WHERE assay_id IN ({assays}))"

ASSAYS_DDL = """
CREATE TEMP TABLE tmp_assays (
    assay_id bigint PRIMARY KEY, chembl_id text, doc_id bigint, tid bigint, variant_id bigint,
    description text, assay_type text, assay_type_description text, assay_test_type text,
    assay_category text, assay_organism text, assay_tax_id bigint, assay_strain text,
    assay_tissue text, assay_cell_type text, assay_subcellular_fraction text, bao_format text,
    bao_format_label text, confidence_score smallint, confidence_description text,
    relationship_type text, relationship_description text, cell_id bigint, tissue_id bigint,
    src_id integer, src_short_name text, src_assay_id text, assay_group text, aidx text
)
"""
ASSAYS_QUERY = f"""
SELECT s.assay_id, s.chembl_id, s.doc_id, s.tid, s.variant_id,
       s.description, s.assay_type, t.assay_desc, s.assay_test_type,
       s.assay_category, s.assay_organism, s.assay_tax_id, s.assay_strain,
       s.assay_tissue, s.assay_cell_type, s.assay_subcellular_fraction, s.bao_format,
       b.label, s.confidence_score, cl.description,
       s.relationship_type, r.relationship_desc, s.cell_id, s.tissue_id,
       s.src_id, src.src_short_name, s.src_assay_id, s.assay_group, s.aidx
FROM assays s
LEFT JOIN assay_type t ON t.assay_type = s.assay_type
LEFT JOIN bioassay_ontology b ON b.bao_id = s.bao_format
LEFT JOIN confidence_score_lookup cl ON cl.confidence_score = s.confidence_score
LEFT JOIN relationship_type r ON r.relationship_type = s.relationship_type
LEFT JOIN source src ON src.src_id = s.src_id
WHERE s.assay_id IN ({LINKABLE_ASSAYS})
"""

#: The ChEMBL family (``molecule_hierarchy``: the parent and every form with that parent)
#: of each compound with a linkable activity, and the names and synonyms of those
#: compounds. Restricted to the families of the kept source molecules in :data:`FILL`.
CHEMBL_FAMILY = f"""
WITH linkable AS (
    SELECT DISTINCT molregno FROM activities WHERE assay_id IN ({LINKABLE_ASSAYS})
), parents AS (
    SELECT DISTINCT coalesce(h.parent_molregno, l.molregno) AS parent_molregno
    FROM linkable l LEFT JOIN molecule_hierarchy h ON h.molregno = l.molregno
)
SELECT parent_molregno AS molregno FROM parents
UNION
SELECT h.molregno FROM molecule_hierarchy h
WHERE h.parent_molregno IN (SELECT parent_molregno FROM parents)
"""
FAMILY_DDL = """
CREATE TEMP TABLE tmp_chembl_molecules (
    molregno bigint PRIMARY KEY, chembl_id text, pref_name text, parent_molregno bigint,
    molecule_type text, max_phase numeric, full_mwt numeric, canonical_smiles text,
    standard_inchi_key text
)
"""
FAMILY_QUERY = f"""
SELECT md.molregno, md.chembl_id, md.pref_name, h.parent_molregno, md.molecule_type,
       md.max_phase, cp.full_mwt, cs.canonical_smiles, cs.standard_inchi_key
FROM molecule_dictionary md
LEFT JOIN molecule_hierarchy h ON h.molregno = md.molregno
LEFT JOIN compound_properties cp ON cp.molregno = md.molregno
LEFT JOIN compound_structures cs ON cs.molregno = md.molregno
WHERE md.molregno IN ({CHEMBL_FAMILY})
"""
#: Preferred names (``name_type`` ``PREFERRED``) and synonyms with ChEMBL's ``syn_type``.
NAMES_DDL = """
CREATE TEMP TABLE tmp_molecule_names (molregno bigint, name text, name_type text)
"""
NAMES_QUERY = f"""
SELECT molregno, pref_name, 'PREFERRED' FROM molecule_dictionary
WHERE pref_name IS NOT NULL AND molregno IN ({CHEMBL_FAMILY})
UNION
SELECT molregno, synonyms, syn_type FROM molecule_synonyms
WHERE synonyms IS NOT NULL AND molregno IN ({CHEMBL_FAMILY})
"""

DOCUMENTS_DDL = """
CREATE TEMP TABLE tmp_documents (
    doc_id bigint PRIMARY KEY, chembl_id text, doc_type text, journal text, year integer,
    volume text, issue text, first_page text, last_page text, title text, authors text,
    abstract text, doi text, pubmed_id bigint, patent_id text, src_id integer,
    src_short_name text
)
"""
DOCUMENTS_QUERY = f"""
SELECT d.doc_id, d.chembl_id, d.doc_type, d.journal, d.year, d.volume, d.issue,
       d.first_page, d.last_page, d.title, d.authors, d.abstract, d.doi, d.pubmed_id,
       d.patent_id, d.src_id, src.src_short_name
FROM docs d LEFT JOIN source src ON src.src_id = d.src_id
WHERE d.doc_id IN (SELECT doc_id FROM assays WHERE assay_id IN ({LINKABLE_ASSAYS}))
"""

MOLECULES_QUERY = f"""
SELECT cs.molregno, md.chembl_id, cs.canonical_smiles, md.chirality::integer
FROM compound_structures cs
JOIN molecule_dictionary md ON md.molregno = cs.molregno
WHERE cs.canonical_smiles IS NOT NULL
  AND cs.molregno IN (SELECT molregno FROM activities WHERE assay_id IN ({LINKABLE_ASSAYS}))
  /*SAMPLE*/
"""

# --- Final SQL (in the linker database) ----------------------------------------

#: Each linkable assay's target (D16): the variant target of its variant's sequence if
#: it has one (never also the original target), else the original target. Variants
#: without a sequence (ChEMBL's "UNDEFINED MUTATION") are ignored: their assays keep
#: the original target.
ASSAY_TARGETS = """
CREATE TEMP TABLE tmp_assay_targets AS
SELECT s.assay_id, COALESCE(v.activity_target_id, b.activity_target_id) AS activity_target_id
FROM tmp_assays s
LEFT JOIN tmp_target_variants v ON v.tid = s.tid AND v.variant_id = s.variant_id
LEFT JOIN tmp_targets b ON b.tid = s.tid AND b.variant_id IS NULL
"""

#: Activities that become entries: standardized molecule and an assay target.
KEPT = f"""
CREATE TEMP TABLE tmp_kept AS
SELECT a.activity_id, a.assay_id, a.doc_id, m.activity_molecule_id, at.activity_target_id
FROM tmp_activities a
JOIN tmp_assay_targets at ON at.assay_id = a.assay_id AND at.activity_target_id IS NOT NULL
JOIN tmp_standardized std ON std.source_id = a.molregno::text AND std.inchikey IS NOT NULL
JOIN {C}.activity_molecules m
  ON m.registration_hash = std.registration_hash AND m.source = '{SOURCE}'
"""

FILL = [
    f"""
    INSERT INTO {C}.activity_molecule_sources
        (activity_molecule_source_id, source, chembl_molregno, chembl_id, activity_molecule_id)
    SELECT row_number() OVER (ORDER BY t.source_id::bigint), '{SOURCE}', t.source_id::bigint,
           t.label, m.activity_molecule_id
    FROM tmp_standardized t
    JOIN {C}.activity_molecules m
      ON m.registration_hash = t.registration_hash AND m.source = t.source
    WHERE t.source = '{SOURCE}'
    """,
    f"""
    INSERT INTO {C}.activity_chembl_molecules
        (activity_chembl_molecule_id, chembl_molregno, chembl_id, pref_name,
         parent_molregno, molecule_type, max_phase, full_mwt, smiles, inchikey)
    SELECT row_number() OVER (ORDER BY f.molregno), f.molregno, f.chembl_id, f.pref_name,
           f.parent_molregno, f.molecule_type, f.max_phase, f.full_mwt, f.canonical_smiles,
           f.standard_inchi_key
    FROM tmp_chembl_molecules f
    WHERE coalesce(f.parent_molregno, f.molregno) IN (
        SELECT coalesce(k.parent_molregno, k.molregno)
        FROM tmp_chembl_molecules k
        JOIN {C}.activity_molecule_sources s ON s.chembl_molregno = k.molregno)
    """,
    f"""
    INSERT INTO {C}.activity_molecule_names
        (activity_molecule_name_id, activity_chembl_molecule_id, name, name_type)
    SELECT row_number() OVER (ORDER BY c.activity_chembl_molecule_id, n.name_type, n.name),
           c.activity_chembl_molecule_id, n.name, n.name_type
    FROM tmp_molecule_names n
    JOIN {C}.activity_chembl_molecules c ON c.chembl_molregno = n.molregno
    """,
    KEPT,
    "ANALYZE tmp_kept",
    pdbbind.KEPT,
    "ANALYZE tmp_pdbbind_kept",
    bindingdb.KEPT,
    "ANALYZE tmp_bindingdb_kept",
    f"""
    INSERT INTO {C}.activity_targets
        (activity_target_id, source, chembl_tid, chembl_id, chembl_variant_id, mutation, name,
         variant_number, pref_name, target_type, organism, tax_id, n_sequences,
         sequence_set_md5)
    SELECT activity_target_id, source, tid, chembl_id, variant_id, mutation, name,
           variant_number, pref_name, target_type, organism, tax_id, n_sequences,
           sequence_set_md5
    FROM tmp_targets
    WHERE activity_target_id IN (
        SELECT activity_target_id FROM tmp_kept
        UNION
        SELECT activity_target_id FROM tmp_pdbbind_kept
        UNION
        SELECT activity_target_id FROM tmp_bindingdb_kept
    )
    """,
    f"""
    INSERT INTO {C}.activity_sequences (activity_sequence_id, sequence, length, sequence_md5)
    SELECT row_number() OVER (ORDER BY sequence_md5), min(sequence), length(min(sequence)),
           sequence_md5
    FROM tmp_target_sequences
    WHERE activity_target_id IN (SELECT activity_target_id FROM {C}.activity_targets)
    GROUP BY sequence_md5
    """,
    f"""
    INSERT INTO {C}.activity_target_sequences
        (activity_target_id, activity_sequence_id, chembl_component_id, accession, is_variant)
    SELECT ts.activity_target_id, s.activity_sequence_id, ts.component_id, ts.accession,
           ts.is_variant
    FROM tmp_target_sequences ts
    JOIN {C}.activity_sequences s ON s.sequence_md5 = ts.sequence_md5
    WHERE ts.activity_target_id IN (SELECT activity_target_id FROM {C}.activity_targets)
    """,
    f"""
    INSERT INTO {C}.activity_documents
        (activity_document_id, chembl_doc_id, chembl_id, doc_type, journal, year, volume, issue,
         first_page, last_page, title, authors, abstract, doi, pubmed_id, patent_id, src_id,
         src_short_name)
    SELECT row_number() OVER (ORDER BY d.doc_id), d.doc_id, d.chembl_id, d.doc_type, d.journal,
           d.year, d.volume, d.issue, d.first_page, d.last_page, d.title, d.authors, d.abstract,
           d.doi, d.pubmed_id, d.patent_id, d.src_id, d.src_short_name
    FROM tmp_documents d
    -- One IN over a UNION, not "IN (...) OR IN (...)": an OR of two subqueries
    -- cannot become a hash join and scans tmp_kept (millions of rows) per document.
    WHERE d.doc_id IN (
        SELECT doc_id FROM tmp_kept
        UNION
        SELECT s.doc_id FROM tmp_assays s WHERE s.assay_id IN (SELECT assay_id FROM tmp_kept)
    )
    """,
    f"""
    INSERT INTO {C}.activity_assays
        (activity_assay_id, chembl_assay_id, chembl_id, activity_document_id,
         activity_target_id, description, assay_type,
         assay_type_description, assay_test_type, assay_category, assay_organism, assay_tax_id,
         assay_strain, assay_tissue, assay_cell_type, assay_subcellular_fraction, bao_format,
         bao_format_label, confidence_score, confidence_description, relationship_type,
         relationship_description, chembl_tid, chembl_variant_id, chembl_cell_id,
         chembl_tissue_id, src_id, src_short_name, src_assay_id, assay_group, aidx)
    SELECT row_number() OVER (ORDER BY s.assay_id), s.assay_id, s.chembl_id,
           d.activity_document_id, at.activity_target_id,
           s.description, s.assay_type, s.assay_type_description, s.assay_test_type,
           s.assay_category, s.assay_organism, s.assay_tax_id, s.assay_strain, s.assay_tissue,
           s.assay_cell_type, s.assay_subcellular_fraction, s.bao_format, s.bao_format_label,
           s.confidence_score, s.confidence_description, s.relationship_type,
           s.relationship_description, s.tid, s.variant_id, s.cell_id, s.tissue_id, s.src_id,
           s.src_short_name, s.src_assay_id, s.assay_group, s.aidx
    FROM tmp_assays s
    JOIN tmp_assay_targets at ON at.assay_id = s.assay_id
    LEFT JOIN {C}.activity_documents d ON d.chembl_doc_id = s.doc_id
    WHERE s.assay_id IN (SELECT assay_id FROM tmp_kept)
    """,
    f"""
    INSERT INTO {C}.activity_entries
        (activity_entry_id, chembl_activity_id, activity_molecule_id, activity_target_id)
    SELECT row_number() OVER (ORDER BY k.activity_id), k.activity_id, k.activity_molecule_id,
           k.activity_target_id
    FROM tmp_kept k
    """,
    f"""
    INSERT INTO {C}.activity_entry_details
        (activity_entry_id, activity_assay_id, activity_document_id, chembl_molregno,
         chembl_record_id, type, relation,
         value, upper_value, units, text_value, standard_type, standard_relation,
         standard_value, standard_upper_value, standard_units, standard_text_value,
         standard_flag, pchembl_value, uo_units, qudt_units, bao_endpoint, activity_comment,
         data_validity_comment, data_validity_description, potential_duplicate, action_type,
         modality, toid, src_id)
    SELECT e.activity_entry_id, s.activity_assay_id, d.activity_document_id, a.molregno,
           a.record_id, a.type, a.relation, a.value,
           a.upper_value, a.units, a.text_value, a.standard_type, a.standard_relation,
           a.standard_value, a.standard_upper_value, a.standard_units, a.standard_text_value,
           a.standard_flag, a.pchembl_value, a.uo_units, a.qudt_units, a.bao_endpoint,
           a.activity_comment, a.data_validity_comment, a.data_validity_description,
           a.potential_duplicate, a.action_type, a.modality, a.toid, a.src_id
    FROM {C}.activity_entries e
    JOIN tmp_activities a ON a.activity_id = e.chembl_activity_id
    JOIN {C}.activity_assays s ON s.chembl_assay_id = a.assay_id
    LEFT JOIN {C}.activity_documents d ON d.chembl_doc_id = a.doc_id
    """,
    # PDBbind's molecule sources, entries, and details, numbered after ChEMBL's (D17).
    *pdbbind.FILL,
    # BindingDB's, numbered after PDBbind's (D18).
    *bindingdb.FILL,
]


def _sample_filter(column: str, sample: int | None, extra: str, extras: SampleExtras) -> str:
    if not sample:
        return ""
    condition = extras.condition("COALESCE(pcs.standard_inchi_key, cs.standard_inchi_key)", sample)
    assays = EXTRA_ASSAYS.format(targets=SampleExtras.sql_list(extras.chembl_targets))
    return SAMPLE_FILTER.format(
        column=column, condition=condition, extra=extra.format(assays=assays)
    )


def _stage(
    chembl: Connection,
    conn: Connection,
    *,
    workers: int,
    sample: int | None,
    max_tautomers: int,
    extras: SampleExtras,
    with_pdbbind: bool,
    with_bindingdb: bool = False,
) -> tuple[pdbbind.PdbbindStage | None, bindingdb.BindingdbStage | None]:
    """Copy everything the build needs from ChEMBL (PDBbind, BindingDB) into temp tables."""
    definitions = read_targets(chembl)
    logger.info("Defined %d targets with protein sequences", len(definitions))
    for statement in TARGETS_DDL.split(";"):
        conn.execute(text(statement))
    copy_rows(
        conn,
        "tmp_targets",
        ("activity_target_id", "tid", "variant_id", "chembl_id", "mutation", "pref_name",
         "target_type",
         "organism", "tax_id", "n_sequences", "name", "variant_number"),
        _target_rows(definitions),
    )  # fmt: skip
    copy_rows(
        conn,
        "tmp_target_variants",
        ("tid", "variant_id", "activity_target_id"),
        _target_variant_rows(definitions),
    )
    copy_rows(
        conn,
        "tmp_target_sequences",
        (
            "activity_target_id",
            "sequence_md5",
            "sequence",
            "component_id",
            "accession",
            "is_variant",
        ),
        _target_sequence_rows(definitions),
    )
    conn.commit()
    staged = None
    if with_pdbbind:
        # After ChEMBL's targets: PDBbind's are numbered after them.
        staged = pdbbind.stage(conn, sample=sample, extras=extras)
    else:
        pdbbind.create_empty(conn)
        conn.commit()
    staged_bindingdb = None
    if with_bindingdb:
        # After PDBbind's targets: BindingDB's are numbered after them.
        staged_bindingdb = bindingdb.stage(conn, sample=sample, extras=extras)
    else:
        bindingdb.create_empty(conn)
        conn.commit()

    for ddl, query, table in (
        (ASSAYS_DDL, ASSAYS_QUERY, "tmp_assays"),
        (DOCUMENTS_DDL, DOCUMENTS_QUERY, "tmp_documents"),
        (FAMILY_DDL, FAMILY_QUERY, "tmp_chembl_molecules"),
        (NAMES_DDL, NAMES_QUERY, "tmp_molecule_names"),
        (
            ACTIVITIES_DDL,
            ACTIVITIES_QUERY.replace(
                "/*SAMPLE*/", _sample_filter("a.molregno", sample, EXTRA_ACTIVITIES, extras)
            ),
            "tmp_activities",
        ),
    ):
        logger.info("Copying %s from ChEMBL", table)
        conn.execute(text(ddl))
        transfer(chembl, query, conn, table)
        conn.commit()
    conn.execute(text("CREATE INDEX ON tmp_activities (activity_id)"))
    for table in (
        "tmp_targets",
        "tmp_target_sequences",
        "tmp_assays",
        "tmp_documents",
        "tmp_chembl_molecules",
    ):
        conn.execute(text(f"ANALYZE {table}"))
    conn.execute(text("ANALYZE tmp_activities"))
    conn.commit()

    logger.info("Standardizing ChEMBL compounds (%d workers)", workers)
    rows = chembl.execution_options(stream_results=True, yield_per=5_000).execute(
        text(
            MOLECULES_QUERY.replace(
                "/*SAMPLE*/", _sample_filter("cs.molregno", sample, EXTRA_MOLECULES, extras)
            )
        )
    )
    records = (
        (str(molregno), chembl_id, chembl_kind(chirality), smiles)
        for molregno, chembl_id, smiles, chirality in rows
    )
    standardize_into_temp(
        conn,
        chain(
            records,
            staged.records if staged else (),
            staged_bindingdb.records if staged_bindingdb else (),
        ),
        workers=workers,
        max_tautomers=max_tautomers,
        default_source=SOURCE,
    )
    return staged, staged_bindingdb


def build_activity(
    database_url: str,
    chembl_url: str,
    data_dir: Path,
    *,
    workers: int | None = None,
    sample: int | None = None,
    max_tautomers: int | None = None,
    extras: SampleExtras | None = None,
    data_release: str | None = None,
    include_pdbbind: bool = True,
    include_bindingdb: bool = True,
) -> BuildResult:
    """Rebuild the activity tables of ``core`` from the ChEMBL database at ``chembl_url``.

    PDBbind's activities are included if ``pdbbind_staging`` is loaded and
    ``include_pdbbind`` is true (D17), BindingDB's likewise (D18).

    With ``sample``, the activities on the targets of ``extras`` (default: the
    packaged ``sample_extras.toml``) and the PDBbind rows of its PDB entries
    are included as well.

    ``sample`` keeps only the compounds in one of ``sample`` buckets (decision D14);
    ``max_tautomers`` limits the canonical-tautomer search (D13; default
    ``DEFAULT_MAX_TAUTOMERS``).
    """
    workers = workers or default_workers()
    max_tautomers = max_tautomers or DEFAULT_MAX_TAUTOMERS
    if sample and extras is None:
        extras = SampleExtras.load()
    extras = extras or SampleExtras()
    result = BuildResult(SIDE)
    engine = make_engine(database_url)
    chembl_engine = make_engine(chembl_url)
    try:
        with engine.connect() as conn, chembl_engine.connect() as chembl:
            require_core_tables(conn, (*TABLES, "build_info"))
            # Large hash joins over ~10M activities; the server default is sized for queries.
            conn.execute(text(f"SET work_mem = '{WORK_MEM}'"))
            # The version table also lists BAO, RDKit, ... versions; pick the release row.
            version = chembl.execute(text(VERSION_QUERY)).scalars().first()
            with_pdbbind = include_pdbbind and pdbbind.pdbbind_loaded(conn)
            with_bindingdb = include_bindingdb and bindingdb.bindingdb_loaded(conn)
            pdb_release = (
                conn.execute(
                    text(f"SELECT value FROM {PDB_STAGING_SCHEMA}.load_info WHERE key = 'release'")
                ).scalar()
                if with_pdbbind
                else None
            )
            # The sample filter's OR of two IN subqueries needs hashed subplans, i.e. memory.
            chembl.execute(text(f"SET work_mem = '{WORK_MEM}'"))
            staged, staged_bindingdb = _stage(
                chembl,
                conn,
                workers=workers,
                sample=sample,
                max_tautomers=max_tautomers,
                extras=extras,
                with_pdbbind=with_pdbbind,
                with_bindingdb=with_bindingdb,
            )
            chembl.rollback()  # read-only; end its snapshot before the long final step

            conn.execute(text(ASSAY_TARGETS))
            conn.execute(text("ANALYZE tmp_assay_targets"))
            conn.commit()

            # The rebuild proper: one transaction.
            # CASCADE also empties derived.molecule_links, whose keys are now stale.
            conn.execute(text(f"TRUNCATE {', '.join(f'{C}.{t}' for t in TABLES)} CASCADE"))
            insert_molecules(conn, SIDE, by_source=True)
            for statement in FILL:
                started = time.monotonic()
                conn.execute(text(statement))
                logger.info(
                    "%s (%.0f s)", " ".join(statement.split()[:4]), time.monotonic() - started
                )
            report_dir = data_dir / "builds" / SIDE
            molecule_reports(conn, SIDE, report_dir, result, by_source=True)
            pdbbind_counts: dict[str, int] = {}
            if staged is not None:
                pdbbind_counts, paths = pdbbind.reports(conn, report_dir)
                result.reports.update(paths)
            bindingdb_counts: dict[str, int] = {}
            if staged_bindingdb is not None:
                bindingdb_counts, paths = bindingdb.reports(conn, report_dir)
                result.reports.update(paths)
            dropped = conn.execute(
                text(
                    "SELECT (SELECT COUNT(*) FROM tmp_activities) - (SELECT COUNT(*) FROM tmp_kept)"
                )
            ).scalar_one()
            public = public_ids.allocate(conn, SIDE)
            result.counts = table_counts(conn, TABLES)
            result.counts["activities_without_linkable_molecule"] = dropped
            if staged is not None:
                result.counts.update(source_counts(conn, pdbbind.SOURCE))
                result.counts["pdbbind_lines"] = staged.n_lines
                result.counts.update(pdbbind_counts)
            if staged_bindingdb is not None:
                result.counts.update(source_counts(conn, bindingdb.SOURCE))
                result.counts.update(staged_bindingdb.counts)
                result.counts.update(bindingdb_counts)
            record_build_info(
                conn,
                SIDE,
                {
                    "chembl_version": version,
                    "chembl_excluded_sources": ",".join(
                        f"{src_id}:{name}" for src_id, name in EXCLUDED_SOURCES.items()
                    ),
                    "pdbbind_release": staged.release if staged else "none",
                    "bindingdb_release": (staged_bindingdb.release if staged_bindingdb else "none"),
                    **({"pdb_release": pdb_release} if staged else {}),
                    "sample": sample_label(sample),
                    "data_release": data_release or default_data_release(),
                    "max_tautomers": max_tautomers,
                    **({"sample_extras": extras.label()} if sample else {}),
                    **{f"n_{t}": n for t, n in result.counts.items()},
                    "duplicate_molecules": result.duplicate_molecules,
                    "merged_different_inchikeys": result.merged_different_inchikeys,
                    "merged_molecules": result.merged_molecules,
                    "standardization_failures": result.standardization_failures,
                    "representation_failures": result.representation_failures,
                    "excluded_molecules": result.excluded_molecules,
                    "counterion_parts": result.counterion_parts,
                    "unwanted_parts": result.unwanted_parts,
                    **public.info(),
                },
            )
            conn.commit()
            analyze(conn, TABLES)
    finally:
        engine.dispose()
        chembl_engine.dispose()
    logger.info(
        "Activity tables built from %s%s",
        version,
        f" and PDBbind {staged.release}" if staged else "",
    )
    if staged_bindingdb:
        logger.info("... and BindingDB %s", staged_bindingdb.release)
    return result


#: Activity-side tables with a ``source`` column (D17).
SOURCE_TABLES = ("activity_molecules", "activity_targets", "activity_entries")


def source_counts(conn: Connection, source: str) -> dict[str, int]:
    """Rows of ``source`` in the tables with a ``source`` column, as ``<source>_<table>``."""
    return {
        f"{source}_{table}": conn.execute(
            text(f"SELECT COUNT(*) FROM {C}.{table} WHERE source = :s"), {"s": source}
        ).scalar_one()
        for table in SOURCE_TABLES
    }
