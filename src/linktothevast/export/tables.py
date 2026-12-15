"""What the file exports contain: tables, columns, the PDBbind rule, and the README.

Pure definitions, no database I/O (``export/write.py`` runs them), so the column lists, the
PDBbind filter and the generated README can be unit tested.

Two variants of one release (decision D22):

- **public**: no PDBbind activity, and nothing that exists only because of PDBbind. PDBbind
  may not be redistributed. The rule is applied once, to the entry links (``link_filter``);
  the lookup tables then hold only what the exported rows reference, and drop PDBbind's
  source rows (``source_filter``).
- **internal**: also the PDBbind activities. For the owner's group only, never published.

The structure–target table is the same in both: PDBbind's "targets" are the complexes' own
sequences, which say nothing a PDB chain does not.
"""

from __future__ import annotations

from dataclasses import dataclass

#: Arrow type names (``write.ARROW_TYPES``) for the PostgreSQL casts used below.
PG_TYPES = {"string": "text", "int64": "bigint", "float64": "float8", "bool": "boolean"}

#: The manuscript's high-quality links (``paper/analysis/validation.py``, ``HQ``).
HIGH_QUALITY = """coalesce(
    d.molecule_link_type_id <= 3 AND d.identity >= 95 AND NOT d.has_site_mutation
    AND d.site_coverage = 1 AND x.pchembl_value IS NOT NULL
    AND (d.activity_source <> 'chembl'
         OR (aa.confidence_score >= 8 AND x.data_validity_comment IS NULL)), false)"""

HIGH_QUALITY_TEXT = (
    "molecule link level 1–3 (identical, processed_identical, stereo_subset), sequence "
    "identity ≥ 95 %, no binding-site mutation, site coverage 1, a pChEMBL value, and for "
    "ChEMBL a confidence score ≥ 8 without a data-validity comment"
)

#: Target sources of the structure–target table (PDBbind's are the complexes themselves).
TARGET_SOURCES = ("chembl", "bindingdb")


@dataclass(frozen=True)
class Column:
    name: str
    type: str  # string | int64 | float64 | bool
    sql: str
    description: str

    def select(self) -> str:
        return f"({self.sql})::{PG_TYPES[self.type]} AS {self.name}"


@dataclass(frozen=True)
class Table:
    name: str
    title: str
    grain: str
    description: str
    columns: tuple[Column, ...]
    from_sql: str  # FROM … WHERE …, with {link_filter} / {source_filter} placeholders
    order_by: str

    def query(self, *, with_pdbbind: bool) -> str:
        """The SELECT for a variant: the placeholders ``{link_filter}`` (entry links,
        alias ``d``), ``{source_filter}`` (alias ``s``) and ``{source_filter_a}`` (alias
        ``a``) are filled in, anywhere in the statement."""
        select = ",\n  ".join(c.select() for c in self.columns)
        sql = f"SELECT\n  {select}\n{self.from_sql}\nORDER BY {self.order_by}"
        for placeholder, value in (
            ("{link_filter}", link_filter(with_pdbbind)),
            ("{source_filter}", source_filter(with_pdbbind)),
            ("{source_filter_a}", source_filter(with_pdbbind, "a")),
        ):
            sql = sql.replace(placeholder, value)
        return sql


def link_filter(with_pdbbind: bool, alias: str = "d") -> str:
    """Which entry links a variant exports (on ``derived.entry_link_details``)."""
    return "true" if with_pdbbind else f"{alias}.activity_source <> 'pdbbind'"


def source_filter(with_pdbbind: bool, alias: str = "s") -> str:
    """Which source rows a variant exports in the lookup tables (``source`` column)."""
    return "true" if with_pdbbind else f"{alias}.source <> 'pdbbind'"


def variant_name(with_pdbbind: bool) -> str:
    return "internal-with-pdbbind" if with_pdbbind else "public"


def directory_name(release: str, *, with_pdbbind: bool, sample: bool) -> str:
    """``linktothevast_2026.12_public`` / ``…_internal-with-pdbbind`` (``_sample`` for D14)."""
    name = f"linktothevast_{release}_{variant_name(with_pdbbind)}"
    return f"{name}_sample" if sample else name


def setup_statements(with_pdbbind: bool) -> list[str]:
    """Session temp tables the queries join (one connection, one transaction)."""
    links = link_filter(with_pdbbind)
    sources = ", ".join(f"'{s}'" for s in TARGET_SOURCES)
    return [
        "SET LOCAL work_mem = '512MB'",
        # The exported entry links; everything the lookup tables hold is referenced from here
        # or from the structure–target table.
        f"""CREATE TEMP TABLE x_links ON COMMIT DROP AS
            SELECT d.entry_link_id, d.structure_molecule_id, d.activity_molecule_id,
                   d.structure_target_id, d.activity_target_id, d.activity_entry_id
            FROM derived.entry_link_details d WHERE {links}""",
        """CREATE TEMP TABLE x_target_uniprot ON COMMIT DROP AS
            SELECT activity_target_id,
                   string_agg(DISTINCT accession, ' ' ORDER BY accession) AS uniprot
            FROM core.activity_target_sequences WHERE accession IS NOT NULL GROUP BY 1""",
        """CREATE TEMP TABLE x_chain_uniprot ON COMMIT DROP AS
            SELECT entry_id, auth_asym_id,
                   string_agg(DISTINCT accession, ' ' ORDER BY accession) AS uniprot
            FROM pdb_staging.sifts_chain_uniprot GROUP BY 1, 2""",
        # UniProt of the protein chains a ligand copy touches (RCSB's neighbours).
        """CREATE TEMP TABLE x_copy_uniprot ON COMMIT DROP AS
            SELECT li.structure_ligand_instance_id,
                   string_agg(DISTINCT su.accession, ' ' ORDER BY su.accession) AS uniprot
            FROM core.structure_ligand_instances li
            JOIN pdb_staging.ligand_chain_contacts cc
              ON cc.entry_id = li.pdb_id AND cc.ligand_asym_id = li.asym_id
             AND cc.target_kind = 'polymer'
            JOIN pdb_staging.sifts_chain_uniprot su
              ON su.entry_id = cc.entry_id AND su.auth_asym_id = cc.target_auth_asym_id
            GROUP BY 1""",
        # One structure target per PDB entry: all its protein chains (D1), for every PDB
        # entry with a protein chain (D23).
        """CREATE TEMP TABLE x_entry_target ON COMMIT DROP AS
            SELECT pdb_id, structure_target_id, n_structure_entries
            FROM core.structure_pdb_entries""",
        f"""CREATE TEMP TABLE x_entry_target_links ON COMMIT DROP AS
            SELECT pdb_id, activity_target_id, count(*) AS n,
                   count(*) FILTER (WHERE molecule_link_type_id <= 4) AS n_levels_1_4,
                   count(*) FILTER (WHERE is_best_link) AS n_best
            FROM derived.entry_link_details d WHERE {link_filter(False)} GROUP BY 1, 2""",
        f"""CREATE TEMP TABLE x_chain_links ON COMMIT DROP AS
            SELECT DISTINCT c.pdb_id, t.activity_target_id
            FROM derived.sequence_matches m
            JOIN core.structure_chains c ON c.structure_sequence_id = m.structure_sequence_id
            JOIN core.activity_target_sequences ats
              ON ats.activity_sequence_id = m.activity_sequence_id
            JOIN core.activity_targets t ON t.activity_target_id = ats.activity_target_id
            WHERE m.is_linked AND t.source IN ({sources})""",
        f"""CREATE TEMP TABLE x_vastmol ON COMMIT DROP AS
            SELECT sm.public_molecule_id FROM core.structure_molecules sm
            WHERE sm.structure_molecule_id IN (SELECT structure_molecule_id FROM x_links)
            UNION
            SELECT am.public_molecule_id FROM core.activity_molecules am
            WHERE am.activity_molecule_id IN (SELECT activity_molecule_id FROM x_links)
              AND {source_filter(with_pdbbind, "am")}""",
        """CREATE TEMP TABLE x_vasttar ON COMMIT DROP AS
            SELECT st.public_target_id FROM core.structure_targets st
            WHERE st.structure_target_id IN (SELECT structure_target_id FROM x_links)
               OR st.structure_target_id IN (
                    SELECT et.structure_target_id FROM x_entry_target et
                    WHERE et.pdb_id IN (SELECT pdb_id FROM x_chain_links))
            UNION
            SELECT t.public_target_id FROM core.activity_targets t
            WHERE t.activity_target_id IN (SELECT activity_target_id FROM x_links)
               OR t.activity_target_id IN (SELECT activity_target_id FROM x_chain_links)""",
        """CREATE TEMP TABLE x_documents ON COMMIT DROP AS
            SELECT DISTINCT x.activity_document_id FROM core.activity_entry_details x
            WHERE x.activity_entry_id IN (SELECT activity_entry_id FROM x_links)
              AND x.activity_document_id IS NOT NULL""",
        "ANALYZE x_links",
        "ANALYZE x_target_uniprot",
        "ANALYZE x_chain_uniprot",
        "ANALYZE x_copy_uniprot",
        "ANALYZE x_entry_target",
        "ANALYZE x_entry_target_links",
    ]


def _c(name: str, type_: str, sql: str, description: str) -> Column:
    return Column(name, type_, sql, description)


DOCUMENT_KEY = """CASE WHEN doc.chembl_id IS NOT NULL THEN doc.chembl_id
     WHEN doc.bindingdb_entry_doi IS NOT NULL THEN 'BindingDB:' || doc.bindingdb_entry_doi END"""

LIGAND_ACTIVITIES = Table(
    name="ligand_activities",
    title="Activities of linked protein–ligand complexes",
    grain="one row per ligand copy in a PDB entry and linked activity (entry link)",
    description=(
        "Every activity linked to a ligand copy of a PDB entry: the molecules are linked "
        "(`molecule_link_type`, levels 1–6) and the measured protein matches a protein chain "
        "the copy touches (sequence identity ≥ 90 % over ≥ 70 % of the shorter sequence). "
        "Scaffold (level 5) and similarity links (level 6, Tanimoto ≥ 0.5) are included; "
        "filter on `molecule_link_level <= 4` for same-compound links, on `is_high_quality`, "
        "or on `tanimoto` for a stricter similarity. A PDB entry with several copies of a "
        "ligand has one row per copy."
    ),
    columns=(
        # --- structure (PDB)
        _c("pdb_id", "string", "d.pdb_id", "PDB entry ID."),
        _c("ligand_code", "string", "trim(d.comp_id)", "CCD code of the ligand."),
        _c("ligand_asym_id", "string", "d.ligand_asym_id", "Label chain ID of the ligand copy."),
        _c(
            "ligand_auth_asym_id",
            "string",
            "d.ligand_auth_asym_id",
            "Author chain ID of the ligand copy.",
        ),
        _c(
            "ligand_auth_seq_id",
            "string",
            "d.ligand_auth_seq_id",
            "Author residue number of the ligand copy.",
        ),
        _c(
            "ligand_is_subject_of_investigation",
            "bool",
            "d.is_subject_of_investigation",
            "The depositors marked the ligand as the subject of investigation.",
        ),
        _c(
            "ligand_is_covalent",
            "bool",
            "d.is_covalent",
            "The ligand copy is covalently bound to the polymer.",
        ),
        _c(
            "structure_vastmol",
            "string",
            "'VASTMOL' || sm.public_molecule_id",
            "Public molecule ID of the ligand (the standardized CCD component); see `molecules`.",
        ),
        _c("structure_inchikey", "string", "sm.inchikey", "InChIKey of the ligand."),
        _c("experimental_method", "string", "pe.experimental_method", "Method of the PDB entry."),
        _c("resolution", "float64", "pe.resolution", "Resolution in Å (empty if none)."),
        _c(
            "release_date",
            "string",
            "left(pe.initial_release_date::text, 10)",
            "Initial release date of the PDB entry (YYYY-MM-DD).",
        ),
        _c(
            "structure_vasttar",
            "string",
            "'VASTTAR' || st.public_target_id",
            "Public target ID of the PDB entry's protein chains (one sequence set per entry); "
            "see `target_sequences`.",
        ),
        _c(
            "structure_uniprot",
            "string",
            "cu.uniprot",
            "UniProt accessions (SIFTS) of the protein chains the ligand copy touches, "
            "space-separated.",
        ),
        # --- activity
        _c(
            "activity_source",
            "string",
            "d.activity_source",
            "Source of the activity: chembl, bindingdb (or pdbbind, internal variant only).",
        ),
        _c(
            "vastact",
            "string",
            "'VASTACT' || ae.public_activity_id",
            "Public activity ID (stable across releases).",
        ),
        _c("chembl_activity_id", "int64", "ae.chembl_activity_id", "ChEMBL activity ID."),
        _c(
            "bindingdb_reactant_set_id",
            "int64",
            "ae.bindingdb_reactant_set_id",
            "BindingDB reactant set ID.",
        ),
        _c(
            "pdbbind_pdb_id",
            "string",
            "ae.pdbbind_pdb_id",
            "PDBbind complex the value was curated for; it can differ from `pdb_id`, because "
            "a value also links to other complexes (empty in the public variant).",
        ),
        _c(
            "activity_vastmol",
            "string",
            "'VASTMOL' || am.public_molecule_id",
            "Public molecule ID of the measured compound (whole compound, salts included).",
        ),
        _c("activity_inchikey", "string", "am.inchikey", "InChIKey of the measured compound."),
        _c("molecule_chembl_id", "string", "ms.chembl_id", "ChEMBL ID of the measured compound."),
        _c(
            "bindingdb_monomer_id",
            "int64",
            "x.bindingdb_monomer_id",
            "BindingDB monomer ID of the measured compound.",
        ),
        _c("standard_type", "string", "x.standard_type", "Activity type (IC50, Ki, Kd, …)."),
        _c("standard_relation", "string", "x.standard_relation", "Relation (=, <, >, …)."),
        _c("standard_value", "float64", "x.standard_value", "Standardized value."),
        _c("standard_units", "string", "x.standard_units", "Units of the standardized value."),
        _c(
            "pchembl_value",
            "float64",
            "x.pchembl_value",
            "−log10 of the molar value, for exact (=) potency values (ChEMBL's definition).",
        ),
        _c("activity_comment", "string", "x.activity_comment", "Comment of the source."),
        _c(
            "data_validity_comment",
            "string",
            "x.data_validity_comment",
            "ChEMBL's data-validity comment (e.g. outside typical range).",
        ),
        _c(
            "potential_duplicate",
            "bool",
            "x.potential_duplicate::int = 1",
            "ChEMBL flags the value as a potential duplicate of another publication.",
        ),
        _c("assay_chembl_id", "string", "aa.chembl_id", "ChEMBL assay ID."),
        _c("assay_type", "string", "aa.assay_type", "Assay type (B binding, F functional, …)."),
        _c("assay_description", "string", "aa.description", "Assay description."),
        _c("assay_organism", "string", "aa.assay_organism", "Organism of the assay."),
        _c(
            "confidence_score",
            "int64",
            "aa.confidence_score",
            "ChEMBL's target confidence score of the assay (9: single protein, directly).",
        ),
        _c(
            "document_key",
            "string",
            DOCUMENT_KEY,
            "Document of the value: a ChEMBL document ID, or BindingDB:<entry DOI>; see "
            "`documents`.",
        ),
        _c("doi", "string", "doc.doi", "DOI of the publication."),
        _c("pubmed_id", "int64", "doc.pubmed_id", "PubMed ID of the publication."),
        _c("patent_id", "string", "doc.patent_id", "Patent number."),
        _c("year", "int64", "doc.year", "Publication year."),
        # --- activity target
        _c(
            "activity_vasttar",
            "string",
            "'VASTTAR' || t.public_target_id",
            "Public target ID of the measured protein (sequence set); see `target_sequences`.",
        ),
        _c("target_chembl_id", "string", "t.chembl_id", "ChEMBL target ID."),
        _c(
            "target_name",
            "string",
            "coalesce(t.pref_name, t.name)",
            "Target name (ChEMBL preferred name, or BindingDB's name).",
        ),
        _c("target_type", "string", "t.target_type", "Target type (SINGLE PROTEIN, …)."),
        _c("target_organism", "string", "t.organism", "Organism of the target."),
        _c("target_tax_id", "int64", "t.tax_id", "NCBI taxonomy ID of the target."),
        _c(
            "target_variant",
            "string",
            "t.mutation",
            "Mutations of a variant target (e.g. T315I); empty for the canonical sequence.",
        ),
        _c(
            "target_uniprot",
            "string",
            "tu.uniprot",
            "UniProt accessions of the target's components, space-separated.",
        ),
        # --- the link
        _c(
            "molecule_link_level",
            "int64",
            "d.molecule_link_type_id",
            "1 identical, 2 processed_identical, 3 stereo_subset, 4 stereo_different, 5 scaffold, "
            "6 similar.",
        ),
        _c("molecule_link_type", "string", "lt.name", "Name of the molecule link level."),
        _c(
            "subset_direction",
            "string",
            "d.subset_direction",
            "For stereo_subset: which side is the less defined one.",
        ),
        _c("same_inchi", "bool", "d.same_inchi", "Both molecules have the same standard InChI."),
        _c(
            "tanimoto",
            "float64",
            "d.tanimoto",
            "Tanimoto coefficient of the compared parts (Morgan radius 2, 2048 bits, "
            "stereo-free): 1 at levels 1–4, at least 0.5 at level 6.",
        ),
        _c(
            "identity",
            "float64",
            "d.identity",
            "Sequence identity (%) between the measured protein and the touched chains.",
        ),
        _c(
            "shorter_coverage",
            "float64",
            "d.shorter_coverage",
            "Alignment coverage (%) of the shorter sequence.",
        ),
        _c("evalue", "float64", "d.evalue", "BLAST E-value (the weakest of the compared pairs)."),
        _c("bit_score", "float64", "d.bit_score", "BLAST bit score (summed over compared pairs)."),
        _c(
            "best_pair_identity",
            "float64",
            "d.best_pair_identity",
            "Identity (%) of the strongest single sequence pair.",
        ),
        _c(
            "compared_pairs",
            "string",
            "d.compared_pairs",
            "Compared chain–sequence pairs with their identity.",
        ),
        _c(
            "n_contact_chains",
            "int64",
            "d.n_contact_chains",
            "Protein chains the ligand copy touches.",
        ),
        _c(
            "n_compared_chains",
            "int64",
            "d.n_compared_chains",
            "Touched chains compared with the measured protein.",
        ),
        _c(
            "n_matched_activity_sequences",
            "int64",
            "d.n_matched_activity_sequences",
            "Sequences of the measured target that matched a chain.",
        ),
        _c(
            "n_activity_sequences",
            "int64",
            "d.n_activity_sequences",
            "Sequences of the measured target (several for complexes).",
        ),
        _c(
            "n_site_residues",
            "int64",
            "d.n_site_residues",
            "Binding-site residues (protein residues within ~5 Å of the ligand copy).",
        ),
        _c(
            "n_site_identical",
            "int64",
            "d.n_site_identical",
            "Site residues identical in the measured protein.",
        ),
        _c(
            "n_site_substituted",
            "int64",
            "d.n_site_substituted",
            "Site residues substituted in the measured protein.",
        ),
        _c(
            "n_site_gaps",
            "int64",
            "d.n_site_gaps",
            "Site residues aligned to a gap in the measured protein.",
        ),
        _c(
            "n_site_unaligned",
            "int64",
            "d.n_site_unaligned",
            "Site residues outside the alignment (not compared).",
        ),
        _c(
            "n_site_other_chain_residues",
            "int64",
            "d.n_site_other_chain_residues",
            "Site residues on chains not compared with the measured protein.",
        ),
        _c(
            "site_coverage",
            "float64",
            "d.site_coverage",
            "Share of the site residues that were compared (0–1). 0 means the ligand sits "
            "outside the matched protein (e.g. on a fusion partner).",
        ),
        _c(
            "site_outside_match",
            "bool",
            "d.site_outside_match",
            "Flag: none of the copy's protein site residues lies within the matched protein "
            "(site_coverage 0), e.g. a ligand of the fusion partner; empty without protein "
            "site residues.",
        ),
        _c(
            "has_site_mutation",
            "bool",
            "d.has_site_mutation",
            "A compared site residue differs.",
        ),
        _c(
            "site_mutations",
            "string",
            "d.site_mutations",
            "The differing site residues (chain:wild-type position mutant).",
        ),
        _c(
            "target_rank",
            "int64",
            "d.target_rank",
            "Rank of the link for this ligand copy and source at its best molecule link level "
            "(1 = best; Tanimoto band of 0.1, then target, then Tanimoto); empty at other levels.",
        ),
        _c(
            "level_rank",
            "int64",
            "d.level_rank",
            "The same rank within this link's own molecule link level, for finding the best "
            "link after filtering on the level or on `tanimoto`.",
        ),
        _c(
            "is_best_link",
            "bool",
            "d.is_best_link",
            "The best link for this ligand copy and activity source.",
        ),
        _c(
            "n_best_targets",
            "int64",
            "d.n_best_targets",
            "Targets tied for best for this ligand copy and source.",
        ),
        _c("is_high_quality", "bool", HIGH_QUALITY, f"High-quality link: {HIGH_QUALITY_TEXT}."),
    ),
    from_sql="""FROM derived.entry_link_details d
JOIN derived.molecule_link_types lt ON lt.molecule_link_type_id = d.molecule_link_type_id
JOIN core.structure_molecules sm ON sm.structure_molecule_id = d.structure_molecule_id
JOIN core.structure_targets st ON st.structure_target_id = d.structure_target_id
JOIN core.activity_entries ae ON ae.activity_entry_id = d.activity_entry_id
JOIN core.activity_entry_details x ON x.activity_entry_id = d.activity_entry_id
JOIN core.activity_molecules am ON am.activity_molecule_id = d.activity_molecule_id
JOIN core.activity_targets t ON t.activity_target_id = d.activity_target_id
LEFT JOIN core.activity_assays aa ON aa.activity_assay_id = x.activity_assay_id
LEFT JOIN core.activity_documents doc ON doc.activity_document_id = x.activity_document_id
LEFT JOIN core.activity_molecule_sources ms ON ms.chembl_molregno = x.chembl_molregno
LEFT JOIN pdb_staging.entries pe ON pe.entry_id = d.pdb_id
LEFT JOIN x_target_uniprot tu ON tu.activity_target_id = d.activity_target_id
LEFT JOIN x_copy_uniprot cu ON cu.structure_ligand_instance_id = d.structure_ligand_instance_id
WHERE {link_filter}""",
    order_by="d.pdb_id, d.ligand_asym_id, d.activity_source, ae.public_activity_id, "
    "t.public_target_id",
)

PDB_CHAIN_TARGETS = Table(
    name="pdb_chain_targets",
    title="PDB chains and the activity targets they match",
    grain="one row per PDB protein chain, activity target and matched target sequence",
    description=(
        "Every protein chain of a PDB entry whose sequence matches a ChEMBL or BindingDB "
        "target sequence (identity ≥ 90 % over ≥ 70 % of the shorter sequence, E ≤ 1e-10, "
        "over the chained HSPs), whether or not a ligand of the entry is linked to an "
        "activity on that target (`n_entry_links`). Covers every PDB entry with a protein "
        "chain (D23), also entries without a linkable ligand (`entry_has_ligand`)."
    ),
    columns=(
        _c("pdb_id", "string", "c.pdb_id", "PDB entry ID."),
        _c("asym_id", "string", "c.asym_id", "Label chain ID."),
        _c("auth_asym_id", "string", "c.auth_asym_id", "Author chain ID."),
        _c("entity_id", "string", "c.entity_id", "Entity ID of the chain."),
        _c("chain_description", "string", "sr.description", "Name of the chain's entity."),
        _c("chain_organisms", "string", "c.organisms", "Source organisms of the chain."),
        _c(
            "chain_uniprot",
            "string",
            "cu.uniprot",
            "UniProt accessions of the chain (SIFTS), space-separated.",
        ),
        _c("experimental_method", "string", "pe.experimental_method", "Method of the PDB entry."),
        _c("resolution", "float64", "pe.resolution", "Resolution in Å (empty if none)."),
        _c(
            "release_date",
            "string",
            "left(pe.initial_release_date::text, 10)",
            "Initial release date of the PDB entry (YYYY-MM-DD).",
        ),
        _c(
            "entry_has_ligand",
            "bool",
            "et.n_structure_entries > 0",
            "Whether the PDB entry has a linkable ligand; false for apo structures and entries "
            "with only excluded or unregistrable ligands, which can have no entry links.",
        ),
        _c(
            "structure_vasttar",
            "string",
            "'VASTTAR' || st.public_target_id",
            "Public target ID of the PDB entry's protein chains; see `target_sequences`.",
        ),
        _c(
            "structure_sequence_md5",
            "string",
            "ss.sequence_md5",
            "MD5 of the chain's sequence (SEQRES).",
        ),
        _c("structure_sequence_length", "int64", "ss.length", "Length of the chain's sequence."),
        _c("target_source", "string", "t.source", "Source of the target: chembl or bindingdb."),
        _c(
            "activity_vasttar",
            "string",
            "'VASTTAR' || t.public_target_id",
            "Public target ID of the activity target (sequence set).",
        ),
        _c("target_chembl_id", "string", "t.chembl_id", "ChEMBL target ID."),
        _c(
            "target_name",
            "string",
            "coalesce(t.pref_name, t.name)",
            "Target name (ChEMBL preferred name, or BindingDB's name).",
        ),
        _c("target_type", "string", "t.target_type", "Target type."),
        _c("target_organism", "string", "t.organism", "Organism of the target."),
        _c("target_tax_id", "int64", "t.tax_id", "NCBI taxonomy ID of the target."),
        _c(
            "target_variant",
            "string",
            "t.mutation",
            "Mutations of a variant target; empty for the canonical sequence.",
        ),
        _c(
            "target_n_sequences",
            "int64",
            "t.n_sequences",
            "Sequences of the target (several for complexes).",
        ),
        _c(
            "component_uniprot",
            "string",
            "ats.accession",
            "UniProt accession of the matched target component.",
        ),
        _c(
            "component_is_variant",
            "bool",
            "ats.is_variant",
            "The matched component sequence is a variant.",
        ),
        _c(
            "activity_sequence_md5",
            "string",
            "asq.sequence_md5",
            "MD5 of the matched target sequence.",
        ),
        _c(
            "activity_sequence_length",
            "int64",
            "asq.length",
            "Length of the matched target sequence.",
        ),
        _c("identity", "float64", "m.identity", "Sequence identity (%) over the chained HSPs."),
        _c(
            "shorter_coverage",
            "float64",
            "m.shorter_coverage",
            "Coverage (%) of the shorter sequence by the chained HSPs.",
        ),
        _c(
            "structure_coverage",
            "float64",
            "m.structure_coverage",
            "Coverage (%) of the chain's sequence.",
        ),
        _c(
            "activity_coverage",
            "float64",
            "m.activity_coverage",
            "Coverage (%) of the target sequence.",
        ),
        _c("evalue", "float64", "m.evalue", "BLAST E-value of the best HSP."),
        _c("bit_score", "float64", "m.bit_score", "BLAST bit score, summed over the chained HSPs."),
        _c("n_hsps", "int64", "m.n_hsps", "HSPs BLAST reported for the pair."),
        _c(
            "n_chained_hsps",
            "int64",
            "m.n_chained_hsps",
            "HSPs merged into the match: more than 1 for an interrupted construct, e.g. a "
            "receptor with an inserted fusion partner (D3, 2026-12-11).",
        ),
        _c(
            "best_hsp_shorter_coverage",
            "float64",
            "m.best_hsp_shorter_coverage",
            "Coverage (%) of the shorter sequence by the best HSP alone.",
        ),
        _c(
            "n_entry_links",
            "int64",
            "coalesce(el.n, 0)",
            "Entry links (`ligand_activities` rows) of this PDB entry to this target, all levels.",
        ),
        _c(
            "n_entry_links_levels_1_4",
            "int64",
            "coalesce(el.n_levels_1_4, 0)",
            "The same, molecule link levels 1–4 only.",
        ),
        _c(
            "n_best_links",
            "int64",
            "coalesce(el.n_best, 0)",
            "The same, best links only.",
        ),
    ),
    from_sql="""FROM derived.sequence_matches m
JOIN core.structure_chains c ON c.structure_sequence_id = m.structure_sequence_id
JOIN core.structure_sequences ss ON ss.structure_sequence_id = m.structure_sequence_id
JOIN core.activity_target_sequences ats ON ats.activity_sequence_id = m.activity_sequence_id
JOIN core.activity_targets t ON t.activity_target_id = ats.activity_target_id
JOIN core.activity_sequences asq ON asq.activity_sequence_id = m.activity_sequence_id
JOIN x_entry_target et ON et.pdb_id = c.pdb_id
JOIN core.structure_targets st ON st.structure_target_id = et.structure_target_id
LEFT JOIN pdb_staging.entries pe ON pe.entry_id = c.pdb_id
LEFT JOIN pdb_staging.seqres sr ON sr.entry_id = c.pdb_id AND sr.auth_asym_id = c.auth_asym_id
LEFT JOIN x_chain_uniprot cu ON cu.entry_id = c.pdb_id AND cu.auth_asym_id = c.auth_asym_id
LEFT JOIN x_entry_target_links el
  ON el.pdb_id = c.pdb_id AND el.activity_target_id = t.activity_target_id
WHERE m.is_linked AND t.source IN ('chembl', 'bindingdb')""",
    order_by="c.pdb_id, c.asym_id, t.source, t.public_target_id, t.mutation NULLS FIRST, "
    "asq.sequence_md5",
)

MOLECULES = Table(
    name="molecules",
    title="Molecules",
    grain="one row per public molecule ID (VASTMOL) used in `ligand_activities`",
    description=(
        "The standardized molecules behind the VASTMOL IDs. A VASTMOL is one RDKit "
        "registration hash (D19/D20): the same ID on the structure and the activity side "
        "means the same registered molecule."
    ),
    columns=(
        _c("vastmol", "string", "'VASTMOL' || m.public_molecule_id", "Public molecule ID."),
        _c("inchikey", "string", "m.inchikey", "Standard InChIKey."),
        _c("smiles", "string", "m.smiles", "SMILES of the standardized molecule (CXSMILES)."),
        _c("inchi", "string", "m.inchi", "Standard InChI."),
        _c("registration_hash", "string", "m.registration_hash", "RDKit registration hash."),
        _c("is_mixture", "bool", "m.is_mixture", "Several components (salts, mixtures)."),
        _c("n_parts", "int64", "m.n_parts", "Number of components."),
    ),
    from_sql="""FROM (
  SELECT DISTINCT ON (u.public_molecule_id) u.*
  FROM (
    SELECT 0 AS side_order, public_molecule_id, inchikey, smiles, inchi, registration_hash,
           is_mixture, n_parts, structure_molecule_id AS key
    FROM core.structure_molecules
    UNION ALL
    SELECT 1, public_molecule_id, inchikey, smiles, inchi, registration_hash, is_mixture,
           n_parts, activity_molecule_id
    FROM core.activity_molecules s WHERE {source_filter}
  ) u
  WHERE u.public_molecule_id IN (SELECT public_molecule_id FROM x_vastmol)
  ORDER BY u.public_molecule_id, u.side_order, u.key
) m""",
    order_by="m.public_molecule_id",
)

MOLECULE_SOURCES = Table(
    name="molecule_sources",
    title="Source identifiers of the molecules",
    grain="one row per source molecule with a VASTMOL used in `ligand_activities`",
    description=(
        "Which source compounds carry each VASTMOL: CCD codes (structure side, source pdb), "
        "ChEMBL IDs, BindingDB monomer IDs (and PDBbind ligand codes, internal variant only)."
    ),
    columns=(
        _c("vastmol", "string", "'VASTMOL' || s.public_molecule_id", "Public molecule ID."),
        _c("side", "string", "s.side", "structure or activity."),
        _c("source", "string", "s.source", "pdb, chembl, bindingdb (or pdbbind)."),
        _c(
            "source_id",
            "string",
            "s.source_id",
            "CCD code, ChEMBL ID, BindingDB monomer ID (or PDBbind ligand code).",
        ),
    ),
    from_sql="""FROM ids.public_molecule_sources s
WHERE s.public_molecule_id IN (SELECT public_molecule_id FROM x_vastmol) AND {source_filter}""",
    order_by="s.public_molecule_id, s.side DESC, s.source, s.source_id",
)

TARGET_SEQUENCES = Table(
    name="target_sequences",
    title="Target sequences",
    grain="one row per public target ID (VASTTAR) and sequence",
    description=(
        "The protein sequences behind the VASTTAR IDs. A VASTTAR is one set of sequences, "
        "shared by PDB entries and activity targets with the same set."
    ),
    columns=(
        _c("vasttar", "string", "'VASTTAR' || q.public_target_id", "Public target ID."),
        _c("sequence_md5", "string", "q.sequence_md5", "MD5 of the sequence."),
        _c("length", "int64", "q.length", "Sequence length."),
        _c(
            "uniprot",
            "string",
            """(SELECT string_agg(DISTINCT a.accession, ' ' ORDER BY a.accession)
                FROM ids.public_target_accessions a
                WHERE a.public_target_id = q.public_target_id
                  AND a.sequence_md5 = q.sequence_md5 AND {source_filter_a})""",
            "UniProt accessions of the sequence (ChEMBL, BindingDB, SIFTS), space-separated.",
        ),
        _c("sequence", "string", "q.sequence", "Amino-acid sequence."),
    ),
    from_sql="""FROM (
  SELECT DISTINCT st.public_target_id, s.sequence_md5, s.length, s.sequence
  FROM core.structure_targets st
  JOIN core.structure_target_sequences sts ON sts.structure_target_id = st.structure_target_id
  JOIN core.structure_sequences s ON s.structure_sequence_id = sts.structure_sequence_id
  WHERE st.public_target_id IN (SELECT public_target_id FROM x_vasttar)
  UNION
  SELECT t.public_target_id, s.sequence_md5, s.length, s.sequence
  FROM core.activity_targets t
  JOIN core.activity_target_sequences ats ON ats.activity_target_id = t.activity_target_id
  JOIN core.activity_sequences s ON s.activity_sequence_id = ats.activity_sequence_id
  WHERE t.public_target_id IN (SELECT public_target_id FROM x_vasttar)
) q""",
    order_by="q.public_target_id, q.sequence_md5",
)

DOCUMENTS = Table(
    name="documents",
    title="Documents",
    grain="one row per document of a value in `ligand_activities`",
    description="Publications and patents behind the activities (ChEMBL and BindingDB).",
    columns=(
        _c("document_key", "string", DOCUMENT_KEY, "Key used in `ligand_activities`."),
        _c("source", "string", "doc.source", "chembl or bindingdb."),
        _c("document_chembl_id", "string", "doc.chembl_id", "ChEMBL document ID."),
        _c("doc_type", "string", "doc.doc_type", "PUBLICATION, PATENT, DATASET, …"),
        _c("journal", "string", "doc.journal", "Journal."),
        _c("year", "int64", "doc.year", "Year."),
        _c("volume", "string", "doc.volume", "Volume."),
        _c("issue", "string", "doc.issue", "Issue."),
        _c("first_page", "string", "doc.first_page", "First page."),
        _c("last_page", "string", "doc.last_page", "Last page."),
        _c("title", "string", "doc.title", "Title."),
        _c("authors", "string", "doc.authors", "Authors."),
        _c("doi", "string", "doc.doi", "DOI."),
        _c("pubmed_id", "int64", "doc.pubmed_id", "PubMed ID."),
        _c("patent_id", "string", "doc.patent_id", "Patent number."),
        _c(
            "bindingdb_entry_doi",
            "string",
            "doc.bindingdb_entry_doi",
            "DOI of the BindingDB entry (curation set) the values come from.",
        ),
    ),
    from_sql="""FROM core.activity_documents doc
WHERE doc.activity_document_id IN (SELECT activity_document_id FROM x_documents)""",
    order_by="document_key",
)

TABLES = (LIGAND_ACTIVITIES, PDB_CHAIN_TARGETS, MOLECULES, MOLECULE_SOURCES, TARGET_SEQUENCES,
          DOCUMENTS)  # fmt: skip


# --------------------------------------------------------------------------- README

ATTRIBUTION = """- **Protein Data Bank** (wwPDB, RCSB PDB; CC0 1.0): structures, ligands (Chemical
  Component Dictionary), sequences, and RCSB's ligand neighbours.
- **ChEMBL** (EMBL-EBI; CC BY-SA 3.0): activities, assays, documents, targets, compounds.
- **BindingDB** (CC BY 4.0): activities not imported from ChEMBL.
- **SIFTS** (PDBe, EMBL-EBI): UniProt mapping of PDB chains.
- **UniProt** (UniProt Consortium; CC BY 4.0): accessions and sequences."""

PUBLIC_LICENCE = """These files are released under the **Creative Commons Attribution-ShareAlike
3.0 Unported licence (CC BY-SA 3.0)**, because they contain ChEMBL data, which is licensed
CC BY-SA 3.0. Please cite LinktotheVast and the sources below."""

INTERNAL_WARNING = """> **INTERNAL — NOT FOR REDISTRIBUTION.** This variant contains PDBbind v2020
> data (activities and ligand codes), which may not be redistributed. Keep it inside the
> group; share the public variant instead."""


def render_readme(
    *,
    release: str,
    with_pdbbind: bool,
    sample: bool,
    created_at: str,
    versions: dict[str, str],
    row_counts: dict[str, int],
    formats: tuple[str, ...] = ("parquet", "tsv.gz"),
) -> str:
    """The README.md of an export directory: contents, licence, versions, data dictionary."""
    lines = [f"# LinktotheVast {release}: {variant_name(with_pdbbind)} export", ""]
    if with_pdbbind:
        lines += [INTERNAL_WARNING, ""]
    if sample:
        lines += [
            "> Built from the 1/10 sample database (`linker_sample`), for testing only.",
            "",
        ]
    lines += [
        "LinktotheVast links activity records (ChEMBL, BindingDB"
        + (", PDBbind" if with_pdbbind else "")
        + ") to protein–ligand structures in the PDB: a pair is linked when the molecules "
        "are linked (RDKit registration hash, identical to scaffold, or Tanimoto ≥ 0.5) and "
        "the measured "
        "protein matches a protein chain the ligand touches (BLAST, ≥ 90 % identity over "
        "≥ 70 % of the shorter sequence), with the binding site compared residue by residue.",
        "",
        f"Created {created_at}. Each table is given as "
        + " and ".join(f"`<table>.{f}`" for f in formats)
        + " (tab-separated, UTF-8, a header line, strings in double quotes as in CSV, "
        "empty = missing). Parquet files carry the column descriptions as field metadata. "
        "Checksums are in `manifest.json`.",
        "",
        "## Contents",
        "",
        "| table | rows | one row per |",
        "| --- | ---: | --- |",
    ]
    for table in TABLES:
        n = row_counts.get(table.name)
        lines.append(f"| `{table.name}` | {n:,} | {table.grain} |" if n is not None else "")
    lines += [
        "",
        "Public IDs: `VASTMOL` (molecules), `VASTTAR` (protein sequence sets), `VASTACT` "
        "(activities) are stable across releases. Cite a link by PDB ID, ligand copy, "
        f"VASTACT and the data release ({release}).",
        "",
        "## Licence and attribution",
        "",
    ]
    lines += [INTERNAL_WARNING if with_pdbbind else PUBLIC_LICENCE, "", ATTRIBUTION]
    if with_pdbbind:
        lines.append("- **PDBbind** v2020 (not redistributable): binding data of complexes.")
    lines += ["", "## Source versions", ""]
    lines += [f"- {key}: {value}" for key, value in sorted(versions.items())]
    lines += ["", "## Tables", ""]
    for table in TABLES:
        lines += [f"### `{table.name}`: {table.title}", "", table.description, ""]
        lines += ["| column | type | description |", "| --- | --- | --- |"]
        lines += [f"| `{c.name}` | {c.type} | {c.description} |" for c in table.columns]
        lines.append("")
    return "\n".join(line for line in lines) + "\n"
