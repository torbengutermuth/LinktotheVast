"""Building the core tables against a real PostgreSQL server (``uv run pytest -m postgres``).

The structure side is built from the PDB test fixtures; the activity side from
a small fake ChEMBL database with the tables and columns the build reads.
"""

from __future__ import annotations

import csv
from decimal import Decimal
from pathlib import Path

import httpx
import pytest
from alembic import command
from alembic.config import Config
from rdkit import Chem
from sqlalchemy import text

from linktothevast.db import make_engine
from linktothevast.export.write import export_tables
from linktothevast.ingestion.entries import SampleExtras, in_sample
from linktothevast.ingestion.http import make_client
from linktothevast.ingestion.sources.chembl_entries import build_activity
from linktothevast.ingestion.sources.pdb import download_pdb, load_pdb
from linktothevast.ingestion.sources.pdb.entries import build_structure
from linktothevast.ingestion.sources.pdbbind.download import register_pdbbind
from linktothevast.ingestion.sources.pdbbind.load import load_pdbbind
from linktothevast.linking.entry_links import link_entries, reselect_best_links
from linktothevast.linking.molecule_links import LinkError, link_molecules
from linktothevast.molecules.registration import STANDARDIZATION
from linktothevast.molecules.scaffolds import ScaffoldRule, canonical_scaffold

pytestmark = pytest.mark.postgres

REPO = Path(__file__).resolve().parents[2]
IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"


def _migrate(url: str) -> None:
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", url.replace("%", "%%"))
    command.upgrade(config, "head")


def _rows(url: str, query: str, params: dict | None = None) -> list:
    engine = make_engine(url)
    with engine.connect() as conn:
        rows = conn.execute(text(query), params or {}).all()
    engine.dispose()
    return rows


def test_migrations_match_the_models(pg_url):
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", pg_url.replace("%", "%%"))
    command.upgrade(config, "head")
    command.check(config)  # raises if the models and the migrations differ


def test_build_structure(tmp_path, pg_url, pdb_transport, no_sleep_policy):
    with make_client(transport=pdb_transport) as client:
        download_pdb(tmp_path, release="r1", client=client, policy=no_sleep_policy)
    load_pdb(tmp_path / "pdb" / "r1", database_url=pg_url)
    _migrate(pg_url)

    result = build_structure(pg_url, tmp_path, workers=1)
    again = build_structure(pg_url, tmp_path, workers=1)
    assert again.counts == result.counts, "a rebuild replaces the tables"

    # D21: SIFTS' accessions of the chains with each structure sequence, per VASTTAR.
    accessions = _rows(
        pg_url,
        """SELECT e.pdb_id, string_agg(DISTINCT a.accession, ' ' ORDER BY a.accession),
                  bool_and(a.side = 'structure' AND a.source = 'sifts' AND a.is_variant IS NULL)
           FROM core.structure_entries e
           JOIN core.structure_targets t USING (structure_target_id)
           JOIN ids.public_target_accessions a USING (public_target_id)
           GROUP BY 1 ORDER BY 1""",
    )
    # 2RH1 A is the beta2-adrenergic receptor-T4 lysozyme fusion: two accessions, one chain.
    assert accessions == [("1IEP", "P00520", True), ("2RH1", "P00720 P07550", True)]

    # ... and their UniProt sequences (download from a fake UniProt, load).
    from linktothevast.ingestion.sources.uniprot import download as uniprot
    from linktothevast.ingestion.sources.uniprot.load import accessions_from_database, load_uniprot

    # 4HHB has no usable ligand here but is kept (D23): its hemoglobin chains count too.
    assert accessions_from_database(pg_url) == ["P00520", "P00720", "P07550", "P68871", "P69905"]

    def fake_uniprot(request: httpx.Request) -> httpx.Response:
        wanted = request.url.params["accessions"].split(",")
        lines = ["Entry\tEntry Name\tReviewed\tSequence version\tSequence"]
        lines += [f"{a}\t{a}_X\treviewed\t1\tMSEQ{a}" for a in wanted if a != "P00720"]
        return httpx.Response(
            200, text="\n".join(lines) + "\n", headers={uniprot.RELEASE_HEADER: "2026_04"}
        )

    def fake_lookup(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith(".json"):  # P00720: pretend it is unknown
            return httpx.Response(404, headers={uniprot.RELEASE_HEADER: "2026_04"})
        return fake_uniprot(request)

    downloaded = uniprot.download_uniprot(
        tmp_path,
        accessions_from_database(pg_url),
        client=make_client(transport=httpx.MockTransport(fake_lookup)),
        policy=no_sleep_policy,
    )
    loaded = load_uniprot(downloaded.directory, pg_url)
    again = load_uniprot(downloaded.directory, pg_url)
    assert loaded.counts == again.counts == {"sequences": 5}
    assert _rows(
        pg_url,
        """SELECT requested_accession, resolved, sequence, length, sequence_md5 = md5(sequence)
           FROM uniprot_staging.sequences ORDER BY 1""",
    ) == [
        ("P00520", "current", "MSEQP00520", 10, True),
        ("P00720", "not_found", None, None, None),
        ("P07550", "current", "MSEQP07550", 10, True),
        ("P68871", "current", "MSEQP68871", 10, True),
        ("P69905", "current", "MSEQP69905", 10, True),
    ]
    assert ("release", "2026_04") in _rows(pg_url, "SELECT * FROM uniprot_staging.load_info")

    entries = _rows(
        pg_url,
        """SELECT e.pdb_id, src.comp_id, e.n_instances, e.is_subject_of_investigation,
                  e.is_covalent, t.n_sequences
           FROM core.structure_entries e
           JOIN core.structure_molecule_sources src USING (structure_molecule_id)
           JOIN core.structure_targets t USING (structure_target_id)
           ORDER BY 1, 2""",
    )
    # The fixture CCD holds only CAU, HOH, STI, and ZN; CL/SO4/PO4 are excluded codes.
    assert entries == [
        ("1IEP", "STI", 2, True, False, 1),  # chains A and B have the same sequence
        ("2RH1", "CAU", 1, True, False, 1),
    ]
    [key] = _rows(
        pg_url,
        "SELECT m.inchikey FROM core.structure_molecules m "
        "JOIN core.structure_molecule_sources s USING (structure_molecule_id) "
        "WHERE s.comp_id = 'STI'",
    )
    assert key[0] == "KTUFNOKKBVMGRW-UHFFFAOYSA-N"
    [sti] = _rows(
        pg_url,
        """SELECT m.is_mixture, m.n_parts, m.n_organic_parts, m.smiles, p.inchikey,
                  p.scaffold_smiles
           FROM core.structure_molecules m
           JOIN core.structure_molecule_sources s USING (structure_molecule_id)
           JOIN core.structure_molecule_parts p USING (structure_molecule_id)
           WHERE s.comp_id = 'STI'""",
    )
    assert tuple(sti[:3]) == (False, 1, 1)
    assert sti[3].startswith("Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)") and sti[4] == key[0]
    assert sti[5] is not None
    assert result.counts["structure_molecule_parts"] == result.counts["structure_molecules"]
    info = dict(_rows(pg_url, "SELECT key, value FROM core.build_info WHERE side = 'structure'"))
    assert info["pdb_release"] == "r1" and info["n_structure_entries"] == "2"
    assert info["max_tautomers"] == "100"
    # D23: every entry with a protein chain, also 4HHB, whose ligands (HEM, PO4) are not usable
    # here (HEM is not in the fixture CCD, PO4 is excluded): chains and target, no entries.
    assert info["pdb_entries"] == "all_with_protein" and info["n_structure_pdb_entries"] == "3"
    assert _rows(
        pg_url,
        """SELECT p.pdb_id, p.n_structure_entries, t.n_sequences,
                  (SELECT count(*) FROM core.structure_chains c
                   WHERE c.pdb_id = p.pdb_id AND c.structure_sequence_id IS NOT NULL)
           FROM core.structure_pdb_entries p JOIN core.structure_targets t USING
                (structure_target_id) ORDER BY 1""",
    ) == [("1IEP", 1, 1, 2), ("2RH1", 1, 1, 1), ("4HHB", 0, 2, 4)]

    # Ligands without CCD chemistry are reported, not silently dropped.
    failures = list(csv.DictReader(result.reports["standardization_failures"].open()))
    assert {"HEM", "CLR"} <= {f["source_id"] for f in failures}
    assert result.standardization_failures == len(failures)


# --- Activity side --------------------------------------------------------------

FAKE_CHEMBL = """
CREATE TABLE version (name text);
CREATE TABLE target_dictionary (tid bigint, chembl_id text, pref_name text, target_type text,
    organism text, tax_id bigint);
CREATE TABLE component_sequences (component_id bigint, accession text, sequence text,
    component_type text);
CREATE TABLE target_components (tid bigint, component_id bigint);
CREATE TABLE variant_sequences (variant_id bigint, mutation text, accession text, sequence text);
CREATE TABLE assay_type (assay_type text, assay_desc text);
CREATE TABLE bioassay_ontology (bao_id text, label text);
CREATE TABLE confidence_score_lookup (confidence_score smallint, description text);
CREATE TABLE relationship_type (relationship_type text, relationship_desc text);
CREATE TABLE source (src_id integer, src_short_name text);
CREATE TABLE data_validity_lookup (data_validity_comment text, description text);
CREATE TABLE docs (doc_id bigint, chembl_id text, doc_type text, journal text, year integer,
    volume text, issue text, first_page text, last_page text, title text, authors text,
    abstract text, doi text, pubmed_id bigint, patent_id text, src_id integer);
CREATE TABLE assays (assay_id bigint, chembl_id text, doc_id bigint, tid bigint,
    variant_id bigint, description text, assay_type text, assay_test_type text,
    assay_category text, assay_organism text, assay_tax_id bigint, assay_strain text,
    assay_tissue text, assay_cell_type text, assay_subcellular_fraction text, bao_format text,
    confidence_score smallint, relationship_type text, cell_id bigint, tissue_id bigint,
    src_id integer, src_assay_id text, assay_group text, aidx text);
CREATE TABLE activities (activity_id bigint, assay_id bigint, doc_id bigint, record_id bigint,
    molregno bigint, type text, relation text, value numeric, upper_value numeric, units text,
    text_value text, standard_type text, standard_relation text, standard_value numeric,
    standard_upper_value numeric, standard_units text, standard_text_value text,
    standard_flag smallint, pchembl_value numeric, uo_units text, qudt_units text,
    bao_endpoint text, activity_comment text, data_validity_comment text,
    potential_duplicate smallint, action_type text, modality text, toid integer,
    src_id integer);
CREATE TABLE molecule_dictionary (molregno bigint, chembl_id text, chirality smallint,
    pref_name text, molecule_type text, max_phase numeric);
CREATE TABLE molecule_synonyms (molregno bigint, synonyms text, syn_type text);
CREATE TABLE compound_properties (molregno bigint, full_mwt numeric);
CREATE TABLE compound_structures (molregno bigint, canonical_smiles text,
    standard_inchi_key text);
CREATE TABLE molecule_hierarchy (molregno bigint, parent_molregno bigint);

INSERT INTO version VALUES ('Bioassay Ontology 2.0'), ('ChEMBL_99'),
    ('ChEMBL_Structure_Pipeline 1.2.0');
INSERT INTO target_dictionary VALUES
    (1, 'CHEMBL1862', 'ABL1', 'SINGLE PROTEIN', 'Homo sapiens', 9606),
    (2, 'CHEMBL614', 'K562', 'CELL-LINE', 'Homo sapiens', 9606),
    (3, 'CHEMBL2095', 'Complex', 'PROTEIN COMPLEX', 'Homo sapiens', 9606);
INSERT INTO component_sequences VALUES
    (10, 'P00519', 'MKINASE', 'PROTEIN'), (30, 'P11111', 'MALPHA', 'PROTEIN'),
    (31, 'P22222', 'MBETA', 'PROTEIN');
INSERT INTO target_components VALUES (1, 10), (3, 30), (3, 31);
INSERT INTO variant_sequences VALUES (100, 'T315I', 'P00519', 'MKINASE-T315I'),
    (101, 'T315I', 'Q99999', 'MKINASE-T315I');
INSERT INTO assay_type VALUES ('B', 'Binding');
INSERT INTO bioassay_ontology VALUES ('BAO_0000357', 'single protein format');
INSERT INTO confidence_score_lookup VALUES (9, 'Direct single protein target assigned');
INSERT INTO relationship_type VALUES ('D', 'Direct protein target assigned');
INSERT INTO source VALUES (1, 'LITERATURE'), (37, 'BINDINGDB');
INSERT INTO data_validity_lookup VALUES ('Outside typical range', 'Values outside range');
INSERT INTO docs (doc_id, chembl_id, doc_type, title, doi, pubmed_id, src_id) VALUES
    (500, 'CHEMBL1000', 'PUBLICATION', 'Imatinib paper', '10.1/x', 123, 1),
    (501, 'CHEMBL1001', 'PATENT', 'Imported BindingDB patent', NULL, NULL, 37);
INSERT INTO assays (assay_id, chembl_id, doc_id, tid, variant_id, description, assay_type,
    bao_format, confidence_score, relationship_type, src_id) VALUES
    (1, 'CHEMBL_A1', 500, 1, NULL, 'Inhibition of ABL1', 'B', 'BAO_0000357', 9, 'D', 1),
    (2, 'CHEMBL_A2', 500, 2, NULL, 'K562 proliferation', 'F', NULL, 1, 'N', 1),
    (3, 'CHEMBL_A3', 500, 1, 100, 'Inhibition of ABL1 T315I', 'B', NULL, 9, 'D', 1),
    (4, 'CHEMBL_A4', 500, 3, NULL, 'Complex binding', 'B', NULL, 7, 'D', 1),
    (5, 'CHEMBL_A5', 500, 1, 101, 'Inhibition of ABL1 T315I again', 'B', NULL, 9, 'D', 1),
    (37, 'CHEMBL_A37', 501, 1, NULL, 'BindingDB patent assay', 'B', NULL, 9, 'D', 37);
INSERT INTO molecule_dictionary VALUES
    (1, 'CHEMBL941'), (2, 'CHEMBL_DUP'), (3, 'CHEMBL_NOSTRUCT'), (4, 'CHEMBL_BROKEN'),
    (5, 'CHEMBL_SALT'), (6, 'CHEMBL_TFA_SALT'), (7, 'CHEMBL_GLYCEROL'), (8, 'CHEMBL_TFA');
INSERT INTO activities (activity_id, assay_id, doc_id, molregno, standard_type,
    standard_relation, standard_value, standard_units, pchembl_value, data_validity_comment)
    VALUES
    (1001, 1, 500, 1, 'IC50', '=', 25, 'nM', 7.6, NULL),
    (1002, 1, 500, 2, 'IC50', '=', 30, 'nM', 7.52, 'Outside typical range'),
    (1003, 1, 500, 3, 'IC50', '=', 40, 'nM', NULL, NULL),
    (1004, 1, 500, 4, 'IC50', '=', 50, 'nM', NULL, NULL),
    (1005, 2, 500, 1, 'GI50', '=', 100, 'nM', 7, NULL),
    (1006, 3, 500, 1, 'IC50', '>', 10000, 'nM', NULL, NULL),
    (1007, 4, 500, 5, 'Ki', '=', 5, 'uM', 5.3, NULL),
    (1008, 1, 500, 6, 'IC50', '=', 20, 'nM', 7.7, NULL),
    (1009, 1, 500, 7, 'IC50', '>', 100000, 'nM', NULL, NULL),
    (1010, 1, 500, 8, 'IC50', '>', 100000, 'nM', NULL, NULL),
    (1011, 5, 500, 1, 'IC50', '>', 10000, 'nM', NULL, NULL),
    (1037, 37, 501, 1, 'IC50', '=', 15, 'nM', 7.82, NULL);
"""


def _fake_chembl(url: str) -> None:
    engine = make_engine(url)
    with engine.begin() as conn:
        for statement in FAKE_CHEMBL.split(";"):
            if statement.strip():
                conn.execute(text(statement))
        conn.execute(
            text("INSERT INTO compound_structures (molregno, canonical_smiles) VALUES (:m, :s)"),
            [
                {"m": 1, "s": IMATINIB},
                {"m": 2, "s": IMATINIB},  # same structure as molregno 1: merged
                {"m": 4, "s": "C1CC"},  # unparsable; molregno 3 has no structure at all
                {"m": 5, "s": "CC(=O)[O-].[Na+]"},
                {"m": 6, "s": IMATINIB + ".OC(=O)C(F)(F)F"},  # TFA is a counter-ion
                {"m": 7, "s": "OCC(O)CO"},  # glycerol: unwanted (GOL), excluded
                {"m": 8, "s": "OC(=O)C(F)(F)F"},  # TFA alone is the molecule itself
            ],
        )
    engine.dispose()


def _unwanted_list(url: str) -> None:
    """A minimal pdb_staging with glycerol (GOL) as an excluded code."""
    engine = make_engine(url)
    with engine.begin() as conn:
        for statement in (
            "CREATE SCHEMA pdb_staging",
            "CREATE TABLE pdb_staging.unwanted_ligands (het_code text, status text)",
            "CREATE TABLE pdb_staging.ccd_components (comp_id text, smiles text)",
            "INSERT INTO pdb_staging.unwanted_ligands VALUES ('GOL', 'exclude'), ('STI', 'review')",
            "INSERT INTO pdb_staging.ccd_components VALUES ('GOL', 'OCC(O)CO'), "
            f"('STI', '{IMATINIB}')",
        ):
            conn.execute(text(statement))
    engine.dispose()


def test_build_activity(tmp_path, make_pg_database):
    linker, chembl = make_pg_database(), make_pg_database()
    _migrate(linker)
    _unwanted_list(linker)
    _fake_chembl(chembl)

    engine = make_engine(chembl)
    with engine.begin() as conn:
        # Imatinib (1) with a name and a synonym; its mesylate (9) has no activity but is in
        # its ChEMBL family, and so is the TFA salt (6).
        for statement in (
            "UPDATE molecule_dictionary SET pref_name = 'IMATINIB', max_phase = 4 "
            "WHERE molregno = 1",
            "INSERT INTO molecule_dictionary (molregno, chembl_id, pref_name) "
            "VALUES (9, 'CHEMBL1642', 'IMATINIB MESYLATE')",
            "INSERT INTO molecule_hierarchy VALUES (1, 1), (6, 1), (9, 1)",
            "INSERT INTO molecule_synonyms VALUES (1, 'Gleevec', 'TRADE_NAME'), "
            "(1, 'STI-571', 'RESEARCH_CODE'), (3, 'Unkept', 'OTHER')",
            "INSERT INTO compound_properties VALUES (1, 493.62)",
        ):
            conn.execute(text(statement))
    engine.dispose()

    result = build_activity(linker, chembl, tmp_path, workers=1)

    # ChEMBL families and names of the kept compounds, for the explorer.
    family = _rows(
        linker,
        """SELECT chembl_id, pref_name, parent_molregno, max_phase, full_mwt
           FROM core.activity_chembl_molecules WHERE coalesce(parent_molregno, 0) = 1
           ORDER BY chembl_molregno""",
    )
    assert [f[0] for f in family] == ["CHEMBL941", "CHEMBL_TFA_SALT", "CHEMBL1642"]
    assert family[0][1:] == ("IMATINIB", 1, 4, Decimal("493.62"))
    assert _rows(
        linker,
        """SELECT c.chembl_id, n.name, n.name_type FROM core.activity_molecule_names n
           JOIN core.activity_chembl_molecules c USING (activity_chembl_molecule_id)
           ORDER BY 1, 3, 2""",
    ) == [
        ("CHEMBL1642", "IMATINIB MESYLATE", "PREFERRED"),
        ("CHEMBL941", "IMATINIB", "PREFERRED"),
        ("CHEMBL941", "STI-571", "RESEARCH_CODE"),
        ("CHEMBL941", "Gleevec", "TRADE_NAME"),
    ]
    assert not _rows(
        linker, "SELECT 1 FROM core.activity_chembl_molecules WHERE chembl_id = 'CHEMBL_NOSTRUCT'"
    )

    entries = _rows(
        linker,
        """SELECT e.chembl_activity_id, src.chembl_id, t.chembl_tid, t.chembl_variant_id,
                  t.n_sequences, x.standard_type, x.standard_value, x.pchembl_value,
                  x.data_validity_description, a.chembl_id, d.chembl_id
           FROM core.activity_entries e
           JOIN core.activity_entry_details x USING (activity_entry_id)
           JOIN core.activity_molecule_sources src ON src.chembl_molregno = x.chembl_molregno
           JOIN core.activity_targets t USING (activity_target_id)
           JOIN core.activity_assays a USING (activity_assay_id)
           JOIN core.activity_documents d ON d.activity_document_id = x.activity_document_id
           ORDER BY 1""",
    )
    assert [tuple(r[:5]) for r in entries] == [
        (1001, "CHEMBL941", 1, None, 1),
        (1002, "CHEMBL_DUP", 1, None, 1),
        # 1003 has no structure, 1004 cannot be registered, 1005 is on a cell line.
        (1006, "CHEMBL941", 1, 100, 1),  # the variant target
        (1007, "CHEMBL_SALT", 3, None, 2),
        (1008, "CHEMBL_TFA_SALT", 1, None, 1),
        # 1009 is glycerol, an unwanted ligand (review codes like STI are not excluded).
        (1010, "CHEMBL_TFA", 1, None, 1),
        # Variant 101 has variant 100's sequence: the same variant target (D16).
        (1011, "CHEMBL941", 1, 100, 1),
    ]
    assert entries[1][8] == "Values outside range" and float(entries[0][7]) == 7.6
    assert {r[9] for r in entries} == {"CHEMBL_A1", "CHEMBL_A3", "CHEMBL_A4", "CHEMBL_A5"}
    columns = _rows(
        linker,
        "SELECT column_name FROM information_schema.columns WHERE table_schema = 'core' "
        "AND table_name = 'activity_entries' ORDER BY ordinal_position",
    )
    # Only what linking needs (and, since D17, which source the entry is from).
    assert sorted(c[0] for c in columns) == [
        "activity_entry_id",
        "activity_molecule_id",
        "activity_target_id",
        "bindingdb_reactant_set_id",
        "chembl_activity_id",
        "pdbbind_pdb_id",
        "public_activity_id",  # D20
        "source",
    ]
    assert result.counts["activity_entry_details"] == result.counts["activity_entries"] == 7

    # Public IDs (D20): one VASTACT per ChEMBL activity, numbered by activity ID; one
    # VASTMOL per hash for molecules and parts; one VASTTAR per sequence set.
    activities = _rows(
        linker,
        """SELECT p.source_key, e.public_activity_id = p.public_activity_id
           FROM core.activity_entries e
           JOIN ids.public_activities p USING (public_activity_id) ORDER BY p.public_activity_id""",
    )
    assert [r[0] for r in activities] == [
        str(i) for i in (1001, 1002, 1006, 1007, 1008, 1010, 1011)
    ]
    assert _rows(
        linker,
        """SELECT COUNT(*) FILTER (WHERE m.public_molecule_id IS NULL),
                  COUNT(*) FILTER (WHERE p.public_molecule_id IS NULL AND p.registration_hash
                                   IS NOT NULL),
                  COUNT(DISTINCT t.public_target_id), COUNT(DISTINCT t.activity_target_id)
           FROM core.activity_molecules m
           JOIN core.activity_molecule_parts p USING (activity_molecule_id)
           CROSS JOIN core.activity_targets t""",
    ) == [(0, 0, 3, 3)]
    accessions = _rows(
        linker,
        """SELECT t.name, s.sequence, a.accession, a.source, a.is_variant
           FROM ids.public_target_accessions a
           JOIN core.activity_targets t USING (public_target_id)
           JOIN core.activity_sequences s USING (sequence_md5)
           ORDER BY 1, 3""",
    )
    assert accessions == [
        ("ABL1", "MKINASE", "P00519", "chembl", False),
        ("ABL1_variant1", "MKINASE-T315I", "P00519", "chembl", True),  # D16 variant
        ("Complex", "MALPHA", "P11111", "chembl", False),
        ("Complex", "MBETA", "P22222", "chembl", False),
    ]
    sources = _rows(
        linker,
        "SELECT source, source_id FROM ids.public_molecule_sources ORDER BY source_id",
    )
    assert ("chembl", "CHEMBL941") in [tuple(r) for r in sources]

    # A second build keeps every number and allocates nothing new. An ID a past build
    # marked as replaced (a standardization change since undone) is in use again.
    before = _rows(linker, "SELECT * FROM ids.public_molecule_sources ORDER BY 1, 2, 3")
    engine = make_engine(linker)
    with engine.begin() as conn:
        conn.execute(
            text(
                "INSERT INTO ids.public_molecules (registration_hash, standardization) "
                "VALUES ('test', 'test')"
            )
        )
        conn.execute(
            text(
                """UPDATE ids.public_molecules SET replaced_by = (SELECT public_molecule_id
                     FROM ids.public_molecules WHERE registration_hash = 'test')
                   WHERE public_molecule_id = (SELECT min(public_molecule_id)
                     FROM core.activity_molecules)"""
            )
        )
    engine.dispose()
    again = build_activity(linker, chembl, tmp_path, workers=1)
    assert _rows(
        linker,
        """SELECT COUNT(*) FROM ids.public_molecules p WHERE replaced_by IS NOT NULL
           AND EXISTS (SELECT 1 FROM core.activity_molecules m
                       WHERE m.public_molecule_id = p.public_molecule_id)""",
    ) == [(0,)]
    assert again.counts["activity_entries"] == 7
    assert _rows(linker, "SELECT * FROM ids.public_molecule_sources ORDER BY 1, 2, 3") == before
    assert _rows(
        linker,
        "SELECT value FROM core.build_info WHERE side = 'activity' AND key IN "
        "('public_ids_new_molecules', 'public_ids_new_targets', 'public_ids_new_activities', "
        "'public_ids_changed_molecules', 'public_ids_reinstated_molecules') ORDER BY key",
    ) == [("0",), ("0",), ("0",), ("0",), ("1",)]

    variant = _rows(
        linker,
        """SELECT s.sequence, ts.is_variant, t.mutation, t.name, t.variant_number, t.pref_name
           FROM core.activity_targets t
           JOIN core.activity_target_sequences ts USING (activity_target_id)
           JOIN core.activity_sequences s USING (activity_sequence_id)
           WHERE t.chembl_variant_id IS NOT NULL""",
    )
    assert variant == [("MKINASE-T315I", True, "T315I", "ABL1_variant1", 1, "ABL1")]
    # Variant assays link to the variant target only (D16); the original keeps its name.
    assay_targets = _rows(
        linker,
        """SELECT a.chembl_id, t.name FROM core.activity_assays a
           JOIN core.activity_targets t USING (activity_target_id) ORDER BY 1""",
    )
    assert [tuple(r) for r in assay_targets] == [
        ("CHEMBL_A1", "ABL1"),
        ("CHEMBL_A3", "ABL1_variant1"),
        ("CHEMBL_A4", "Complex"),
        ("CHEMBL_A5", "ABL1_variant1"),
    ]
    [assay] = _rows(
        linker,
        "SELECT description, assay_type_description, bao_format_label, confidence_description, "
        "relationship_description, src_short_name FROM core.activity_assays "
        "WHERE chembl_id = 'CHEMBL_A1'",
    )
    assert tuple(assay) == (
        "Inhibition of ABL1",
        "Binding",
        "single protein format",
        "Direct single protein target assigned",
        "Direct protein target assigned",
        "LITERATURE",
    )

    # Molecules: imatinib (from two compounds), the two salts, and TFA; not glycerol.
    molecules = _rows(linker, "SELECT inchi FROM core.activity_molecules ORDER BY inchikey")
    assert len(molecules) == 4
    assert any(m[0].startswith("InChI=1S/C2H4O2.Na/") for m in molecules)
    # ... and split into neutralized parts: acetic acid (organic) and Na+.
    parts = _rows(
        linker,
        """SELECT m.is_mixture, m.n_fragments, m.n_organic_parts, p.part_index, p.smiles,
                  p.is_organic
           FROM core.activity_molecules m
           JOIN core.activity_molecule_parts p USING (activity_molecule_id)
           WHERE m.inchi LIKE 'InChI=1S/C2H4O2.Na/%' ORDER BY p.part_index""",
    )
    assert [tuple(r) for r in parts] == [
        (True, 2, 1, 1, "CC(=O)O", True),
        (True, 2, 1, 2, "[Na+]", False),
    ]
    assert result.representation_failures == 0

    # Counter-ions (D12): TFA next to imatinib is one; alone, or acetate next to only
    # Na+, it is the molecule itself.
    flags = _rows(
        linker,
        """SELECT src.chembl_id, p.smiles, p.is_counterion, p.is_linkable, p.excluded_as,
                  m.n_linkable_parts
           FROM core.activity_molecule_parts p
           JOIN core.activity_molecules m USING (activity_molecule_id)
           JOIN core.activity_molecule_sources src USING (activity_molecule_id)
           WHERE src.chembl_id IN ('CHEMBL_TFA_SALT', 'CHEMBL_TFA', 'CHEMBL_SALT')
             AND p.is_organic
           ORDER BY 1, p.part_index""",
    )
    assert [(r[0], r[2], r[3], r[4], r[5]) for r in flags] == [
        ("CHEMBL_SALT", False, True, None, 1),
        ("CHEMBL_TFA", False, True, None, 1),
        ("CHEMBL_TFA_SALT", False, True, None, 1),
        ("CHEMBL_TFA_SALT", True, False, "Triflutate", 1),
    ]
    assert result.counterion_parts == 1 and result.excluded_molecules == 1
    excluded = list(csv.DictReader(result.reports["excluded_molecules"].open()))
    assert [(e["label"], e["parts"]) for e in excluded] == [("CHEMBL_GLYCEROL", "GOL")]
    assert result.duplicate_molecules == 1 and result.merged_molecules == 1
    assert [labels for _, labels in result.duplicate_examples] == ["CHEMBL941 CHEMBL_DUP"]
    assert result.merged_different_inchikeys == 0
    assert result.standardization_failures == 1
    assert result.counts["activities_without_linkable_molecule"] == 2  # 1004 and 1009
    assert result.counts["activity_targets"] == 3 and result.counts["activity_sequences"] == 4
    info = dict(_rows(linker, "SELECT key, value FROM core.build_info WHERE side = 'activity'"))
    assert info["chembl_version"] == "ChEMBL_99" and info["max_tautomers"] == "100"
    assert info["standardization"] == STANDARDIZATION
    # ChEMBL's import of BindingDB's patents (source 37, activity 1037) is left out (D18),
    # with its assay and document.
    assert info["chembl_excluded_sources"] == "37:BINDINGDB"
    assert _rows(
        linker,
        """SELECT (SELECT COUNT(*) FROM core.activity_entries WHERE chembl_activity_id = 1037),
                  (SELECT COUNT(*) FROM core.activity_assays WHERE chembl_id = 'CHEMBL_A37'),
                  (SELECT COUNT(*) FROM core.activity_documents WHERE chembl_id = 'CHEMBL1001')""",
    ) == [(0, 0, 0)]
    hashes = _rows(linker, "SELECT registration_hash FROM core.activity_molecule_parts")
    assert all(h[0] for h in hashes)


def test_migration_0003_moves_activity_details_and_back(pg_url):
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", pg_url.replace("%", "%%"))
    command.upgrade(config, "0002")
    engine = make_engine(pg_url)
    with engine.begin() as conn:
        for statement in (
            "INSERT INTO core.activity_molecules VALUES (1, 'InChI=1S/X', 'KEY')",
            "INSERT INTO core.activity_targets (id, chembl_tid, n_sequences) VALUES (1, 7, 1)",
            "INSERT INTO core.activity_assays (id, chembl_assay_id, target_id) VALUES (1, 70, 1)",
            "INSERT INTO core.activity_entries (id, chembl_activity_id, molecule_id, target_id, "
            "assay_id, chembl_molregno, standard_type, pchembl_value) "
            "VALUES (1, 1001, 1, 1, 1, 5, 'IC50', 7.5)",
        ):
            conn.execute(text(statement))
    engine.dispose()

    command.upgrade(config, "0003")
    [detail] = _rows(
        pg_url,
        "SELECT entry_id, assay_id, chembl_molregno, standard_type, pchembl_value "
        "FROM core.activity_entry_details",
    )
    assert tuple(detail[:4]) == (1, 1, 5, "IC50") and float(detail[4]) == 7.5
    assert _rows(pg_url, "SELECT * FROM core.activity_entries") == [(1, 1001, 1, 1)]
    sequences = _rows(pg_url, "SELECT sequencename FROM pg_sequences WHERE schemaname = 'core'")
    assert sequences == []

    command.downgrade(config, "0002")
    [entry] = _rows(
        pg_url, "SELECT chembl_molregno, standard_type FROM core.activity_entries WHERE id = 1"
    )
    assert tuple(entry) == (5, "IC50")


def test_migration_0006_renames_keys_both_ways(pg_url):
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", pg_url.replace("%", "%%"))
    command.upgrade(config, "head")
    command.downgrade(config, "0005")
    assert _rows(
        pg_url,
        "SELECT column_name FROM information_schema.columns "
        "WHERE table_schema = 'core' AND table_name = 'structure_entries' "
        "AND column_name IN ('id', 'molecule_id')",
    )
    command.upgrade(config, "head")
    command.check(config)  # names of columns, indexes, and constraints match the models


# --- Molecule linking (D2, D13) and the sample (D14) -----------------------------

#: (S)-carazolol, as CCD CAU in 2RH1.
CARAZOLOL_S = "CC(C)NC[C@@H](COc1cccc2c1c3ccccc3[nH]2)O"
LINK_COMPOUNDS = [
    # molregno, ChEMBL ID, canonical_smiles, chirality (D19: drawn stereo is absolute
    # unless ChEMBL curated the compound as dosed racemic, chirality 0)
    (9, "CHEMBL_CARAZOLOL_RAC", CARAZOLOL_S, 0),
    (10, "CHEMBL_CARAZOLOL_R", CARAZOLOL_S.replace("@@", "@"), -1),
    (11, "CHEMBL_CARAZOLOL_UNDEF", CARAZOLOL_S.replace("@@", ""), -1),
    (12, "CHEMBL_CARBAZOLOL", "Oc1cccc2[nH]c3ccccc3c12", -1),  # carbazole scaffold
]
#: Same InChIKey as CHEMBL_CARAZOLOL_RAC, but another molecule (only in test_link_molecules,
#: since migration 0017's downgrade empties a side with shared InChIKeys).
CARAZOLOL_S_COMPOUND = (13, "CHEMBL_CARAZOLOL_S", CARAZOLOL_S, -1)
#: CAU against the carbazolol: the same scaffold, but below the floor of level 6.
CARBAZOLOL_TANIMOTO = 0.391
#: Imatinib analogues with other scaffolds, linked by similarity (level 6): the pyridine
#: replaced by a benzene (Tanimoto 0.868), and nilotinib (0.517).
SIMILAR_COMPOUNDS = [
    (
        14,
        "CHEMBL_IMATINIB_PHENYL",
        "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2ccccc2)n1",
        -1,
    ),
    (
        15,
        "CHEMBL_NILOTINIB",
        "Cc1cn(-c2cc(NC(=O)c3ccc(C)c(Nc4nccc(-c5cccnc5)n4)c3)cc(C(F)(F)F)c2)cn1",
        -1,
    ),
]


def _add_link_compounds(url: str, compounds=LINK_COMPOUNDS) -> None:
    engine = make_engine(url)
    with engine.begin() as conn:
        for molregno, chembl_id, smiles, chirality in compounds:
            conn.execute(
                text("INSERT INTO molecule_dictionary VALUES (:m, :c, :x)"),
                {"m": molregno, "c": chembl_id, "x": chirality},
            )
            conn.execute(
                text(
                    "INSERT INTO compound_structures (molregno, canonical_smiles) VALUES (:m, :s)"
                ),
                {"m": molregno, "s": smiles},
            )
            conn.execute(
                text(
                    "INSERT INTO activities (activity_id, assay_id, doc_id, molregno, "
                    "standard_type) VALUES (:a, 1, 500, :m, 'IC50')"
                ),
                {"a": 2000 + molregno, "m": molregno},
            )
        if compounds is LINK_COMPOUNDS:
            # ChEMBL's parent of the imatinib TFA salt (molregno 6) is imatinib (1).
            conn.execute(text("INSERT INTO molecule_hierarchy VALUES (6, 1)"))
        # The sample filter reads ChEMBL's own (parent) InChIKeys.
        for molregno, smiles in conn.execute(
            text("SELECT molregno, canonical_smiles FROM compound_structures")
        ).all():
            mol = Chem.MolFromSmiles(smiles)
            key = Chem.MolToInchiKey(mol) if mol is not None else None
            conn.execute(
                text("UPDATE compound_structures SET standard_inchi_key = :k WHERE molregno = :m"),
                {"k": key, "m": molregno},
            )
    engine.dispose()


def _both_sides(
    tmp_path,
    make_pg_database,
    pdb_transport,
    no_sleep_policy,
    sample=None,
    extras=None,
    extra_chembl=None,
):
    linker, chembl = make_pg_database(), make_pg_database()
    with make_client(transport=pdb_transport) as client:
        download_pdb(tmp_path, release="r1", client=client, policy=no_sleep_policy)
    load_pdb(tmp_path / "pdb" / "r1", database_url=linker)
    _migrate(linker)
    _fake_chembl(chembl)
    _add_link_compounds(chembl)
    if extra_chembl is not None:
        extra_chembl(chembl)
    build_structure(linker, tmp_path, workers=1, sample=sample, extras=extras)
    build_activity(linker, chembl, tmp_path, workers=1, sample=sample, extras=extras)
    return linker, chembl


LINKS_QUERY = """
SELECT ss.comp_id, sa.chembl_id, t.name, l.subset_direction, l.same_inchi,
       l.tautomeric_stereo_only, l.tanimoto::float
FROM derived.molecule_links l
JOIN core.structure_molecule_sources ss USING (structure_molecule_id)
JOIN core.activity_molecule_sources sa USING (activity_molecule_id)
JOIN derived.molecule_link_types t USING (molecule_link_type_id)
ORDER BY 1, 2
"""


def test_link_molecules(tmp_path, make_pg_database, pdb_transport, no_sleep_policy):
    linker, _ = _both_sides(
        tmp_path,
        make_pg_database,
        pdb_transport,
        no_sleep_policy,
        extra_chembl=lambda url: _add_link_compounds(
            url, [CARAZOLOL_S_COMPOUND, *SIMILAR_COMPOUNDS]
        ),
    )
    result = link_molecules(linker, workers=1)

    assert [tuple(r) for r in _rows(linker, LINKS_QUERY)] == [
        # (R) against (S) at a centre no tautomer shift touches.
        ("CAU", "CHEMBL_CARAZOLOL_R", "stereo_different", None, False, False, 1.0),
        # Curated racemate (AND group) and undefined centre both enumerate to {R, S} ⊇ {S}.
        ("CAU", "CHEMBL_CARAZOLOL_RAC", "stereo_subset", "structure_in_activity", True, None, 1.0),
        # Drawn (S) without a curated chirality: absolute, the same molecule as CAU.
        ("CAU", "CHEMBL_CARAZOLOL_S", "identical", None, True, None, 1.0),
        (
            "CAU",
            "CHEMBL_CARAZOLOL_UNDEF",
            "stereo_subset",
            "structure_in_activity",
            False,
            None,
            1.0,
        ),  # fmt: skip
        # The same scaffold: level 5 whatever the coefficient, which is recorded.
        ("CAU", "CHEMBL_CARBAZOLOL", "scaffold", None, False, None, CARBAZOLOL_TANIMOTO),
        ("STI", "CHEMBL941", "identical", None, True, None, 1.0),
        ("STI", "CHEMBL_DUP", "identical", None, True, None, 1.0),  # merged with CHEMBL941
        ("STI", "CHEMBL_IMATINIB_PHENYL", "similar", None, False, None, 0.868),
        ("STI", "CHEMBL_NILOTINIB", "similar", None, False, None, 0.517),
        # TFA: counter-ion.
        ("STI", "CHEMBL_TFA_SALT", "processed_identical", None, True, None, 1.0),
    ]
    assert result.sample == "full"
    assert result.counts == {
        "identical": 2,
        "processed_identical": 1,
        "stereo_subset": 2,
        "stereo_different": 1,
        "scaffold": 1,
        "similar": 2,
        "tautomeric_stereo_only": 0,
    }
    # The carbazole scaffold (13 heavy atoms) passes the default cutoff of 7.
    assert (result.min_scaffold_atoms, result.n_linked_scaffolds) == (7, result.n_shared_scaffolds)
    run_info = dict(
        _rows(linker, "SELECT key, value FROM derived.run_info WHERE component = 'molecule_links'")
    )
    assert run_info["min_scaffold_atoms"] == "7" and "C1CCOCC1" in run_info["scaffold_allow_list"]
    assert run_info["min_tanimoto"] == "0.5" and run_info["fingerprint"].startswith("morgan")

    # A higher floor drops nilotinib; scaffold links keep their coefficient below it.
    stricter = link_molecules(linker, min_tanimoto=0.6, workers=1)
    assert (stricter.counts["similar"], stricter.counts["scaffold"]) == (1, 1)

    # Above the cutoff only allow-listed scaffolds get scaffold links.
    carbazole = canonical_scaffold("c1ccc2c(c1)[nH]c1ccccc12")
    assert link_molecules(linker, scaffold_rule=ScaffoldRule(100)).counts["scaffold"] == 0
    allowed = ScaffoldRule(100, frozenset({carbazole}))
    assert link_molecules(linker, scaffold_rule=allowed).counts["scaffold"] == 1
    # A new build empties the links (their keys are stale).
    build_structure(linker, tmp_path, workers=1)
    assert _rows(linker, "SELECT COUNT(*) FROM derived.molecule_links") == [(0,)]

    # The racemate and the (S) form share an InChIKey but are two molecules (D19).
    carazolol_key = Chem.MolToInchiKey(Chem.MolFromSmiles(CARAZOLOL_S))
    assert _rows(
        linker,
        "SELECT COUNT(*) FROM core.activity_molecules WHERE inchikey = :k",
        {"k": carazolol_key},
    ) == [(2,)]

    # Both sides must have searched for the canonical tautomer alike.
    build_structure(linker, tmp_path, workers=1, max_tautomers=50)
    with pytest.raises(LinkError, match="different max_tautomers"):
        link_molecules(linker)
    # ... and been registered (D19), not built by the previous ChEMBL-pipeline code.
    build_structure(linker, tmp_path, workers=1)
    with make_engine(linker).begin() as conn:
        conn.execute(text("DELETE FROM core.build_info WHERE key = 'standardization'"))
    with pytest.raises(LinkError, match="current registration"):
        link_molecules(linker)


def test_sample_keeps_related_molecules_together(
    tmp_path, make_pg_database, pdb_transport, no_sleep_policy
):
    # The fake ChEMBL has CHEMBL1862, so the packaged extras would add its activities.
    linker, chembl = _both_sides(
        tmp_path, make_pg_database, pdb_transport, no_sleep_policy, sample=2, extras=SampleExtras()
    )
    info = dict(_rows(linker, "SELECT side || ':' || key, value FROM core.build_info"))
    assert info["structure:sample"] == info["activity:sample"] == "1/2"

    # The SQL bucket rule and its Python twin agree, on both sides.
    built = {r[0] for r in _rows(linker, "SELECT comp_id FROM core.structure_molecule_sources")}
    candidates = _rows(
        linker,
        "SELECT comp_id, inchikey FROM pdb_staging.ccd_components WHERE comp_id IN ('CAU', 'STI')",
    )
    assert built == {comp for comp, key in candidates if in_sample(key, 2)}
    compounds = dict(_rows(chembl, "SELECT molregno, standard_inchi_key FROM compound_structures"))
    kept = {
        r[0] for r in _rows(linker, "SELECT chembl_molregno FROM core.activity_molecule_sources")
    }
    parent = {6: 1}  # molecule_hierarchy
    in_bucket = {m for m in compounds if in_sample(compounds[parent.get(m, m)] or "", 2)}
    assert kept <= in_bucket
    # Salts follow their ChEMBL parent: the TFA salt goes with imatinib, whatever its own key.
    imatinib_in = in_sample(compounds[1], 2)
    assert (6 in kept) == (1 in kept) == imatinib_in
    # Carazolol and its stereoisomers share a connectivity block: all in or all out.
    carazolols = {9, 10, 11}
    assert carazolols <= kept or not carazolols & kept

    link_molecules(linker)  # same sample on both sides: fine
    build_structure(linker, tmp_path, workers=1)  # now full vs. 1/2
    with pytest.raises(LinkError, match="different sample"):
        link_molecules(linker)


def test_sample_extras_add_whole_entries_and_targets(
    tmp_path, make_pg_database, pdb_transport, no_sleep_policy
):
    """The extras (``sample_extras.toml``) come on top of the bucket rule, on both sides."""
    keys = [
        "KTUFNOKKBVMGRW-UHFFFAOYSA-N",  # imatinib (STI, CHEMBL941)
        Chem.MolToInchiKey(Chem.MolFromSmiles(CARAZOLOL_S)),
    ]
    # A sample so sparse that the bucket alone keeps none of the test's molecules.
    sample = next(n for n in range(1000, 2000) if not any(in_sample(k, n) for k in keys))
    extras = SampleExtras(pdb_ids=("1IEP",), chembl_targets=("CHEMBL1862",))
    linker, _ = _both_sides(
        tmp_path, make_pg_database, pdb_transport, no_sleep_policy, sample=sample, extras=extras
    )

    entries = _rows(linker, "SELECT pdb_id FROM core.structure_entries ORDER BY 1")
    assert entries == [("1IEP",)]  # not 2RH1 (CAU)
    assays = _rows(
        linker,
        """SELECT DISTINCT a.chembl_id, t.chembl_id FROM core.activity_entry_details x
           JOIN core.activity_assays a USING (activity_assay_id)
           JOIN core.activity_targets t USING (activity_target_id) ORDER BY 1""",
    )
    # All ABL1 assays, the variant assays included; not the complex (CHEMBL2095).
    assert [tuple(r) for r in assays] == [
        ("CHEMBL_A1", "CHEMBL1862"),
        ("CHEMBL_A3", "CHEMBL1862"),
        ("CHEMBL_A5", "CHEMBL1862"),
    ]
    info = dict(_rows(linker, "SELECT side || ':' || key, value FROM core.build_info"))
    assert info["structure:sample_extras"] == info["activity:sample_extras"] == extras.label()
    link_molecules(linker)

    build_structure(linker, tmp_path, workers=1, sample=sample, extras=SampleExtras())
    with pytest.raises(LinkError, match="different sample_extras"):
        link_molecules(linker)


def _fake_alignments(url: str) -> None:
    """Pretend BLAST ran: 1IEP's sequence matches ABL1 exactly, and its T315I variant
    with one substitution at SEQRES position 93 (Thr315)."""
    engine = make_engine(url)
    with engine.begin() as conn:
        structure_id, sequence = conn.execute(
            text(
                "SELECT s.structure_sequence_id, s.sequence FROM core.structure_chains ch "
                "JOIN core.structure_sequences s USING (structure_sequence_id) "
                "WHERE ch.pdb_id = '1IEP' AND ch.asym_id = 'A'"
            )
        ).one()
        assert sequence[92] == "T"  # Thr315
        n = len(sequence)
        activity = dict(
            conn.execute(
                text("SELECT sequence, activity_sequence_id FROM core.activity_sequences")
            ).all()
        )
        for activity_id, n_identical, btop in (
            (activity["MKINASE"], n, str(n)),
            (activity["MKINASE-T315I"], n - 1, f"92TI{n - 93}"),
        ):
            identity = round(100 * n_identical / n, 3)
            values = {
                "s": structure_id, "a": activity_id, "i": identity, "k": n_identical, "n": n,
                "b": btop,
            }  # fmt: skip
            conn.execute(
                text(
                    "INSERT INTO derived.sequence_alignments VALUES "
                    "(:s, :a, 1, :i, :k, :n, 0, 0, 0, 1, :n, 1, :n, 0, 500, 1000, :b)"
                ),
                values,
            )
            conn.execute(
                text(
                    "INSERT INTO derived.sequence_matches (structure_sequence_id, "
                    "activity_sequence_id, identity, alignment_length, n_mismatches, n_gaps, "
                    "structure_coverage, activity_coverage, shorter_coverage, evalue, bit_score, "
                    "n_hsps, is_linked) "
                    "VALUES (:s, :a, :i, :n, 0, 0, 100, 100, 100, 0, 500, 1, true)"
                ),
                values,
            )
    engine.dispose()


ENTRY_LINKS_QUERY = """
SELECT d.ligand_asym_id, d.chembl_activity_id, t.name, d.n_contact_chains, d.n_compared_chains,
       d.n_site_residues, d.n_site_identical, d.n_site_unaligned, d.n_site_other_chain_residues,
       d.has_site_mutation, d.site_mutations
FROM derived.entry_link_details d
JOIN derived.molecule_link_types t USING (molecule_link_type_id)
ORDER BY 1, 2
"""


def _add_kinase_family(url: str) -> None:
    """A PROTEIN FAMILY target with ABL1's sequence and another member, and one imatinib
    activity on it: its match equals ABL1's, so only the target type tells them apart."""
    engine = make_engine(url)
    with engine.begin() as conn:
        for statement in (
            "INSERT INTO target_dictionary VALUES "
            "(4, 'CHEMBL_FAM', 'Kinase family', 'PROTEIN FAMILY', 'Homo sapiens', 9606)",
            "INSERT INTO component_sequences VALUES (40, 'Q88888', 'MOTHERKINASE', 'PROTEIN')",
            "INSERT INTO target_components VALUES (4, 10), (4, 40)",
            "INSERT INTO assays (assay_id, chembl_id, doc_id, tid, description, assay_type, "
            "confidence_score, relationship_type, src_id) "
            "VALUES (6, 'CHEMBL_A6', 500, 4, 'Kinase family panel', 'B', 4, 'H', 1)",
            "INSERT INTO activities (activity_id, assay_id, doc_id, molregno, standard_type) "
            "VALUES (1012, 6, 500, 1, 'IC50')",
        ):
            conn.execute(text(statement))
    engine.dispose()


def test_link_entries(tmp_path, make_pg_database, pdb_transport, no_sleep_policy):
    def extra(url):
        _add_kinase_family(url)
        _add_link_compounds(url, SIMILAR_COMPOUNDS)

    linker, _ = _both_sides(
        tmp_path, make_pg_database, pdb_transport, no_sleep_policy, extra_chembl=extra
    )
    link_molecules(linker, workers=1)
    _fake_alignments(linker)
    result = link_entries(linker)

    rows = [tuple(r) for r in _rows(linker, ENTRY_LINKS_QUERY)]
    # Both imatinib copies of 1IEP (label chains G on A, J on B), each linked to every
    # imatinib activity on ABL1. The carazolols are on ABL1 too, but 2RH1's sequence has
    # no match, so CAU gets no entry links.
    assert [(r[0], r[1], r[2]) for r in rows] == [
        (copy, activity, kind)
        for copy in ("G", "J")
        for activity, kind in (
            (1001, "identical"),
            (1002, "identical"),  # CHEMBL_DUP, merged with CHEMBL941
            (1006, "identical"),  # T315I variant
            (1008, "processed_identical"),  # TFA salt
            (1011, "identical"),  # T315I variant (variant 101, same sequence)
            (1012, "identical"),  # the kinase family
            (2014, "similar"),  # the phenyl analogue, Tanimoto 0.868
            (2015, "similar"),  # nilotinib, 0.517
        )
    ]
    by_key = {(r[0], r[1]): r[3:] for r in rows}
    # Wild type: every binding-site residue identical, one touched and compared chain.
    assert by_key[("G", 1001)] == (1, 1, 23, 23, 0, 0, False, None)
    # T315I: Thr315 sits in both binding sites.
    assert by_key[("G", 1006)][-2:] == (True, "A:T315I")
    assert by_key[("J", 1006)][-2:] == (True, "B:T315I")
    assert (result.n_links, result.n_links_with_mutation) == (16, 4)
    # One chain sequence, one ABL1 sequence: complete on both sides, the whole site compared.
    [metrics] = _rows(
        linker,
        """SELECT identity, best_pair_identity, bit_score, n_matched_structure_sequences,
                  n_structure_sequences, n_matched_activity_sequences, n_activity_sequences,
                  site_coverage, compared_pairs
           FROM derived.entry_link_details
           WHERE ligand_asym_id = 'G' AND chembl_activity_id = 1006""",
    )
    assert float(metrics[0]) == float(metrics[1]) < 100.0  # one pair: merged = best
    assert tuple(metrics[2:8]) == (500.0, 1, 1, 1, 1, 1)
    assert metrics[8].startswith("A:P00519 99.")
    assert _rows(linker, "SELECT COUNT(*) FROM derived.entry_links") == [(16,)]

    # Best link per copy: at the best molecule level (identical; the TFA salt's parent
    # link is ranked only within its own level), ABL1 and the family match alike, so the
    # type decides (single protein first); the T315I variant has a binding-site mutation
    # and comes last. At the similar level the Tanimoto band comes first (ranking B).
    ranks = _rows(
        linker,
        """SELECT chembl_activity_id, target_type, tanimoto::float, level_rank, target_rank,
                  is_best_link, n_best_targets
           FROM derived.entry_link_details WHERE ligand_asym_id = 'G' ORDER BY 1""",
    )
    assert [tuple(r) for r in ranks] == [
        (1001, "SINGLE PROTEIN", 1.0, 1, 1, True, 1),
        (1002, "SINGLE PROTEIN", 1.0, 1, 1, True, 1),
        (1006, "SINGLE PROTEIN", 1.0, 3, 3, False, 1),
        (1008, "SINGLE PROTEIN", 1.0, 1, None, False, None),
        (1011, "SINGLE PROTEIN", 1.0, 3, 3, False, 1),
        (1012, "PROTEIN FAMILY", 1.0, 2, 2, False, 1),
        (2014, "SINGLE PROTEIN", 0.868, 1, None, False, None),
        (2015, "SINGLE PROTEIN", 0.517, 2, None, False, None),
    ]
    assert (result.n_copies_linked, result.n_copies_with_tie, result.n_best_links) == (2, 0, 4)
    # The copy's flags, for filtering: imatinib in 1IEP is the ligand of interest, not covalent.
    assert _rows(
        linker,
        "SELECT DISTINCT is_subject_of_investigation, is_covalent FROM derived.entry_link_details",
    ) == [(True, False)]

    # A copy that touches no chain with a linked sequence gets no links.
    engine = make_engine(linker)
    with engine.begin() as conn:
        for table in ("ligand_neighbor_residues", "ligand_chain_contacts"):
            conn.execute(
                text(
                    f"DELETE FROM pdb_staging.{table} "
                    "WHERE entry_id = '1IEP' AND ligand_asym_id = 'J'"
                )
            )
    engine.dispose()
    link_entries(linker)
    assert {r[0] for r in _rows(linker, ENTRY_LINKS_QUERY)} == {"G"}

    # Relinking molecules empties the entry links, which would be stale.
    link_molecules(linker)
    assert _rows(linker, "SELECT COUNT(*) FROM derived.entry_links") == [(0,)]


# --- PDBbind (D17) -----------------------------------------------------------------

# Hand-written PDBbind index files with made-up values (PDBbind may not be redistributed).
PDBBIND_FIXTURES = REPO / "tests" / "fixtures" / "pdbbind"
STI_KEY = "KTUFNOKKBVMGRW-UHFFFAOYSA-N"


def _load_pdbbind(tmp_path, url: str) -> None:
    """The fixture PDBbind, plus two obsolete CCD codes: OB1 replaced by CAU, OB2 by nothing."""
    register_pdbbind(tmp_path, PDBBIND_FIXTURES)
    load_pdbbind(tmp_path / "pdbbind" / "2020", url)
    engine = make_engine(url)
    with engine.begin() as conn:
        conn.execute(
            text(
                "INSERT INTO pdb_staging.ccd_components "
                "(comp_id, smiles, release_status, replaced_by) "
                "VALUES ('OB1', 'CCO', 'OBS', 'CAU'), ('OB2', 'CCO', 'OBS', NULL)"
            )
        )
    engine.dispose()


def _fake_identical_matches(url: str) -> None:
    """Pretend BLAST ran: every structure sequence matches the identical activity sequence."""
    engine = make_engine(url)
    with engine.begin() as conn:
        conn.execute(
            text(
                """INSERT INTO derived.sequence_alignments
                   SELECT s.structure_sequence_id, a.activity_sequence_id, 1, 100, s.length,
                          s.length, 0, 0, 0, 1, s.length, 1, s.length, 0, 1000, 2000,
                          s.length::text
                   FROM core.structure_sequences s
                   JOIN core.activity_sequences a USING (sequence_md5)"""
            )
        )
        conn.execute(
            text(
                """INSERT INTO derived.sequence_matches (structure_sequence_id,
                       activity_sequence_id, identity, alignment_length, n_mismatches, n_gaps,
                       structure_coverage, activity_coverage, shorter_coverage, evalue,
                       bit_score, n_hsps, is_linked)
                   SELECT s.structure_sequence_id, a.activity_sequence_id, 100, s.length, 0, 0,
                          100, 100, 100, 0, 1000, 1, true
                   FROM core.structure_sequences s
                   JOIN core.activity_sequences a USING (sequence_md5)"""
            )
        )
    engine.dispose()


PDBBIND_ENTRIES_QUERY = """
SELECT e.pdbbind_pdb_id, x.comp_id, x.type, x.relation, x.value::float, x.units,
       x.standard_value::float, x.standard_units, x.pchembl_value::float, x.bao_endpoint,
       x.activity_comment, x.activity_assay_id, x.chembl_molregno, t.name, t.target_type,
       t.n_sequences, t.chembl_tid
FROM core.activity_entries e
JOIN core.activity_entry_details x USING (activity_entry_id)
JOIN core.activity_targets t USING (activity_target_id)
WHERE e.source = 'pdbbind'
ORDER BY 1
"""


def test_pdbbind_activities(tmp_path, make_pg_database, pdb_transport, no_sleep_policy):
    linker, chembl = _both_sides(tmp_path, make_pg_database, pdb_transport, no_sleep_policy)
    chembl_query = (
        "SELECT chembl_activity_id, activity_entry_id, activity_target_id "
        "FROM core.activity_entries ORDER BY 1"
    )
    chembl_only = _rows(linker, chembl_query)
    _load_pdbbind(tmp_path, linker)

    result = build_activity(linker, chembl, tmp_path, workers=1)

    # ChEMBL's entries and targets keep their keys; PDBbind's are numbered after them.
    assert _rows(linker, f"{chembl_query} LIMIT {len(chembl_only)}") == chembl_only
    entries = [tuple(r) for r in _rows(linker, PDBBIND_ENTRIES_QUERY)]
    assert [r[:11] for r in entries] == [
        ("1IEP", "STI", "Kd", "=", 10.0, "nM", 10.0, "nM", 8.0, "BAO_0000034", None),
        ("2RH1", "CAU", "Ki", "<=", 0.2, "nM", 0.2, "nM", None, "BAO_0000192", None),
        ("4HHB", "CAU", "Kd", "=", 10.0, "uM", 10000.0, "nM", 5.0, "BAO_0000034", None),
    ]
    # No assay or ChEMBL compound; the target is the entry's distinct protein sequences.
    assert {r[11:13] for r in entries} == {(None, None)}
    assert [r[13:] for r in entries] == [
        ("PROTO-ONCOGENE TYROSINE-PROTEIN KINASE ABL1", "SINGLE PROTEIN", 1, None),
        ("BETA-2 ADRENERGIC RECEPTOR", "SINGLE PROTEIN", 1, None),
        ("HEMOGLOBIN", "PROTEIN COMPLEX", 2, None),  # alpha and beta chains
    ]
    assert result.counts["pdbbind_activity_entries"] == 3
    assert result.counts["pdbbind_activity_targets"] == 3

    # Not merged with ChEMBL's imatinib (D17).
    assert _rows(
        linker,
        f"SELECT source FROM core.activity_molecules WHERE inchikey = '{STI_KEY}' ORDER BY 1",
    ) == [("chembl",), ("pdbbind",)]
    assert _rows(
        linker,
        "SELECT comp_id FROM core.activity_molecule_sources WHERE source = 'pdbbind' ORDER BY 1",
    ) == [("CAU",), ("STI",)]

    skipped = {
        (r["pdb_id"], r["comp_id"], r["reason"])
        for r in csv.DictReader(result.reports["pdbbind_skipped"].open())
    }
    assert skipped == {
        ("1ABC", "", "peptide"),
        ("1ABD", "", "several_codes"),
        ("1ABE", "", "not_in_ccd"),  # NLG is not in the fixture CCD
        ("1ABF", "", "unparsed_affinity"),
        ("1IEP", "STI", "duplicate_pdb_id"),  # the second line for 1IEP
        ("9OB1", "CAU", "entry_not_in_pdb"),  # OB1 replaced by CAU
        ("9OB2", "", "obsolete_code"),
        ("9XYZ", "STI", "entry_not_in_pdb"),
    }
    not_in_entry = list(csv.DictReader(result.reports["pdbbind_ligand_not_in_entry"].open()))
    assert [(r["pdb_id"], r["comp_id"]) for r in not_in_entry] == [("4HHB", "CAU")]
    info = dict(_rows(linker, "SELECT key, value FROM core.build_info WHERE side = 'activity'"))
    assert (info["pdbbind_release"], info["pdb_release"]) == ("2020", "r1")

    # A PDBbind ligand is identical to its own CCD component on the structure side ...
    link_molecules(linker)
    links = _rows(
        linker,
        """SELECT ss.comp_id, t.name FROM derived.molecule_links l
           JOIN core.structure_molecule_sources ss USING (structure_molecule_id)
           JOIN core.activity_molecule_sources sa USING (activity_molecule_id)
           JOIN derived.molecule_link_types t USING (molecule_link_type_id)
           WHERE sa.source = 'pdbbind' AND sa.comp_id = ss.comp_id ORDER BY 1""",
    )
    assert [tuple(r) for r in links] == [("CAU", "identical"), ("STI", "identical")]
    # ... and its activity links to its own complex, as the best link.
    _fake_identical_matches(linker)
    link_entries(linker)
    own = _rows(
        linker,
        """SELECT d.pdb_id, d.ligand_asym_id, d.pdbbind_pdb_id, t.name, d.identity::float,
                  d.target_type, d.is_best_link, d.chembl_activity_id
           FROM derived.entry_link_details d
           JOIN derived.molecule_link_types t USING (molecule_link_type_id)
           WHERE d.activity_source = 'pdbbind' ORDER BY 1, 2""",
    )
    assert [(r[0], r[2], r[3], r[4], r[6], r[7]) for r in own] == [
        ("1IEP", "1IEP", "identical", 100.0, True, None),
        ("1IEP", "1IEP", "identical", 100.0, True, None),  # both imatinib copies
        ("2RH1", "2RH1", "identical", 100.0, True, None),
    ]

    # Best links per activity source: with ChEMBL's ABL1 matching 1IEP too (bit score 500
    # against PDBbind's 1000), each source keeps its own best link for the copy.
    _fake_alignments(linker)
    link_entries(linker)
    best_query = """SELECT activity_source, COALESCE(chembl_activity_id::text, pdbbind_pdb_id)
                    FROM derived.entry_link_details
                    WHERE ligand_asym_id = 'G' AND is_best_link ORDER BY 1, 2"""
    best = [tuple(r) for r in _rows(linker, best_query)]
    assert best == [("chembl", "1001"), ("chembl", "1002"), ("pdbbind", "1IEP")]
    # --selection-only re-ranks the existing links to the same result.
    engine = make_engine(linker)
    with engine.begin() as conn:
        conn.execute(text("UPDATE derived.entry_link_details SET is_best_link = NOT is_best_link"))
    engine.dispose()
    reselected = reselect_best_links(linker)
    assert [tuple(r) for r in _rows(linker, best_query)] == best
    assert set(reselected.best_by_source) == {"chembl", "pdbbind"}
    assert dict(
        _rows(
            linker,
            "SELECT key, value FROM derived.run_info WHERE component = 'entry_links' "
            "AND key = 'best_link_scope'",
        )
    ) == {"best_link_scope": "per activity source"}

    # The PDBbind rows depend on pdb_staging: a structure side from another PDB
    # release can't be linked with them.
    engine = make_engine(linker)
    with engine.begin() as conn:
        conn.execute(
            text(
                "UPDATE core.build_info SET value = 'r0' "
                "WHERE side = 'structure' AND key = 'pdb_release'"
            )
        )
    engine.dispose()
    with pytest.raises(LinkError, match="PDB release"):
        link_molecules(linker)

    # Without PDBbind (`--no-pdbbind`), the build is ChEMBL's alone.
    without = build_activity(linker, chembl, tmp_path, workers=1, include_pdbbind=False)
    assert "pdbbind_activity_entries" not in without.counts
    assert _rows(linker, chembl_query) == chembl_only

    # Sample (D14): a PDBbind row is in the sample with its own PDB entry.
    sample = next(n for n in range(1000, 2000) if not in_sample(STI_KEY, n))
    build_activity(
        linker, chembl, tmp_path, workers=1, sample=sample, extras=SampleExtras(pdb_ids=("1IEP",))
    )
    assert _rows(
        linker, "SELECT pdbbind_pdb_id FROM core.activity_entries WHERE source = 'pdbbind'"
    ) == [("1IEP",)]

    # Downgrading 0014 drops the PDBbind rows and keeps ChEMBL's; upgrading restores the
    # columns (the next build fills PDBbind again).
    build_activity(linker, chembl, tmp_path, workers=1)
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", linker.replace("%", "%%"))
    counts = (
        "SELECT (SELECT COUNT(*) FROM core.activity_entries), "
        "(SELECT COUNT(*) FROM core.activity_molecule_sources), "
        "(SELECT COUNT(*) FROM core.activity_targets)"
    )
    by_source = "SELECT source, COUNT(*) FROM core.{} GROUP BY 1 ORDER BY 1"
    before = {
        table: dict(_rows(linker, by_source.format(table)))
        for table in ("activity_entries", "activity_molecule_sources", "activity_targets")
    }
    assert all(set(n) == {"chembl", "pdbbind"} for n in before.values())
    command.downgrade(config, "0013")
    assert _rows(linker, counts) == [
        tuple(before[t]["chembl"] for t in before)  # only ChEMBL's rows are left
    ]
    command.upgrade(config, "head")
    assert _rows(linker, by_source.format("activity_entries")) == [
        ("chembl", before["activity_entries"]["chembl"])
    ]


# --- BindingDB (D18) ------------------------------------------------------------------

BINDINGDB_EXCERPT = REPO / "tests" / "fixtures" / "bindingdb" / "BindingDB_excerpt.tsv"


def _bindingdb_line(lines: list[str], sequence: str, **values: str) -> str:
    """A line in the excerpt's layout: reactant set 63816's with ``values`` by header name."""
    from linktothevast.ingestion.sources.bindingdb import tsv

    header = tsv.Header.parse(lines[0])
    fields = next(line for line in lines if line.startswith("63816\t")).split("\t")
    for kind in tsv.MEASUREMENT_KINDS:
        fields[header.columns[kind.column]] = ""
    fields[header.columns[tsv.CHAIN_SEQUENCE.format(n=1)]] = sequence
    for name, value in values.items():
        fields[header.columns[name]] = value
    return "\t".join(fields)


def _load_bindingdb(tmp_path, url: str) -> None:
    """The excerpt, plus imatinib on 1IEP's ABL1 chain, once curated and once from ChEMBL."""
    import zipfile

    from linktothevast.ingestion.sources.bindingdb import tsv
    from linktothevast.ingestion.sources.bindingdb.download import register_bindingdb
    from linktothevast.ingestion.sources.bindingdb.load import load_bindingdb

    (abl1,) = _rows(
        url,
        """SELECT DISTINCT s.sequence FROM core.structure_chains c
           JOIN core.structure_sequences s USING (structure_sequence_id)
           WHERE c.pdb_id = '1IEP'""",
    )
    lines = BINDINGDB_EXCERPT.read_text(encoding="utf-8").splitlines()
    imatinib = {
        tsv.SMILES: IMATINIB,
        tsv.INCHIKEY: STI_KEY,
        tsv.TARGET_NAME: "Tyrosine-protein kinase ABL1",
        "Kd (nM)": "10",
        tsv.ENTRY_DOI: "10.7270/TEST1",
        tsv.ARTICLE_DOI: "10.1000/test",
        tsv.COMPLEX_PDB_IDS: "1IEP",
        tsv.CHAIN_SWISSPROT_ID.format(n=1): "P00519 P00520",  # BindingDB lists some like this
    }
    lines.append(
        _bindingdb_line(
            lines, abl1[0], **{tsv.REACTANT_SET_ID: "90000001", tsv.MONOMER_ID: "90000001"},
            **imatinib,
        )
    )  # fmt: skip
    lines.append(
        _bindingdb_line(
            lines, abl1[0], **{tsv.REACTANT_SET_ID: "90000002", tsv.MONOMER_ID: "90000002"},
            **{**imatinib, tsv.DATA_SOURCE: "ChEMBL"},
        )
    )  # fmt: skip
    archive = tmp_path / "in" / "BindingDB_All_202612_tsv.zip"
    archive.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("BindingDB_All.tsv", "\n".join(lines) + "\n")
    register_bindingdb(tmp_path, archive)
    load_bindingdb(tmp_path / "bindingdb" / "202612", url)


BINDINGDB_ENTRIES_QUERY = """
SELECT e.bindingdb_reactant_set_id, x.type, x.relation, x.value::float, x.standard_units,
       x.pchembl_value::float, x.bindingdb_monomer_id, t.target_type, t.mutation,
       d.bindingdb_entry_doi
FROM core.activity_entries e
JOIN core.activity_entry_details x USING (activity_entry_id)
JOIN core.activity_targets t USING (activity_target_id)
LEFT JOIN core.activity_documents d USING (activity_document_id)
WHERE e.source = 'bindingdb'
ORDER BY 1, 2
"""


def test_export_variants(tmp_path, make_pg_database, pdb_transport, no_sleep_policy):
    """D22: the public export has no PDBbind row; the internal one has them all."""
    import pyarrow.parquet as pq

    linker, chembl = _both_sides(tmp_path, make_pg_database, pdb_transport, no_sleep_policy)
    _load_pdbbind(tmp_path, linker)
    build_activity(linker, chembl, tmp_path, workers=1)
    link_molecules(linker)
    _fake_identical_matches(linker)
    link_entries(linker)
    by_source = dict(
        _rows(
            linker,
            "SELECT activity_source, count(*) FROM derived.entry_link_details GROUP BY 1",
        )
    )
    assert by_source.get("pdbbind")

    public = export_tables(linker, tmp_path / "exports")
    internal = export_tables(linker, tmp_path / "exports", with_pdbbind=True)

    assert public.directory.name.endswith("_public")
    assert internal.directory.name.endswith("_internal-with-pdbbind")
    rows = {
        name: pq.read_table(result.directory / "ligand_activities.parquet")
        for name, result in (("public", public), ("internal", internal))
    }
    assert set(rows["public"].column("activity_source").to_pylist()) <= {"chembl", "bindingdb"}
    assert rows["public"].num_rows == sum(n for s, n in by_source.items() if s != "pdbbind")
    assert rows["internal"].num_rows == sum(by_source.values())
    sources = pq.read_table(public.directory / "molecule_sources.parquet")
    assert "pdbbind" not in sources.column("source").to_pylist()
    assert "INTERNAL" in (internal.directory / "README.md").read_text()
    assert "CC BY-SA 3.0" in (public.directory / "README.md").read_text()
    # An existing export is kept unless --replace.
    with pytest.raises(Exception, match="exists"):
        export_tables(linker, tmp_path / "exports")


def test_load_bindingdb(tmp_path, make_pg_database):
    linker = make_pg_database()
    import zipfile

    from linktothevast.ingestion.sources.bindingdb.download import register_bindingdb
    from linktothevast.ingestion.sources.bindingdb.load import load_bindingdb

    archive = tmp_path / "BindingDB_All_202612_tsv.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.write(BINDINGDB_EXCERPT, "BindingDB_All.tsv")
    register_bindingdb(tmp_path, archive)
    result = load_bindingdb(tmp_path / "bindingdb" / "202612", linker)
    assert result.counts == {
        "sequences": 8,
        "reactant_sets": 9,
        "measurements": 10,
        "chains": 10,
    }
    assert result.by_source["ChEMBL"] == 1
    assert dict(result.skipped) == {"invalid_sequence": 1, "no_measurement": 1}
    info = dict(_rows(linker, "SELECT key, value FROM bindingdb_staging.load_info"))
    assert (info["release"], info["n_reactant_sets"]) == ("202612", "9")
    assert _rows(
        linker,
        "SELECT type, relation, standard_value::float, pchembl_value::float "
        "FROM bindingdb_staging.measurements WHERE reactant_set_id = 435",
    ) == [("IC50", ">", 3000.0, None)]
    # Loading again replaces the schema (no leftover loading schema).
    load_bindingdb(tmp_path / "bindingdb" / "202612", linker)
    assert _rows(
        linker, "SELECT nspname FROM pg_namespace WHERE nspname LIKE 'bindingdb%' ORDER BY 1"
    ) == [("bindingdb_staging",)]


def test_bindingdb_activities(tmp_path, make_pg_database, pdb_transport, no_sleep_policy):
    linker, chembl = _both_sides(tmp_path, make_pg_database, pdb_transport, no_sleep_policy)
    chembl_query = (
        "SELECT chembl_activity_id, activity_entry_id, activity_target_id "
        "FROM core.activity_entries ORDER BY 1"
    )
    chembl_only = _rows(linker, chembl_query)
    _load_bindingdb(tmp_path, linker)

    result = build_activity(linker, chembl, tmp_path, workers=1)

    # ChEMBL's entries keep their keys; BindingDB's are numbered after them.
    assert _rows(linker, f"{chembl_query} LIMIT {len(chembl_only)}") == chembl_only
    entries = [tuple(r) for r in _rows(linker, BINDINGDB_ENTRIES_QUERY)]
    ids = [r[0] for r in entries]
    # The ChEMBL row (50000015, and the ChEMBL copy of imatinib) is left out.
    assert 50000015 not in ids and 90000002 not in ids
    assert sorted(set(ids)) == [435, 4812, 4962, 19212, 59362, 63816, 90000001]
    assert [r[1:6] for r in entries if r[0] == 63816] == [
        ("Kd", "=", 38900.0, "nM", 4.41),
        ("koff", "=", 1.94, "s-1", None),
        ("kon", "=", 49900.0, "M-1.s-1", None),
    ]
    assert [r[1:] for r in entries if r[0] == 90000001] == [
        ("Kd", "=", 10.0, "nM", 8.0, 90000001, "SINGLE PROTEIN", None, "10.7270/TEST1")
    ]
    assert {r[7] for r in entries if r[0] == 59362} == {"PROTEIN COMPLEX"}
    assert {r[8] for r in entries if r[0] == 19212} == {"I199F"}
    assert result.counts["bindingdb_activity_entries"] == len(entries)
    assert result.counts["bindingdb_chembl_lines_left_out"] == 2
    skipped = {
        (r["reactant_set_id"], r["reason"])
        for r in csv.DictReader(result.reports["bindingdb_skipped"].open())
    }
    assert skipped == {("871757", "invalid_sequence"), ("453", "no_measurement")}
    info = dict(_rows(linker, "SELECT key, value FROM core.build_info WHERE side = 'activity'"))
    assert info["bindingdb_release"] == "202612"

    # D21: the two accessions are split; the target shares 1IEP's VASTTAR (same chain
    # sequence), which also carries SIFTS' P00520.
    assert _rows(
        linker,
        """SELECT a.side, a.source, string_agg(a.accession, ' ' ORDER BY a.accession)
           FROM ids.public_target_accessions a
           WHERE a.public_target_id = (SELECT t.public_target_id FROM core.activity_entries e
                 JOIN core.activity_targets t USING (activity_target_id)
                 WHERE e.bindingdb_reactant_set_id = 90000001)
           GROUP BY 1, 2 ORDER BY 1, 2""",
    ) == [("activity", "bindingdb", "P00519 P00520"), ("structure", "sifts", "P00520")]

    # Not merged with ChEMBL's imatinib (D18); documents are BindingDB's curation sets.
    assert _rows(
        linker,
        f"SELECT source FROM core.activity_molecules WHERE inchikey = '{STI_KEY}' ORDER BY 1",
    ) == [("bindingdb",), ("chembl",)]
    assert _rows(
        linker,
        "SELECT doc_type, doi FROM core.activity_documents "
        "WHERE bindingdb_entry_doi = '10.7270/TEST1'",
    ) == [("PUBLICATION", "10.1000/test")]

    # BindingDB's imatinib is identical to STI and links to 1IEP's copies.
    link_molecules(linker)
    _fake_identical_matches(linker)
    link_entries(linker)
    links = _rows(
        linker,
        """SELECT d.pdb_id, d.bindingdb_reactant_set_id, t.name, d.identity::float,
                  d.is_best_link, d.chembl_activity_id, d.pdbbind_pdb_id
           FROM derived.entry_link_details d
           JOIN derived.molecule_link_types t USING (molecule_link_type_id)
           WHERE d.activity_source = 'bindingdb' ORDER BY 1, 2""",
    )
    assert [tuple(r) for r in links] == [
        ("1IEP", 90000001, "identical", 100.0, True, None, None),
        ("1IEP", 90000001, "identical", 100.0, True, None, None),  # both imatinib copies
    ]

    # Without BindingDB (`--no-bindingdb`), the build is ChEMBL's alone.
    without = build_activity(linker, chembl, tmp_path, workers=1, include_bindingdb=False)
    assert "bindingdb_activity_entries" not in without.counts
    assert _rows(linker, chembl_query) == chembl_only

    # Sample (D14): a row is in the sample with the complex BindingDB lists for it.
    sample = next(n for n in range(1000, 2000) if not in_sample(STI_KEY, n))
    build_activity(
        linker, chembl, tmp_path, workers=1, sample=sample, extras=SampleExtras(pdb_ids=("1IEP",))
    )
    assert (90000001,) in _rows(
        linker,
        "SELECT bindingdb_reactant_set_id FROM core.activity_entries WHERE source = 'bindingdb'",
    )

    # Downgrading 0015 drops the BindingDB rows and keeps ChEMBL's.
    build_activity(linker, chembl, tmp_path, workers=1)
    config = Config(str(REPO / "alembic.ini"))
    config.set_main_option("sqlalchemy.url", linker.replace("%", "%%"))
    by_source = "SELECT source, COUNT(*) FROM core.{} GROUP BY 1 ORDER BY 1"
    tables = ("activity_entries", "activity_documents", "activity_targets")
    before = {table: dict(_rows(linker, by_source.format(table))) for table in tables}
    assert all("bindingdb" in n for n in before.values())
    command.downgrade(config, "0014")
    for table in ("activity_entries", "activity_targets"):
        assert dict(_rows(linker, by_source.format(table))) == {
            s: n for s, n in before[table].items() if s != "bindingdb"
        }
    # 0014's documents have no source column: all that are left are ChEMBL's.
    assert _rows(linker, "SELECT COUNT(*) FROM core.activity_documents") == [
        (before["activity_documents"]["chembl"],)
    ]
    command.upgrade(config, "head")
