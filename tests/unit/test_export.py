"""The file exports (D22): table definitions, the PDBbind rule, README, and the writer."""

from __future__ import annotations

import gzip

import pyarrow.parquet as pq
import pytest

from linktothevast.export.tables import (
    LIGAND_ACTIVITIES,
    PDB_CHAIN_TARGETS,
    PG_TYPES,
    TABLES,
    Column,
    Table,
    directory_name,
    render_readme,
    setup_statements,
)
from linktothevast.export.write import ExportError, TableWriter


@pytest.mark.parametrize("table", TABLES, ids=lambda t: t.name)
def test_columns_are_unique_typed_and_described(table):
    names = [c.name for c in table.columns]
    assert len(names) == len(set(names))
    assert all(c.type in PG_TYPES for c in table.columns)
    assert all(c.description.strip() for c in table.columns)


@pytest.mark.parametrize("with_pdbbind", [False, True])
@pytest.mark.parametrize("table", TABLES, ids=lambda t: t.name)
def test_queries_fill_every_placeholder(table, with_pdbbind):
    sql = table.query(with_pdbbind=with_pdbbind)
    assert "{" not in sql and "}" not in sql
    assert sql.startswith("SELECT") and "ORDER BY" in sql


def test_public_variant_leaves_out_pdbbind_activities():
    public = LIGAND_ACTIVITIES.query(with_pdbbind=False)
    internal = LIGAND_ACTIVITIES.query(with_pdbbind=True)
    assert "WHERE d.activity_source <> 'pdbbind'" in public
    assert "pdbbind'" not in internal.split("WHERE", 1)[1].split("ORDER BY")[0]
    # The lookup tables follow the exported links, and drop PDBbind's source rows.
    setup = "\n".join(setup_statements(False))
    assert "FROM derived.entry_link_details d WHERE d.activity_source <> 'pdbbind'" in setup
    assert "am.source <> 'pdbbind'" in setup
    for table in TABLES:
        if "{source_filter" in table.from_sql or any(
            "{source_filter" in c.sql for c in table.columns
        ):
            assert "source <> 'pdbbind'" in table.query(with_pdbbind=False)


def test_structure_target_table_never_has_pdbbind_targets():
    for with_pdbbind in (False, True):
        sql = PDB_CHAIN_TARGETS.query(with_pdbbind=with_pdbbind)
        assert "t.source IN ('chembl', 'bindingdb')" in sql


def test_directory_names():
    assert directory_name("2026.12", with_pdbbind=False, sample=False) == (
        "linktothevast_2026.12_public"
    )
    assert directory_name("2026.12", with_pdbbind=True, sample=True) == (
        "linktothevast_2026.12_internal-with-pdbbind_sample"
    )


def _readme(with_pdbbind: bool) -> str:
    return render_readme(
        release="2026.12",
        with_pdbbind=with_pdbbind,
        sample=False,
        created_at="2026-12-11T00:00:00+00:00",
        versions={"ChEMBL": "ChEMBL_37", "PDBbind": "2020R1"} if with_pdbbind else {},
        row_counts={t.name: 10 for t in TABLES},
    )


def test_readme_licence_per_variant():
    public, internal = _readme(False), _readme(True)
    assert "CC BY-SA 3.0" in public and "INTERNAL" not in public
    assert "PDBbind v2020" not in public and "- PDBbind:" not in public
    assert "INTERNAL — NOT FOR REDISTRIBUTION" in internal and "PDBbind v2020" in internal
    for table in TABLES:  # the data dictionary lists every column
        assert all(f"| `{c.name}` |" in public for c in table.columns)


TOY = Table(
    name="toy",
    title="Toy",
    grain="one row",
    description="A toy table.",
    columns=(
        Column("pdb_id", "string", "x", "PDB ID."),
        Column("activity_source", "string", "x", "Source."),
        Column("n", "int64", "x", "Count."),
        Column("value", "float64", "x", "Value."),
        Column("flag", "bool", "x", "Flag."),
    ),
    from_sql="FROM x",
    order_by="1",
)


def test_writer_writes_parquet_and_tsv(tmp_path):
    rows = [("1IEP", "chembl", 3, 7.5, True), ("2RH1", "bindingdb", None, None, None)]
    with TableWriter(tmp_path, TOY, forbid_pdbbind=True) as writer:
        writer.write(rows[:1])
        writer.write(rows[1:])
        writer.write([])
    assert writer.n_rows == 2
    table = pq.read_table(tmp_path / "toy.parquet")
    assert [tuple(r.values()) for r in table.to_pylist()] == rows
    assert table.schema.field("n").metadata == {b"description": b"Count."}
    lines = gzip.open(tmp_path / "toy.tsv.gz", "rt").read().splitlines()
    assert lines[0].replace('"', "") == "pdb_id\tactivity_source\tn\tvalue\tflag"
    # Strings are quoted (CSV rules), so tabs and quotes inside values stay safe.
    assert lines[1:] == ['"1IEP"\t"chembl"\t3\t7.5\ttrue', '"2RH1"\t"bindingdb"\t\t\t']


def test_writer_refuses_pdbbind_rows_in_the_public_variant(tmp_path):
    with TableWriter(tmp_path, TOY, forbid_pdbbind=True) as writer:
        with pytest.raises(ExportError, match="PDBbind"):
            writer.write([("1IEP", "pdbbind", 1, 1.0, False)])
    with TableWriter(tmp_path, TOY, forbid_pdbbind=False) as writer:
        writer.write([("1IEP", "pdbbind", 1, 1.0, False)])
    assert writer.n_rows == 1
