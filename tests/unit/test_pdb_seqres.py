"""pdb_seqres.txt parser."""

import pytest

from bioactivity_linker.ingestion.sources.pdb import seqres


def test_iter_seqres_real_records(fixtures_dir):
    records = list(seqres.iter_seqres(fixtures_dir / "pdb" / "pdb_seqres_sample.txt"))
    assert len(records) == 7
    first = records[0]
    assert first["entry_id"] == "1IEP" and first["auth_asym_id"] == "A"
    assert first["mol_type"] == "protein"
    assert first["length"] == len(first["sequence"]) == 293
    assert first["description"] == "PROTO-ONCOGENE TYROSINE-PROTEIN KINASE ABL"
    assert {r["auth_asym_id"] for r in records if r["entry_id"] == "4HHB"} == set("ABCD")


def test_parse_header_extended_ids_and_wrapped_sequences(tmp_path):
    path = tmp_path / "s.txt"
    path.write_text(
        ">pdb_00001abc_AA mol:na length:6  RNA\nACG\nUUA\n>1abc_B mol:protein length:0\n"
    )
    records = list(seqres.iter_seqres(path))
    assert records[0]["entry_id"] == "PDB_00001ABC" and records[0]["auth_asym_id"] == "AA"
    assert records[0]["sequence"] == "ACGUUA"
    assert records[1]["description"] is None and records[1]["sequence"] == ""


def test_parse_header_rejects_garbage():
    with pytest.raises(ValueError):
        seqres.parse_header("not a header")
