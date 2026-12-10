"""SIFTS chain-to-UniProt parser (D21), on a real excerpt with its CRLF line endings."""

import pytest

from linktothevast.ingestion.sources.pdb import sifts


def test_parses_segments_with_author_chains(fixtures_dir):
    path = fixtures_dir / "pdb" / "pdb_chain_uniprot_sample.tsv"
    rows = list(sifts.iter_sifts(path))
    assert len(rows) == 10
    assert rows[1] == {
        "entry_id": "1IEP",
        "auth_asym_id": "A",
        "accession": "P00520",
        "res_beg": 7,
        "res_end": 293,
        "pdb_beg": "229",
        "pdb_end": None,  # unobserved end
        "sp_beg": 229,
        "sp_end": 515,
    }
    assert sifts.read_release(path) == "2026/12/06 - 23:05 | PDB: 49.26 | UniProt: 2026.04"


def test_insertion_codes_stay_text():
    row = sifts.parse_row(["1a2c", "L", "P00734", "1", "36", "1H", "15", "328", "363"])
    assert row["pdb_beg"] == "1H" and row["res_beg"] == 1


def test_rejects_another_layout(tmp_path):
    path = tmp_path / "x.tsv"
    path.write_text("PDB\tCHAIN\tACCESSION\n1abc\tA\tP12345\n")
    with pytest.raises(ValueError):
        list(sifts.iter_sifts(path))
    assert sifts.read_release(path) is None
