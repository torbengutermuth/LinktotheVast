"""PDBbind index parsing, normalization, and registration (decision D17), offline.

Every PDBbind line and value here and in ``tests/fixtures/pdbbind*/`` is made up
(written by hand in the real formats). PDBbind may not be redistributed, so never
copy real index lines into the tests.
"""

from __future__ import annotations

import io
import json
import tarfile
from decimal import Decimal

import pytest

from linktothevast.ingestion.sources.pdbbind import index
from linktothevast.ingestion.sources.pdbbind.download import (
    PdbbindFilesError,
    index_files,
    register_pdbbind,
)
from linktothevast.ingestion.sources.pdbbind.entries import target_type
from linktothevast.ingestion.sources.pdbbind.load import affinity_row


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        # type, relation, value, units, standard value (nM), pChEMBL
        ("Kd=10nM", ("Kd", "=", "10", "nM", "10", "8.00")),
        ("Kd=8.2uM", ("Kd", "=", "8.2", "uM", "8200.0", "5.09")),
        ("Ki=250mM", ("Ki", "=", "250", "mM", "250000000", "0.60")),
        ("Ki=1.2fM", ("Ki", "=", "1.2", "fM", "0.0000012", "14.92")),
        ("IC50=30pM", ("IC50", "=", "30", "pM", "0.030", "10.52")),
        # ChEMBL gives pChEMBL only for "=".
        ("Ki<=0.2nM", ("Ki", "<=", "0.2", "nM", "0.2", None)),
        ("IC50~5uM", ("IC50", "~", "5", "uM", "5000", None)),
        ("Kd>1mM", ("Kd", ">", "1", "mM", "1000000", None)),
        ("Kd<10M", ("Kd", "<", "10", "M", "10000000000", None)),
    ],
)
def test_parse_affinity(text, expected):
    m = index.parse_affinity(text)
    assert m is not None
    got = (m.type, m.relation, str(m.value), m.units, str(m.standard_value))
    assert got == expected[:5]
    assert m.pchembl_value == (Decimal(expected[5]) if expected[5] else None)
    assert (m.standard_type, m.standard_relation) == (m.type, m.relation)


def test_parse_affinity_uses_chembls_identifiers():
    # As in ChEMBL 37's activities for standard_units 'nM'.
    m = index.parse_affinity("Ki=0.13nM")
    assert m is not None and m.pchembl_value == Decimal("9.89")  # ChEMBL: 0.13 nM -> 9.89
    assert m.bao_endpoint == "BAO_0000192"
    assert index.BAO_ENDPOINTS == {"Kd": "BAO_0000034", "Ki": "BAO_0000192", "IC50": "BAO_0000190"}
    assert (index.UO_NM, index.QUDT_NM) == (
        "UO_0000065",
        "http://www.openphacts.org/units/Nanomolar",
    )


@pytest.mark.parametrize("text", ["Kd=1.0xM", "EC50=1uM", "Kd=uM", "Kd 10nM", "Ka=1e5M-1", ""])
def test_unknown_affinities_are_not_guessed(text):
    assert index.parse_affinity(text) is None


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("STI", ("STI", None)),
        ("sti", ("STI", None)),
        ("0QE", ("0QE", None)),
        ("A1AAA", ("A1AAA", None)),
        ("5-mer", (None, index.PEPTIDE)),
        ("12-MER", (None, index.PEPTIDE)),
        ("ABC&DEF", (None, index.SEVERAL_CODES)),
        # v2020.R1: padded short codes, codes joined by - or /, codes with a qualifier.
        ("_Y3", ("Y3", None)),
        ("__U", ("U", None)),
        ("SIA-GAL", (None, index.SEVERAL_CODES)),
        ("GLA/GLB", (None, index.SEVERAL_CODES)),
        ("FMN ox", (None, index.QUALIFIED_CODE)),
        ("NAG-GAL ox", (None, index.UNPARSED_LIGAND)),
        ("1:2 mixture", (None, index.UNPARSED_LIGAND)),
        ("", (None, index.UNPARSED_LIGAND)),
    ],
)
def test_parse_ligand(name, expected):
    assert index.parse_ligand(name) == expected


def test_parse_data_line():
    record = index.parse_data_line(
        "1abe  1.90  2003   0.60  Ki=250mM      // 1abe.pdf (NLG) incomplete ligand structure\n",
        7,
    )
    assert (record.line_number, record.pdb_id, record.resolution, record.release_year) == (
        7,
        "1ABE",
        "1.90",
        2003,
    )
    assert (record.reference, record.ligand_name, record.comp_id) == ("1abe.pdf", "NLG", "NLG")
    assert record.note == "incomplete ligand structure"
    assert record.neg_log_affinity == Decimal("0.60") and not record.neg_log_mismatch
    assert record.skip_reason is None and record.measurement is not None

    nmr = index.parse_data_line("1abc  NMR   1999   5.30  IC50~5uM      // 1abc.pdf (5-mer) ", 1)
    assert (nmr.resolution, nmr.skip_reason, nmr.note) == ("NMR", index.PEPTIDE, None)

    for line in ("garbage", "1abc  2.0  1999  5.30  Kd=1uM", "1abc 2.0 1999 5.3 Kd=1uM // x.pdf"):
        assert index.parse_data_line(line, 1).skip_reason == index.UNPARSED_LINE

    wrong = index.parse_data_line("1xyz  2.00  2000   5.00  Kd=1nM  // 1xyz.pdf (ABC)", 1)
    assert wrong.neg_log_mismatch  # 1 nM is 9.00, not 5.00


def test_parse_the_fixture_files(fixtures_dir):
    folder = fixtures_dir / "pdbbind" / "index"
    lines = (folder / "INDEX_general_PL_data.2020").read_text().splitlines()
    records = index.parse_data_file(lines)
    assert [r.pdb_id for r in records][:3] == ["1IEP", "2RH1", "4HHB"]
    assert {r.pdb_id: r.skip_reason for r in records[3:7]} == {
        "1ABC": index.PEPTIDE,
        "1ABD": index.SEVERAL_CODES,
        "1ABE": None,
        "1ABF": index.UNPARSED_AFFINITY,
    }
    assert records[-1].pdb_id == "1IEP" and records[-1].skip_reason == index.DUPLICATE_PDB_ID
    counts = index.ParseCounts.of(records)
    assert counts.lines == 11 and counts.neg_log_mismatches == 0
    assert counts.by_reason == {
        index.PEPTIDE: 1,
        index.SEVERAL_CODES: 1,
        index.UNPARSED_AFFINITY: 1,
        index.DUPLICATE_PDB_ID: 1,
    }

    names = index.parse_name_file((folder / "INDEX_general_PL_name.2020").read_text().splitlines())
    assert names["1IEP"].uniprot_id == "P00519"
    assert names["4HHB"] == index.ProteinName("4HHB", 1984, None, "HEMOGLOBIN")
    assert names["1ABC"].protein_name is None
    refined = (folder / "INDEX_refined_data.2020").read_text().splitlines()
    assert index.refined_ids(refined) == {"1IEP"}


def test_affinity_row_fills_chembls_fields():
    record = index.parse_data_line("1iep  2.10  2002   8.00  Kd=10nM       // 1iep.pdf (STI) ", 3)
    row = affinity_row(record, {"1IEP"})
    assert row["standard_units"] == "nM" and row["standard_flag"] == 1
    assert row["uo_units"] == "UO_0000065" and row["bao_endpoint"] == "BAO_0000034"
    assert row["pchembl_value"] == Decimal("8.00") and row["in_refined_set"] is True
    skipped = affinity_row(
        index.parse_data_line("1abf 2.2 2004 6.0 Kd=1.0xM // a.pdf (NLG)", 1), set()
    )
    assert skipped["standard_units"] is None and skipped["skip_reason"] == index.UNPARSED_AFFINITY


def test_target_type():
    assert target_type(1) == "SINGLE PROTEIN"
    assert target_type(2) == "PROTEIN COMPLEX"


# --- Registration ----------------------------------------------------------------


def _archive(path, files: dict[str, bytes]) -> None:
    with tarfile.open(path, "w:gz") as tar:
        for name, content in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(content)
            tar.addfile(info, io.BytesIO(content))


def test_register_from_archive(tmp_path, fixtures_dir):
    folder = fixtures_dir / "pdbbind" / "index"
    archive = tmp_path / "PDBbind_v2020_plain_text_index.tar.gz"
    _archive(
        archive,
        {
            **{f"index/{p.name}": p.read_bytes() for p in folder.iterdir()},
            # Never written: not an index file, and its path points outside.
            "../evil.txt": b"x",
            "index/readme.txt": b"y",
        },
    )
    data_dir = tmp_path / "data"
    result = register_pdbbind(data_dir, archive)
    assert result.complete and not result.missing_optional
    release_dir = data_dir / "pdbbind" / "2020"
    assert sorted(p.name for p in (release_dir / "index").iterdir()) == sorted(
        p.name for p in folder.iterdir()
    )
    assert not (tmp_path / "evil.txt").exists()
    manifest = json.loads((release_dir / "manifest.json").read_text())
    assert manifest["complete"] and manifest["source"] == "pdbbind"
    item = manifest["items"][index.DATA_FILE]
    assert item["status"] == "complete" and len(item["sha256"]) == 64
    assert item["source"]["from"] == archive.name
    assert set(index_files(release_dir)) == {index.DATA_FILE, index.NAME_FILE, index.REFINED_FILE}
    assert index.R1_DATA_FILE not in result.files  # INDEX_general_PL_data is not INDEX_general_PL

    again = register_pdbbind(data_dir, archive)  # idempotent
    assert again.files == result.files


def test_register_from_folder_without_optional_file(tmp_path, fixtures_dir):
    source = tmp_path / "unpacked"
    source.mkdir()
    for prefix in (index.DATA_FILE, index.NAME_FILE):
        name = f"{prefix}.2020"
        (source / name).write_bytes((fixtures_dir / "pdbbind" / "index" / name).read_bytes())
    result = register_pdbbind(tmp_path / "data", source, release="2020")
    assert result.missing_optional == [index.REFINED_FILE]


def test_register_rejects_incomplete_sources(tmp_path):
    archive = tmp_path / "structures.tar.gz"
    _archive(archive, {"1abc/1abc_protein.pdb": b"ATOM"})
    with pytest.raises(PdbbindFilesError, match="INDEX_general_PL_data"):
        register_pdbbind(tmp_path / "data", archive)
    with pytest.raises(PdbbindFilesError, match="does not exist"):
        register_pdbbind(tmp_path / "data", tmp_path / "missing.tar.gz")
    with pytest.raises(PdbbindFilesError, match="not registered"):
        index_files(tmp_path / "data" / "pdbbind" / "2019")


# --- v2020.R1 ---------------------------------------------------------------------


def test_parse_r1_lines(fixtures_dir):
    """v2020.R1 has no -logK column; the rest of the line is the same."""
    lines = (fixtures_dir / "pdbbind_r1" / "index" / "INDEX_general_PL.2020R1.lst").read_text()
    records = index.parse_data_file(lines.splitlines())
    by_id = {r.pdb_id: r for r in records}
    first = by_id["1IEP"]
    assert (first.resolution, first.release_year, first.neg_log_affinity) == ("2.10", 2002, None)
    assert first.measurement is not None and first.measurement.pchembl_value == Decimal("7.30")
    assert not first.neg_log_mismatch  # nothing to compare with
    assert by_id["2RH1"].note == "ligand is compound 1"
    assert by_id["1ABC"].resolution == "NMR"
    assert {i: r.comp_id or r.skip_reason for i, r in by_id.items()} == {
        "1IEP": "STI",
        "2RH1": "CAU",
        "1ABC": index.PEPTIDE,
        "1ABD": index.SEVERAL_CODES,
        "1ABE": index.QUALIFIED_CODE,
        "1ABF": "Y3",
        "1ABG": "U",
    }


def test_register_r1_package(tmp_path, fixtures_dir):
    """The R1 index package has only the combined file: no names, no refined set."""
    source = fixtures_dir / "pdbbind_r1" / "index"
    archive = tmp_path / "index.tar.gz"
    _archive(
        archive,
        {
            "index/INDEX_general_PL.2020R1.lst": (
                source / "INDEX_general_PL.2020R1.lst"
            ).read_bytes(),
            "index/INDEX_general_PP.2020R1.lst": b"protein-protein, not read",
            "index/README": b"",
        },
    )
    result = register_pdbbind(tmp_path / "data", archive)
    assert result.files == {index.R1_DATA_FILE: "INDEX_general_PL.2020R1.lst"}
    assert result.missing_optional == [index.NAME_FILE, index.REFINED_FILE]
    assert index.file_version("INDEX_general_PL.2020R1.lst") == "2020R1"
    assert index.file_version("INDEX_general_PL_data.2020") == "2020"
