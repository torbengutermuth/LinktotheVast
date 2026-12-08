"""BindingDB parsing, normalization, and download (decision D18), offline.

``tests/fixtures/bindingdb/BindingDB_excerpt.tsv`` is the header and nine real
lines of release 202612 (BindingDB's curated data are CC BY 4.0; the ChEMBL
line is CC BY-SA 3.0), one per rule: a ChEMBL row, ``>`` values, ``|r|``
stereo, two chains, a lower-case sequence, an invalid sequence, a named
mutation, rate constants, and a line without any measurement.
"""

from __future__ import annotations

import hashlib
import io
import json
import zipfile
from decimal import Decimal

import pytest

from linktothevast.ingestion.http import ChecksumMismatchError
from linktothevast.ingestion.sources.bindingdb import tsv
from linktothevast.ingestion.sources.bindingdb.download import (
    DOWNLOAD_DIR,
    DOWNLOAD_PAGE,
    BindingdbFilesError,
    archive_path,
    download_bindingdb,
    latest_release,
    register_bindingdb,
)
from linktothevast.ingestion.sources.bindingdb.load import (
    chain_row,
    measurement_row,
    reactant_set_row,
)

KINDS = {k.type: k for k in tsv.MEASUREMENT_KINDS}


@pytest.fixture
def excerpt(fixtures_dir) -> list[str]:
    path = fixtures_dir / "bindingdb" / "BindingDB_excerpt.tsv"
    return path.read_text(encoding="utf-8").splitlines()


@pytest.fixture
def rows(excerpt) -> dict[int, tsv.ReactantSet]:
    return {r.reactant_set_id: r for r in tsv.parse_lines(excerpt) if r.reactant_set_id}


# --- Measurements ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("kind", "text", "expected"),
    [
        # relation, value, standard units, pChEMBL
        ("Ki", "0.24", ("=", "0.24", "nM", "9.62")),
        ("IC50", "6676.9", ("=", "6676.9", "nM", "5.18")),
        ("EC50", "70", ("=", "70", "nM", "7.15")),
        ("Kd", "100000", ("=", "100000", "nM", "4.00")),
        # ChEMBL gives pChEMBL only for "=".
        ("IC50", ">50000", (">", "50000", "nM", None)),
        ("Ki", "<0.021", ("<", "0.021", "nM", None)),
        ("Ki", "> 20000", (">", "20000", "nM", None)),
        # Rates: standardized, never a pChEMBL.
        ("koff", "1.94", ("=", "1.94", "s-1", None)),
        ("kon", "49900", ("=", "49900", "M-1.s-1", None)),
        ("kon", "1.2e5", ("=", "1.2E+5", "M-1.s-1", None)),
    ],
)
def test_parse_value(kind, text, expected):
    m = tsv.parse_value(KINDS[kind], text)
    relation, value, units, pchembl = expected
    assert m.parsed
    assert (m.relation, m.standard_relation) == (relation, relation)
    assert m.value == m.standard_value == Decimal(value)
    assert m.standard_type == kind
    assert m.standard_units == units
    assert m.pchembl_value == (Decimal(pchembl) if pchembl else None)


def test_parse_value_keeps_chembl_identifiers():
    m = tsv.parse_value(KINDS["Kd"], "10")
    assert (m.uo_units, m.bao_endpoint) == ("UO_0000065", "BAO_0000034")
    assert m.qudt_units == "http://www.openphacts.org/units/Nanomolar"
    rate = tsv.parse_value(KINDS["koff"], "0.5")
    assert (rate.uo_units, rate.qudt_units, rate.bao_endpoint) == (None, None, "BAO_0000479")


@pytest.mark.parametrize("text", ["NV,", "~5", "1-10", "abc", ">"])
def test_unparsed_values_are_kept_with_a_reason(text):
    m = tsv.parse_value(KINDS["Ki"], text)
    assert not m.parsed
    assert m.skip_reason == tsv.UNPARSED_VALUE
    assert (m.text, m.relation, m.value) == (text, None, None)


# --- Sequences, names, dates --------------------------------------------------------


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("MKTAYIAK", "MKTAYIAK"),
        ("mktayiak", "MKTAYIAK"),
        ("MKT AYI\tAK\n", "MKTAYIAK"),
        ("MKXUBZO", "MKXUBZO"),
        ("biotin-C6linker-GSK", None),
        ("MKT1AYIAK", None),
        ("", None),
    ],
)
def test_clean_sequence(text, expected):
    assert tsv.clean_sequence(text) == expected


def test_sequence_set_md5_ignores_order_and_repeats():
    a, b = tsv.sequence_md5("AAAA"), tsv.sequence_md5("CCCC")
    assert tsv.sequence_set_md5([a, b]) == tsv.sequence_set_md5([b, a, b])
    assert tsv.sequence_set_md5([a]) != tsv.sequence_set_md5([a, b])
    # As structure_targets: MD5 of the sorted, comma-joined MD5s.
    joined = ",".join(sorted([a, b])).encode()
    assert tsv.sequence_set_md5([a, b]) == hashlib.md5(joined).hexdigest()


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("Amine oxidase [flavin-containing] B [I199F]", "I199F"),
        ("Gag-Pol polyprotein [484-582,Q491K,I497V,V499I]", "Q491K,I497V,V499I"),
        ("Gag-Pol polyprotein [600-1027,Y780C]/[600-1155,Y780C]", "Y780C"),
        ("Tyrosine-protein kinase ABL1 [T315I,E255K]", "T315I,E255K"),
        ("Carbonic anhydrase 2", None),
        ("Dimer of Gag-Pol polyprotein [489-587]", None),
        # Not inside brackets: part of the name, not a mutation.
        ("Protein S100A4", None),
    ],
)
def test_named_mutations(name, expected):
    assert tsv.named_mutations(name) == expected


@pytest.mark.parametrize(
    ("text", "expected"),
    [("2/9/1994", "1994-02-09"), ("12/28/2011", "2011-12-28"), ("", None), ("13/1/2000", None)],
)
def test_parse_date(text, expected):
    assert tsv.parse_date(text) == expected


def test_parse_conditions():
    assert tsv.parse_temperature("30.00 C") == Decimal("30.00")
    assert tsv.parse_temperature("") is None
    assert tsv.parse_decimal("4.7000") == Decimal("4.7000")
    assert tsv.parse_decimal("n/a") is None


# --- Lines ---------------------------------------------------------------------------


def test_header_is_read_by_name(excerpt):
    header = tsv.Header.parse(excerpt[0])
    assert header.n_chain_blocks == 50
    assert header.columns[tsv.REACTANT_SET_ID] == 0
    assert header.columns[tsv.CHAIN_SEQUENCE.format(n=2)] == 52


def test_header_without_a_needed_column_fails(excerpt):
    broken = excerpt[0].replace("Curation/DataSource", "Source")
    with pytest.raises(tsv.HeaderError, match="Curation/DataSource"):
        tsv.Header.parse(broken)


def test_fixture_rows(rows):
    assert len(rows) == 9
    chembl = rows[50000015]
    assert chembl.from_chembl and chembl.skip_reason is None
    assert chembl.chains[0].accession == "P00469"

    greater = rows[435].measurements
    assert [(m.type, m.relation, m.value, m.pchembl_value) for m in greater] == [
        ("IC50", ">", Decimal(3000), None)
    ]
    assert rows[435].get(tsv.SMILES).endswith("|r|")

    two_chains = rows[59362]
    assert [c.accession for c in two_chains.chains] == ["P69035", "P06935"]
    assert two_chains.n_distinct_sequences == 2

    lower = rows[4962].chains[0]
    assert lower.raw_sequence.islower() and lower.sequence == lower.raw_sequence.upper()

    invalid = rows[871757]
    assert invalid.skip_reason == tsv.INVALID_SEQUENCE
    assert invalid.sequence_set_md5 is None
    assert invalid.chains[0].sequence is None

    assert tsv.named_mutations(rows[19212].get(tsv.TARGET_NAME)) == "I199F"
    assert [m.type for m in rows[63816].measurements] == ["Kd", "koff", "kon"]
    assert rows[453].skip_reason == tsv.NO_MEASUREMENT
    # Same target (name and sequence) as reactant set 435.
    assert rows[453].sequence_set_md5 == rows[435].sequence_set_md5


def test_line_numbers_count_the_header(excerpt):
    numbers = [r.line_number for r in tsv.parse_lines(excerpt)]
    assert numbers == list(range(2, 11))


def test_short_line_is_unparsed(excerpt):
    header = tsv.Header.parse(excerpt[0])
    assert tsv.parse_line("123\tC", header, 2).skip_reason == tsv.UNPARSED_LINE


def test_line_without_smiles(excerpt):
    header = tsv.Header.parse(excerpt[0])
    values = excerpt[3].split("\t")
    values[header.columns[tsv.SMILES]] = ""
    assert tsv.parse_line("\t".join(values), header, 4).skip_reason == tsv.NO_SMILES


def test_staging_rows(rows):
    row = reactant_set_row(rows[63816])
    assert row["reactant_set_id"] == 63816
    assert row["data_source"] == "Curated from the literature by BindingDB"
    assert row["n_sequences"] == 1 and row["sequence_set_md5"]
    assert row["named_mutations"] is None
    m = measurement_row(63816, rows[63816].measurements[1])
    assert (m["type"], m["standard_units"], m["skip_reason"]) == ("koff", "s-1", None)
    chain = chain_row(871757, rows[871757].chains[0])
    assert chain["sequence_md5"] is None
    assert chain["invalid_sequence"].startswith("biotin")


# --- Download ------------------------------------------------------------------------

RELEASE = "202612"
ZIP_NAME = f"BindingDB_All_{RELEASE}_tsv.zip"


def _archive(excerpt: list[str]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as z:
        z.writestr(tsv.DATA_FILE, "\n".join(excerpt) + "\n")
    return buffer.getvalue()


@pytest.fixture
def site(file_server, excerpt):
    body = _archive(excerpt)
    file_server.files = {
        DOWNLOAD_PAGE.lstrip("/"): (
            f'<a href="x?download_file=/rwd/bind/downloads/{ZIP_NAME}">All</a> '
            '<a href="BindingDB_All_202609_tsv.zip">old</a>'
        ).encode(),
        f"{DOWNLOAD_DIR.lstrip('/')}/{ZIP_NAME}": body,
        f"{DOWNLOAD_DIR.lstrip('/')}/BindingDB_All_{RELEASE}_tsv.md5": (
            f"{hashlib.md5(body).hexdigest()}  {ZIP_NAME}\n".encode()
        ),
    }
    return file_server


def test_download_finds_the_release_and_checks_the_md5(tmp_path, site, no_sleep_policy):
    result = download_bindingdb(tmp_path, base_url=site.base_url, policy=no_sleep_policy)
    assert result.release == RELEASE and not result.skipped
    assert result.archive == tmp_path / "bindingdb" / RELEASE / ZIP_NAME
    manifest = json.loads((result.directory / "manifest.json").read_text())
    assert manifest["complete"] is True
    item = manifest["items"]["all_tsv"]
    assert item["md5"] == hashlib.md5(result.archive.read_bytes()).hexdigest()
    assert item["sha256"] == hashlib.sha256(result.archive.read_bytes()).hexdigest()
    assert archive_path(result.directory) == result.archive
    assert latest_release(tmp_path) == RELEASE

    again = download_bindingdb(tmp_path, base_url=site.base_url, policy=no_sleep_policy)
    assert again.skipped
    assert sum(r["path"].endswith(".zip") for r in site.requests) == 1


def test_download_with_a_wrong_md5_keeps_nothing(tmp_path, site, no_sleep_policy):
    md5_path = f"{DOWNLOAD_DIR.lstrip('/')}/BindingDB_All_{RELEASE}_tsv.md5"
    site.files[md5_path] = b"0" * 32
    with pytest.raises(ChecksumMismatchError):
        download_bindingdb(tmp_path, RELEASE, base_url=site.base_url, policy=no_sleep_policy)
    directory = tmp_path / "bindingdb" / RELEASE
    assert not (directory / ZIP_NAME).exists()
    with pytest.raises(BindingdbFilesError, match="not completely downloaded"):
        archive_path(directory)


def test_register_a_hand_downloaded_archive(tmp_path, excerpt):
    source = tmp_path / "in" / ZIP_NAME
    source.parent.mkdir()
    source.write_bytes(_archive(excerpt))
    result = register_bindingdb(tmp_path / "data", source)
    assert result.release == RELEASE
    assert archive_path(result.directory).read_bytes() == source.read_bytes()
    with pytest.raises(BindingdbFilesError):
        register_bindingdb(tmp_path / "data", tmp_path / "in" / "other.zip")


def test_no_release_downloaded(tmp_path):
    with pytest.raises(BindingdbFilesError, match="download bindingdb"):
        latest_release(tmp_path)
    with pytest.raises(BindingdbFilesError, match="not downloaded"):
        archive_path(tmp_path / "bindingdb" / RELEASE)
