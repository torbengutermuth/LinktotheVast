"""Format checks for the bundled unwanted-ligand list."""

import csv
from importlib.resources import files

EXPECTED_COLUMNS = ["het_code", "categories", "ccd_name", "ccd_type", "status", "note", "source"]
STATUSES = {"exclude", "review", "not_in_ccd"}


def _rows() -> list[dict[str, str]]:
    path = files("bioactivity_linker").joinpath("resources/unwanted_ligands.csv")
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        assert reader.fieldnames == EXPECTED_COLUMNS
        return list(reader)


def test_codes_are_unique_and_statuses_valid() -> None:
    rows = _rows()
    codes = [row["het_code"] for row in rows]
    assert len(codes) == len(set(codes))
    assert {row["status"] for row in rows} <= STATUSES


def test_non_excluded_rows_explain_why() -> None:
    for row in _rows():
        if row["status"] != "exclude":
            assert row["note"], row["het_code"]


def test_known_drug_codes_are_not_excluded() -> None:
    status = {row["het_code"]: row["status"] for row in _rows()}
    assert status["STI"] == "review"  # imatinib
    assert status["ZN"] == "exclude"
