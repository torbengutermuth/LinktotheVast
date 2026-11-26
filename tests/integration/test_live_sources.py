"""Live checks against the real services. Run with ``uv run pytest -m network``.

They catch upstream changes (moved files, renamed GraphQL fields) that the
offline unit tests cannot.
"""

import pytest

from bioactivity_linker.ingestion.http import make_client, request_with_retry
from bioactivity_linker.ingestion.sources import chembl
from bioactivity_linker.ingestion.sources.pdb import ccd, ligands, seqres

pytestmark = pytest.mark.network


@pytest.fixture(scope="module")
def client():
    with make_client() as c:
        yield c


@pytest.mark.parametrize("url", [ccd.CCD_URL, seqres.SEQRES_URL])
def test_bulk_files_are_available(client, url):
    response = request_with_retry(client, "HEAD", url)
    assert int(response.headers["Content-Length"]) > 10_000_000
    assert response.headers.get("Accept-Ranges") == "bytes"


def test_entry_id_snapshot(client):
    ids = ligands.fetch_entry_ids(client)
    assert len(ids) > 200_000 and "1IEP" in ids


def test_graphql_query_still_matches_schema(client):
    entries = ligands.query_entries(client, ["1IEP"])
    rows = ligands.entry_rows(entries[0])
    sti = [r for r in rows["ligand_instances"] if r["comp_id"] == "STI"]
    assert sorted(r["resid_chain"] for r in sti) == ["201_A", "202_B"]
    assert rows["ligand_chain_contacts"] and rows["ligand_neighbor_residues"]


def test_chembl_checksums_cover_sqlite_archive(client):
    version = chembl.latest_version(client)
    assert int(version.split(".")[0]) >= 37
    checksums = chembl.fetch_checksums(client, version)
    assert f"chembl_{chembl.format_version(version)}_sqlite.tar.gz" in checksums
