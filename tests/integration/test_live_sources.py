"""Live checks against the real services. Run with ``uv run pytest -m network``.

They catch upstream changes (moved files, renamed GraphQL fields) that the
offline unit tests cannot.
"""

import pytest

from linktothevast.ingestion.http import make_client, request_with_retry
from linktothevast.ingestion.sources import chembl
from linktothevast.ingestion.sources.pdb import ccd, ligands, seqres, sifts

pytestmark = pytest.mark.network


@pytest.fixture(scope="module")
def client():
    with make_client() as c:
        yield c


@pytest.mark.parametrize(
    ("url", "min_size"),
    [(ccd.CCD_URL, 10_000_000), (seqres.SEQRES_URL, 10_000_000), (sifts.SIFTS_URL, 3_000_000)],
)
def test_bulk_files_are_available(client, url, min_size):
    response = request_with_retry(client, "HEAD", url)
    assert int(response.headers["Content-Length"]) > min_size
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


def test_uniprot_resolves_current_secondary_and_isoform_accessions(client):
    """D21: the batch endpoint, its TSV column labels, the release header, and the
    redirect of a secondary accession (Q13869 was merged into ABL1, P00519)."""
    from linktothevast.ingestion.sources.uniprot.download import _Api, resolve_batch

    api = _Api(client, None)
    release = api.probe()
    assert len(release) == 7 and release[4] == "_"  # e.g. 2026_04
    rows = {
        r["requested_accession"]: r for r in resolve_batch(api, ["P00519", "P00519-2", "Q13869"])
    }
    assert rows["P00519"]["resolved"] == "current"
    assert rows["P00519"]["entry_name"] == "ABL1_HUMAN" and rows["P00519"]["reviewed"] is True
    assert rows["P00519"]["gene"] == "ABL1" and rows["P00519"]["organism_id"] == "9606"
    assert rows["P00519"]["sequence"].startswith("MLEICLKLVG")
    assert rows["P00519-2"]["sequence"] != rows["P00519"]["sequence"]
    assert rows["Q13869"]["resolved"] == "secondary" and rows["Q13869"]["accession"] == "P00519"
