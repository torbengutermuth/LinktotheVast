"""UniProt sequences (D21): accession check, parsing, resolution, resumable download."""

from __future__ import annotations

import json

import httpx
import pytest

from linktothevast.ingestion.base import Manifest
from linktothevast.ingestion.http import DownloadError, make_client
from linktothevast.ingestion.sources.uniprot import download as up
from linktothevast.ingestion.sources.uniprot.load import rows_of, sequence_row

HEADER = (
    "Entry\tEntry Name\tReviewed\tProtein names\tGene Names (primary)\tOrganism (ID)\t"
    "Sequence version\tSequence"
)
ENTRIES = {
    "P00519": "P00519\tABL1_HUMAN\treviewed\tTyrosine-protein kinase ABL1\tABL1\t9606\t4\tMLEICLK",
    "P00519-2": "P00519-2\tABL1_HUMAN\treviewed\tTyrosine-protein kinase ABL1\tABL1\t9606\t4"
    "\tMGQQPGK",
    "Q72547": "Q72547\tQ72547_HV1\tunreviewed\tReverse transcriptase\t\t11676\t1\tPISPIET",
}


def uniprot_api(release: str = "2026_04", calls: list[str] | None = None):
    """A fake rest.uniprot.org: three current entries, Q13869 merged into P00519,
    A0A008APQ8 deleted (UniParc UPI0000054276), Q99999 demerged, P99999 unknown."""

    def handler(request: httpx.Request) -> httpx.Response:
        if calls is not None:
            calls.append(str(request.url))
        headers = {up.RELEASE_HEADER: release}
        path, params = request.url.path, request.url.params
        if path == "/uniprotkb/accessions":
            wanted = params["accessions"].split(",")
            lines = [ENTRIES[a] for a in wanted if a in ENTRIES]
            if params["fields"] == "accession":
                lines = [a for a in wanted if a in ENTRIES]
            return httpx.Response(200, text="\n".join([HEADER, *lines]) + "\n", headers=headers)
        if path == "/uniparc/upis":
            body = "Entry\tSequence\nUPI0000054276\tMKHQFSR\n"
            return httpx.Response(200, text=body, headers=headers)
        if path == "/uniprotkb/Q13869.json":
            return httpx.Response(
                303, headers={**headers, "Location": "/uniprotkb/P00519?from=Q13869"}
            )
        if path == "/uniprotkb/A0A008APQ8.json":
            body = {
                "entryType": "Inactive",
                "primaryAccession": "A0A008APQ8",
                "inactiveReason": {
                    "inactiveReasonType": "DELETED",
                    "deletedReason": "Not part of a reference proteome",
                },
                "extraAttributes": {"uniParcId": "UPI0000054276"},
            }
            return httpx.Response(200, json=body, headers=headers)
        if path == "/uniprotkb/Q99999.json":
            body = {
                "entryType": "Inactive",
                "primaryAccession": "Q99999",
                "inactiveReason": {
                    "inactiveReasonType": "DEMERGED",
                    "mergeDemergeTo": ["P11111", "P22222"],
                },
            }
            return httpx.Response(200, json=body, headers=headers)
        return httpx.Response(404, headers=headers)

    return httpx.MockTransport(handler)


ALL = ["P00519", "P00519-2", "Q72547", "Q13869", "A0A008APQ8", "Q99999", "P99999", "bogus"]


def test_accession_shape():
    for good in ("P00519", "P00519-2", "A0A0H2ZQX9", "Q9EXV5", "O96693"):
        assert up.is_accession(good), good
    for bad in ("bogus", "P0051", "p00519", "P00519 P00520", "ABC123"):
        assert not up.is_accession(bad), bad


def test_redirect_and_lookup_classification():
    assert up.redirect_target("/uniprotkb/P00519?from=Q13869") == "P00519"
    assert up.redirect_target("/uniprotkb/P00519.json?from=Q13869") == "P00519"
    assert up.parse_lookup(303, "/uniprotkb/P00519?from=Q13869", None) == up.Lookup(
        "secondary", target="P00519"
    )
    merged = {"entryType": "Inactive", "inactiveReason": {
        "inactiveReasonType": "MERGED", "mergeDemergeTo": ["P12345"]}}  # fmt: skip
    assert up.parse_lookup(200, None, merged) == up.Lookup("secondary", target="P12345")
    assert up.parse_lookup(404, None, None).resolved == "not_found"


def test_download_resolves_every_accession_once(tmp_path, no_sleep_policy):
    client = make_client(transport=uniprot_api())
    result = up.download_uniprot(tmp_path, ALL, batch_size=5, client=client, policy=no_sleep_policy)
    assert result.release == "2026_04" and result.batches == 2
    assert result.by_resolved == {
        "current": 3, "secondary": 1, "deleted": 1, "demerged": 1, "not_found": 1, "invalid": 1,
    }  # fmt: skip
    rows = {r["requested_accession"]: r for r in rows_of(up.batch_files(result.directory))}
    assert set(rows) == set(ALL)
    # A secondary accession keeps its own name and points to the entry it was merged into.
    assert rows["Q13869"]["accession"] == "P00519" and rows["Q13869"]["sequence"] == "MLEICLK"
    assert rows["P00519"]["reviewed"] is True and rows["Q72547"]["reviewed"] is False
    assert rows["P00519"]["sequence_version"] == 4 and rows["P00519"]["gene"] == "ABL1"
    assert rows["P00519-2"]["sequence"] == "MGQQPGK"
    deleted = rows["A0A008APQ8"]
    assert deleted["sequence"] == "MKHQFSR" and deleted["uniparc_id"] == "UPI0000054276"
    assert deleted["sequence_version"] is None
    assert rows["Q99999"]["note"] == "P11111 P22222" and rows["Q99999"]["sequence"] is None
    assert rows["bogus"]["resolved"] == "invalid"
    assert rows["P00519"]["sequence_md5"] == sequence_row({"sequence": "mleiclk"})["sequence_md5"]
    assert up.latest_release(tmp_path) == "2026_04"


def test_download_only_fetches_new_accessions(tmp_path, no_sleep_policy):
    up.download_uniprot(
        tmp_path, ALL[:3], client=make_client(transport=uniprot_api()), policy=no_sleep_policy
    )
    calls: list[str] = []
    result = up.download_uniprot(
        tmp_path,
        ALL,
        client=make_client(transport=uniprot_api(calls=calls)),
        policy=no_sleep_policy,
    )
    assert result.fetched == len(ALL) - 3
    batch_calls = [c for c in calls if "accessions=" in c and "fields=accession%2C" in c]
    assert not any("P00519-2" in c or "Q72547" in c for c in batch_calls)
    manifest = json.loads((result.directory / "manifest.json").read_text())
    assert manifest["complete"] and manifest["accessions"] == len(ALL)
    assert len(rows_of(up.batch_files(result.directory))) == len(ALL)


def test_a_release_change_stops_the_download(tmp_path, no_sleep_policy):
    releases = iter(["2026_04"] + ["2026_05"] * 20)

    def handler(request: httpx.Request) -> httpx.Response:
        response = uniprot_api().handle_request(request)
        response.headers[up.RELEASE_HEADER] = next(releases)
        return response

    with pytest.raises(DownloadError, match="2026_05"):
        up.download_uniprot(
            tmp_path,
            ALL,
            client=make_client(transport=httpx.MockTransport(handler)),
            policy=no_sleep_policy,
        )
    manifest = Manifest.load_or_create(
        tmp_path / "uniprot" / "2026_04", source="uniprot", release="2026_04"
    )
    assert not manifest.complete
    with pytest.raises(up.UniprotFilesError):
        up.batch_files(tmp_path / "uniprot" / "2026_04")
