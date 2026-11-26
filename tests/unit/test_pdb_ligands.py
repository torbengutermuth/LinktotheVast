"""GraphQL ligand download: flattening, batching, splitting, resuming."""

import json

import httpx
import pytest

from bioactivity_linker.ingestion.base import Manifest
from bioactivity_linker.ingestion.http import make_client
from bioactivity_linker.ingestion.sources.pdb import ligands


@pytest.fixture
def graphql_entries(fixtures_dir):
    payload = json.loads((fixtures_dir / "pdb" / "graphql_entries.json").read_text())
    return {e["rcsb_id"]: e for e in payload["data"]["entries"]}


def test_entry_rows_imatinib_in_1iep(graphql_entries):
    rows = ligands.entry_rows(graphql_entries["1IEP"])
    assert rows["entries"][0]["experimental_method"] == "X-ray"
    sti = sorted((r for r in rows["ligand_instances"] if r["comp_id"] == "STI"),
                 key=lambda r: r["resid_chain"])
    assert [r["resid_chain"] for r in sti] == ["201_A", "202_B"]
    assert all(r["is_subject_of_investigation"] for r in sti)
    assert not any(r["is_covalent_to_polymer"] for r in sti)

    contacts = [c for c in rows["ligand_chain_contacts"]
                if c["ligand_asym_id"] == sti[0]["asym_id"]]
    assert [c["target_auth_asym_id"] for c in contacts] == ["A"]
    assert contacts[0]["n_residues"] == sti[0]["n_neighbor_residues"] > 10
    assert 0 < contacts[0]["min_distance"] < 4.5
    neighbors = [n for n in rows["ligand_neighbor_residues"]
                 if n["ligand_asym_id"] == sti[0]["asym_id"]]
    assert len(neighbors) == contacts[0]["n_residues"]
    assert min(n["distance"] for n in neighbors) == contacts[0]["min_distance"]


def test_entry_rows_flags_and_chain_mapping(graphql_entries):
    rows = ligands.entry_rows(graphql_entries["2RH1"])
    by_comp = {}
    for r in rows["ligand_instances"]:
        by_comp.setdefault(r["comp_id"], []).append(r)
    assert by_comp["PLM"][0]["is_covalent_to_polymer"]       # palmitoylation
    assert not by_comp["CAU"][0]["is_covalent_to_polymer"]   # carazolol
    assert by_comp["CAU"][0]["is_subject_of_investigation"]
    assert not by_comp["SO4"][0]["is_subject_of_investigation"]

    hb = ligands.entry_rows(graphql_entries["4HHB"])
    assert {c["asym_id"]: c["auth_asym_id"] for c in hb["polymer_chains"]} == {
        "A": "A", "B": "B", "C": "C", "D": "D"}
    assert {c["taxonomy_ids"] for c in hb["polymer_chains"]} == {"9606"}
    heme = [r for r in hb["ligand_instances"] if r["comp_id"] == "HEM"]
    assert len(heme) == 4 and not any(r["is_covalent_to_polymer"] for r in heme)


def _graphql_transport(entries, *, fail_if_more_than=None, calls=None):
    def handler(request: httpx.Request) -> httpx.Response:
        ids = json.loads(request.content)["variables"]["ids"]
        if calls is not None:
            calls.append(ids)
        if fail_if_more_than is not None and len(ids) > fail_if_more_than:
            return httpx.Response(502)
        return httpx.Response(200, json={"data": {"entries": [entries.get(i) for i in ids]}})
    return httpx.MockTransport(handler)


def test_fetch_batch_splits_failing_batches(graphql_entries, no_sleep_policy):
    calls = []
    transport = _graphql_transport(graphql_entries, fail_if_more_than=1, calls=calls)
    with make_client(transport=transport) as client:
        got, failed = ligands.fetch_batch(client, ["1IEP", "2RH1", "4HHB"],
                                          policy=no_sleep_policy)
    assert sorted(e["rcsb_id"] for e in got) == ["1IEP", "2RH1", "4HHB"]
    assert failed == []
    assert ["1IEP"] in calls and ["4HHB"] in calls


def test_fetch_batch_reports_entries_that_always_fail(no_sleep_policy):
    transport = httpx.MockTransport(lambda request: httpx.Response(500))
    with make_client(transport=transport) as client:
        got, failed = ligands.fetch_batch(client, ["AAAA", "BBBB"], policy=no_sleep_policy)
    assert got == [] and failed == ["AAAA", "BBBB"]


def test_graphql_errors_without_data_raise(no_sleep_policy):
    transport = httpx.MockTransport(
        lambda request: httpx.Response(200, json={"errors": [{"message": "boom"}]}))
    with make_client(transport=transport) as client, pytest.raises(ligands.GraphQLError):
        ligands.query_entries(client, ["1IEP"], policy=no_sleep_policy)


def test_download_ligands_resumes_and_records_missing(tmp_path, graphql_entries,
                                                      no_sleep_policy):
    (tmp_path / ligands.ENTRY_IDS_FILE).write_text(json.dumps(["1IEP", "2RH1", "4HHB", "9ZZZ"]))
    manifest = Manifest.load_or_create(tmp_path, source="pdb", release="t")
    calls = []
    transport = _graphql_transport(graphql_entries, calls=calls)
    with make_client(transport=transport) as client:
        summary = ligands.download_ligands(client, tmp_path, manifest, batch_size=2, workers=2,
                                           policy=no_sleep_policy)
        assert summary.complete and summary.n_batches == 2
        assert summary.missing_ids == ["9ZZZ"]
        assert manifest.is_done("ligands")
        assert len(list(ligands.iter_batch_files(tmp_path))) == 2

        # Delete one batch: a re-run fetches only that one.
        ligands.batch_path(tmp_path / ligands.LIGANDS_DIR, 1).unlink()
        calls.clear()
        ligands.download_ligands(client, tmp_path, manifest, batch_size=50, workers=2,
                                 policy=no_sleep_policy)
    assert calls == [["4HHB", "9ZZZ"]]  # original batch size kept
    batch = ligands.read_batch(ligands.batch_path(tmp_path / ligands.LIGANDS_DIR, 1))
    assert batch["missing"] == ["9ZZZ"] and len(batch["entries"]) == 1


def test_download_ligands_failed_batch_is_not_written(tmp_path, no_sleep_policy):
    (tmp_path / ligands.ENTRY_IDS_FILE).write_text(json.dumps(["AAAA", "BBBB"]))
    manifest = Manifest.load_or_create(tmp_path, source="pdb", release="t")
    transport = httpx.MockTransport(lambda request: httpx.Response(503))
    with make_client(transport=transport) as client:
        summary = ligands.download_ligands(client, tmp_path, manifest, batch_size=2,
                                           policy=no_sleep_policy)
    assert not summary.complete and summary.failed_ids == ["AAAA", "BBBB"]
    assert manifest.items["ligands"]["status"] == "incomplete"
    assert not list(ligands.iter_batch_files(tmp_path))


def test_download_ligands_limit_is_partial(tmp_path, graphql_entries, no_sleep_policy):
    transport = httpx.MockTransport(lambda request: (
        httpx.Response(200, json=["4HHB", "1IEP", "2RH1"]) if request.method == "GET"
        else _graphql_transport(graphql_entries).handler(request)))
    manifest = Manifest.load_or_create(tmp_path, source="pdb", release="t")
    with make_client(transport=transport) as client:
        summary = ligands.download_ligands(client, tmp_path, manifest, limit=2,
                                           policy=no_sleep_policy)
    assert json.loads((tmp_path / ligands.ENTRY_IDS_FILE).read_text()) == ["1IEP", "2RH1",
                                                                           "4HHB"]
    assert summary.n_entries == 2 and not summary.complete
    assert manifest.items["ligands"]["status"] == "partial"


def test_entry_rows_chain_sequences_match_pdb_seqres(graphql_entries, fixtures_dir):
    from bioactivity_linker.ingestion.sources.pdb import seqres

    expected = {(r["entry_id"], r["auth_asym_id"]): r for r in seqres.iter_seqres(
        fixtures_dir / "pdb" / "pdb_seqres_sample.txt")}
    for entry_id in ("1IEP", "2RH1", "4HHB"):
        for row in ligands.entry_rows(graphql_entries[entry_id])["rcsb_chain_sequences"]:
            ref = expected[(row["entry_id"], row["auth_asym_id"])]
            assert row["sequence"] == ref["sequence"]
            assert row["mol_type"] == ref["mol_type"] == "protein"


def test_entry_rows_maps_glycan_chains(graphql_entries):
    import copy

    entry = copy.deepcopy(graphql_entries["2RH1"])
    glycan_asym = entry["branched_entities"][0]["branched_entity_instances"][0][
        "rcsb_branched_entity_instance_container_identifiers"]["asym_id"]
    ligand = entry["nonpolymer_entities"][0]["nonpolymer_entity_instances"][0]
    ligand["rcsb_target_neighbors"].append({
        "target_asym_id": glycan_asym, "target_entity_id": "2", "target_auth_seq_id": 1,
        "target_seq_id": None, "target_comp_id": "NAG", "target_is_bound": None,
        "atom_id": "C1", "target_atom_id": "O4", "distance": 3.1,
    })
    contacts = ligands.entry_rows(entry)["ligand_chain_contacts"]
    glycan = [c for c in contacts if c["target_asym_id"] == glycan_asym]
    assert len(glycan) == 1
    assert glycan[0]["target_kind"] == "branched" and glycan[0]["target_auth_asym_id"]
    assert {c["target_kind"] for c in contacts} == {"polymer", "branched"}


def test_batches_from_an_older_query_are_refetched(tmp_path, graphql_entries, no_sleep_policy):
    (tmp_path / ligands.ENTRY_IDS_FILE).write_text(json.dumps(["1IEP"]))
    manifest = Manifest.load_or_create(tmp_path, source="pdb", release="t")
    stale = ligands.batch_path(tmp_path / ligands.LIGANDS_DIR, 0)
    stale.parent.mkdir()
    stale.write_bytes(b"old")
    manifest.record("ligands", status="complete", batch_size=100, query_sha256="old")
    assert not ligands.is_current(manifest)
    with make_client(transport=_graphql_transport(graphql_entries)) as client:
        ligands.download_ligands(client, tmp_path, manifest, policy=no_sleep_policy)
    assert ligands.read_batch(stale)["ids"] == ["1IEP"]
    assert ligands.is_current(manifest)
