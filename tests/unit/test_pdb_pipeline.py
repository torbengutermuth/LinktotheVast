"""End-to-end: download a (mocked) PDB release, then load and query it."""

import json
import sqlite3

import httpx
import pytest

from linktothevast.ingestion.http import make_client
from linktothevast.ingestion.sources.pdb import download_pdb, load_pdb


def test_download_and_load_pdb_release(tmp_path, pdb_transport, no_sleep_policy):
    with make_client(transport=pdb_transport) as client:
        result = download_pdb(
            tmp_path, release="r1", batch_size=2, client=client, policy=no_sleep_policy
        )
    assert result.complete
    assert result.parts == {
        "ccd": "complete",
        "seqres": "complete",
        "ligands": "complete",
        "sifts": "complete",
    }
    release_dir = tmp_path / "pdb" / "r1"
    manifest = json.loads((release_dir / "manifest.json").read_text())
    assert manifest["complete"]
    assert len(manifest["items"]["ccd"]["sha256"]) == 64
    assert not list(release_dir.glob("**/*.part"))

    # Second run: nothing is downloaded again.
    calls_before = len(pdb_transport.calls)
    with make_client(transport=pdb_transport) as client:
        again = download_pdb(tmp_path, release="r1", client=client, policy=no_sleep_policy)
    assert again.complete and len(pdb_transport.calls) == calls_before

    location, counts = load_pdb(release_dir)
    assert counts["ccd_components"] == 4
    assert counts["seqres"] == 7
    assert counts["entries"] == 3
    assert counts["unwanted_ligands"] > 200
    assert counts["sifts_chain_uniprot"] == 10  # also 101M, which the release lacks

    con = sqlite3.connect(location)
    rows = con.execute(
        """SELECT l.resid_chain, c.target_auth_asym_id, s.length, k.inchikey, u.status
           FROM ligand_instances l
           JOIN ligand_chain_contacts c
             ON c.entry_id = l.entry_id AND c.ligand_asym_id = l.asym_id
           JOIN seqres s ON s.entry_id = l.entry_id AND s.auth_asym_id = c.target_auth_asym_id
           JOIN ccd_components k ON k.comp_id = l.comp_id
           LEFT JOIN unwanted_ligands u ON u.het_code = l.comp_id
           WHERE l.entry_id = '1IEP' AND l.comp_id = 'STI'
           ORDER BY l.resid_chain"""
    ).fetchall()
    assert rows == [
        ("201_A", "A", 293, "KTUFNOKKBVMGRW-UHFFFAOYSA-N", "review"),
        ("202_B", "B", 293, "KTUFNOKKBVMGRW-UHFFFAOYSA-N", "review"),
    ]
    # Keys are declared in SQLite too (foreign keys are not enforced there).
    pk = [r[1] for r in con.execute("PRAGMA table_info(ligand_instances)") if r[5]]
    assert pk == ["entry_id", "asym_id"]
    references = {r[2] for r in con.execute("PRAGMA foreign_key_list(ligand_neighbor_residues)")}
    assert references == {"ligand_chain_contacts"}
    counts_view = dict(
        con.execute("SELECT comp_id, n_instances FROM entry_ligand_counts WHERE entry_id = '4HHB'")
    )
    assert counts_view == {"HEM": 4, "PO4": 2}
    # SIFTS joins by author chain; 2RH1 A is the beta2-adrenergic receptor-T4 lysozyme fusion.
    fusion = con.execute(
        """SELECT u.accession, u.res_beg, u.res_end, u.pdb_beg FROM sifts_chain_uniprot u
           JOIN seqres s ON s.entry_id = u.entry_id AND s.auth_asym_id = u.auth_asym_id
           WHERE u.entry_id = '2RH1' ORDER BY u.res_beg"""
    ).fetchall()
    assert fusion == [
        ("P07550", 8, 237, None),
        ("P00720", 238, 398, "1002"),
        ("P07550", 399, 500, "264"),
    ]
    assert dict(con.execute("SELECT key, value FROM load_info"))["sifts_release"] == (
        "2026/12/06 - 23:05 | PDB: 49.26 | UniProt: 2026.04"
    )
    con.close()

    # Reloading replaces the database atomically.
    location2, counts2 = load_pdb(release_dir)
    assert location2 == location and counts2 == counts
    assert not (release_dir / "pdb.sqlite.building").exists()


def test_failed_part_leaves_release_incomplete(tmp_path, no_sleep_policy):
    transport = httpx.MockTransport(lambda request: httpx.Response(503))
    with make_client(transport=transport) as client, pytest.raises(Exception):
        download_pdb(tmp_path, release="r1", parts=["ccd"], client=client, policy=no_sleep_policy)
    manifest = json.loads((tmp_path / "pdb" / "r1" / "manifest.json").read_text())
    assert not manifest["complete"] and "ccd" not in manifest["items"]


def test_sifts_part_alone_completes_an_older_release(tmp_path, pdb_transport, no_sleep_policy):
    with make_client(transport=pdb_transport) as client:
        first = download_pdb(
            tmp_path,
            release="r1",
            parts=["ccd", "seqres", "ligands"],
            client=client,
            policy=no_sleep_policy,
        )
        assert not first.complete  # SIFTS (D21) belongs to a release now
        again = download_pdb(
            tmp_path, release="r1", parts=["sifts"], client=client, policy=no_sleep_policy
        )
    assert again.complete


def test_unknown_part_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        download_pdb(tmp_path, release="r1", parts=["coordinates"])


def test_load_into_explicit_database_url(tmp_path, pdb_transport, no_sleep_policy):
    with make_client(transport=pdb_transport) as client:
        download_pdb(tmp_path, release="r1", client=client, policy=no_sleep_policy)
    target = tmp_path / "elsewhere.db"
    url = f"sqlite:///{target}"
    for _ in range(2):  # loading twice replaces tables instead of duplicating rows
        location, counts = load_pdb(tmp_path / "pdb" / "r1", database_url=url)
    assert location == url
    con = sqlite3.connect(target)
    assert (
        con.execute("SELECT COUNT(*) FROM ligand_instances").fetchone()[0]
        == counts["ligand_instances"]
    )
    assert con.execute("SELECT COUNT(*) FROM entry_ligand_counts").fetchone()[0] > 0
    con.close()
    assert not (tmp_path / "pdb" / "r1" / "pdb.sqlite").exists()


def test_chains_missing_from_pdb_seqres_are_filled(tmp_path, pdb_transport, no_sleep_policy):
    import gzip

    from linktothevast.ingestion.sources.pdb import seqres as seqres_module

    url = seqres_module.SEQRES_URL
    lines = gzip.decompress(pdb_transport.files[url]).decode().splitlines(keepends=True)
    kept = []
    for header, sequence in zip(lines[::2], lines[1::2], strict=True):
        if not header.startswith(">2rh1_"):
            kept += [header, sequence]
    pdb_transport.files[url] = gzip.compress("".join(kept).encode())

    with make_client(transport=pdb_transport) as client:
        download_pdb(tmp_path, release="r1", client=client, policy=no_sleep_policy)
    location, counts = load_pdb(tmp_path / "pdb" / "r1")
    assert counts["seqres_filled_from_rcsb"] == 1 and counts["seqres"] == 7
    con = sqlite3.connect(location)
    rows = con.execute(
        "SELECT auth_asym_id, length, source, description FROM seqres WHERE entry_id = '2RH1'"
    ).fetchall()
    sources = dict(con.execute("SELECT source, COUNT(*) FROM seqres GROUP BY source"))
    tables = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    con.close()
    assert rows == [("A", 500, "rcsb_graphql", "beta-2-adrenergic receptor/T4-lysozyme chimera")]
    assert sources == {"pdb_seqres": 6, "rcsb_graphql": 1}
    assert "rcsb_chain_sequences" not in tables
