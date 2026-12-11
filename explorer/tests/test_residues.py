"""Offline checks for the residue classes and the 3D view's page (PDB entry page)."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import molstar  # noqa: E402
from residues import (  # noqa: E402
    IDENTICAL,
    MISSING,
    NOT_COMPARED,
    SUBSTITUTED,
    UNALIGNED,
    classify_site,
    compare_chain,
    ranges,
)


def test_btop_classes_every_position():
    # Structure MKTAYIAKQR, aligned from position 2 with the target from position 1:
    # KTA identical, Y->F, I aligned to a gap in the target, an inserted target residue W,
    # then AKQ identical; M (1) and R (10) are outside the alignment.
    chain = compare_chain("MKTAYIAKQR", "3YFI--W3", 2, 1)
    classes = [r.cls for r in chain.residues]
    assert classes == [
        UNALIGNED, IDENTICAL, IDENTICAL, IDENTICAL, SUBSTITUTED, MISSING,
        IDENTICAL, IDENTICAL, IDENTICAL, UNALIGNED,
    ]  # fmt: skip
    y = chain.by_position()[5]
    assert (y.structure_residue, y.activity_residue, y.activity_position) == ("Y", "F", 4)
    assert chain.by_position()[7].activity_position == 6  # after the inserted W
    assert chain.n_insertions == 1
    assert chain.counts() == {SUBSTITUTED: 1, MISSING: 1, UNALIGNED: 2, IDENTICAL: 6}


def test_ranges_merge_neighbours_of_one_class():
    chain = compare_chain("MKTAYIAKQR", "3YFI--W3", 2, 1)
    assert ranges(chain.residues, (IDENTICAL, SUBSTITUTED)) == [
        (IDENTICAL, 2, 4),
        (SUBSTITUTED, 5, 5),
        (IDENTICAL, 7, 9),
    ]


def test_rejects_a_column_with_two_gaps():
    with pytest.raises(ValueError):
        compare_chain("MK", "--", 1, 1)


def test_site_residues_take_their_chain_class():
    chain = compare_chain("MKTAYIAKQR", "3YFI--W3", 2, 1)
    site = classify_site(
        [
            ("A", "A", 5, 315, "TYR", 3.1),  # substituted
            ("A", "A", 3, 313, "THR", 4.0),  # identical
            ("B", "B", 7, 7, "ALA", 4.5),  # chain B has no linked sequence
            ("A", "A", 1, 311, "MET", 4.9),  # outside the alignment
        ],
        {"A": chain},
    )
    assert [(r.label, r.cls) for r in site] == [
        ("A:TYR315 → F4", SUBSTITUTED),
        ("A:MET311", UNALIGNED),
        ("B:ALA7", NOT_COMPARED),
        ("A:THR313", IDENTICAL),
    ]


def test_viewer_page_selects_by_label_ids_and_escapes_its_data():
    chain = compare_chain("MKTAYIAKQR", "3YFI--W3", 2, 1)
    site = classify_site([("A", "A", 5, 315, "TYR", 3.1)], {"A": chain})
    view = molstar.spec("1IEP", "</script>", {"A": chain}, site)
    assert view["pdb"] == "1iep"
    assert {"label_asym_id": "A", "beg_label_seq_id": 5, "end_label_seq_id": 5,
            "color": molstar._rgb(molstar.COLORS[SUBSTITUTED])} in view["select"]  # fmt: skip
    pocket = [s for s in view["select"] if s.get("sideChain") and "label_seq_id" in s]
    red = molstar._rgb(molstar.COLORS[SUBSTITUTED])
    assert pocket == [
        {"label_asym_id": "A", "label_seq_id": 5, "color": red, "sideChain": True,
         "representationColor": red}
    ]  # fmt: skip
    # Every item has a colour (pdbe-molstar would paint it orange); the ligand copy gold first,
    # then its heteroatoms by element, which paint over it.
    assert all("color" in s for s in view["select"])
    lig = [s for s in view["select"] if s["label_asym_id"] == "</script>"]
    gold = molstar._rgb(molstar.COLORS["ligand"])
    assert lig[0] == {"label_asym_id": "</script>", "color": gold, "sideChain": True,
                      "representationColor": gold}  # fmt: skip
    assert [s["type_symbol"] for s in lig[1:3]] == ["N", "O"]
    html = molstar.viewer_html(view)
    assert f"{molstar.URL}/{molstar.PLUGIN}" in html
    data = re.search(r"const view = (.*);\n", html).group(1)
    assert "</script>" not in data and json.loads(data)["ligand"] == {"label_asym_id": "</script>"}


def test_viewer_fetches_from_pdbe_or_the_servers_own_path(monkeypatch):
    view = {"pdb": "1iep"}
    monkeypatch.delenv("EXPLORER_PDBE_URL", raising=False)
    assert 'new URL("https://www.ebi.ac.uk/pdbe/", document.baseURI)' in molstar.viewer_html(view)
    # Public server: the explorer's own /pdbe/ path, which Caddy forwards to PDBe.
    monkeypatch.setenv("EXPLORER_PDBE_URL", "/pdbe/")
    assert 'new URL("/pdbe/", document.baseURI)' in molstar.viewer_html(view)


def test_sequence_panel_gets_the_structure_colours_and_readable_letters():
    chain = compare_chain("MKTAYIAKQR", "3YFI--W3", 2, 1)
    site = classify_site([("A", "A", 5, 315, "TYR", 3.1)], {"A": chain})
    view = molstar.spec("1IEP", "C", {"A": chain}, site)
    # Same classes and colours as the 3D view, without the per-element ligand items.
    assert all("type_symbol" not in s and "sideChain" not in s for s in view["sequence"])
    assert {s["color"]["r"] for s in view["sequence"]} >= {0xC1, 0x00}
    css = molstar.light_text_css()
    # White letters on crimson and dark teal, dark letters on grey, orange, gold.
    assert "rgb(193, 21, 79)" in css and "rgb(0, 106, 128)" in css
    assert "rgb(154, 154, 154)" not in css and "rgb(230, 184, 0)" not in css
    assert css in molstar.viewer_html(view)


def test_chained_hsps_cover_both_sides_of_an_insertion():
    from residues import compare_chain_hsps

    # Structure 1-3 and 7-9 align to activity 1-3 and 4-6; 4-6 is an inserted partner.
    chain = compare_chain_hsps("MKTGGGAYQ", [("3", 1, 1), ("1YF1", 7, 4)])
    counts = chain.counts()
    assert (counts["identical"], counts["substituted"], counts["unaligned"]) == (5, 1, 3)
    assert chain.by_position()[8].activity_residue == "F"
