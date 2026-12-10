"""Suggestions, full-screen molecule drawings and per-source shares (no database)."""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from common import draw_svg, enlarge_svg, share_per_group  # noqa: E402
from suggest import make_index, options, rank  # noqa: E402


def index() -> pd.DataFrame:
    rows = [
        ("IMATINIB", "IMATINIB · CHEMBL941", "CHEMBL941", "ChEMBL ID"),
        ("Gleevec", "Gleevec · CHEMBL941 (IMATINIB)", "CHEMBL941", "ChEMBL ID"),
        ("IMATINIB MESYLATE", "IMATINIB MESYLATE · CHEMBL1642", "CHEMBL1642", "ChEMBL ID"),
        ("N-desmethyl imatinib", "N-desmethyl imatinib · CHEMBL1", "CHEMBL1", "ChEMBL ID"),
        ("STI IMATINIB", "STI · IMATINIB (PDB ligand)", "STI", "CCD code"),
        ("000 methyl hydrogen carbonate", "000 · METHYL … (PDB ligand)", "000", "CCD code"),
        ("Dimatinibol", "Dimatinibol · CHEMBL2", "CHEMBL2", "ChEMBL ID"),
    ]
    return make_index([pd.DataFrame(rows, columns=["text", "label", "term", "mode"])])


def test_rank_puts_prefix_then_word_then_substring():
    labels = rank(index(), "imatinib").label.tolist()
    assert labels[:2] == ["IMATINIB · CHEMBL941", "IMATINIB MESYLATE · CHEMBL1642"]
    # A word starting with the term before a substring inside a word.
    assert labels.index("STI · IMATINIB (PDB ligand)") < labels.index("Dimatinibol · CHEMBL2")
    assert labels.index("N-desmethyl imatinib · CHEMBL1") < labels.index("Dimatinibol · CHEMBL2")


def test_rank_is_case_insensitive_short_terms_and_modes():
    assert rank(index(), "GLEE").term.tolist() == ["CHEMBL941"]
    assert rank(index(), "i").empty  # too short to suggest anything
    assert rank(index(), "imatinib", modes={"CCD code"}).term.tolist() == ["STI"]
    assert rank(index(), "zzz").empty


def test_options_carry_the_term_and_the_mode():
    opts = options(index(), " 000 ")
    # A CCD code made of digits keeps its mode (Auto would read it as a BindingDB ID).
    assert {"label": "000 · METHYL … (PDB ligand)", "term": "000", "mode": "CCD code"} in opts
    assert all(set(o) == {"label", "term", "mode"} for o in opts)
    assert options(index(), "   ") == []


def test_enlarged_drawing_keeps_its_view_box():
    svg = draw_svg("CCO", 300, 200)
    big = enlarge_svg(svg, 4)
    assert "width='1200px' height='800px' viewBox='0 0 300 200'" in big
    # Only the root element: the drawing itself is untouched.
    assert big.split("<!-- END OF HEADER -->")[1] == svg.split("<!-- END OF HEADER -->")[1]


def test_share_per_group_normalizes_each_source():
    df = pd.DataFrame(
        {
            "source": ["chembl", "chembl", "pdbbind"],
            "bin": [0.0, 1.0, 0.0],
            "bin_end": [1.0, 2.0, 1.0],
            "n": [900, 100, 10],
        }
    )
    out = share_per_group(df, "source")
    real = out[~out.closing]
    assert real.set_index(["source", "bin"]).share.to_dict() == {
        ("chembl", 0.0): 90.0,
        ("chembl", 1.0): 10.0,
        ("pdbbind", 0.0): 100.0,
    }
    # One closing point per source, at the end of its last bin.
    assert out[out.closing].set_index("source").bin.to_dict() == {"chembl": 2.0, "pdbbind": 1.0}
