"""The PDB entry page's 3D view: PDBe's Mol* plugin, self-hosted, in an iframe.

The plugin's code comes from the explorer's own static files (``static/molstar/``, fetched
by ``deploy/fetch_molstar.py``, served at ``/app/static/molstar/``); the browser loads only
the coordinates from PDBe. On the public server it loads them from the server's own
``/pdbe/`` path instead (``EXPLORER_PDBE_URL``), which Caddy forwards to PDBe without the
visitor's address, cookies or referrer (``deploy/Caddyfile``): no visitor data leave the
server. :func:`viewer_html` writes a page that loads the entry, colours
the compared chains by :mod:`residues` class, shows the binding-site residues' side chains,
labels them, and zooms on the ligand copy, drawn with gold carbons and its other atoms in
element colours. Residues are selected by label chain and
``label_seq_id`` (the SEQRES index), the ligand copy by its label chain, which is unique
per non-polymer instance.

Pure (builds HTML only): tested in ``tests/test_residues.py``.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

from residues import (
    IDENTICAL,
    MISSING,
    NOT_COMPARED,
    SUBSTITUTED,
    UNALIGNED,
    ChainComparison,
    SiteResidue,
    ranges,
)

STATIC = Path(__file__).resolve().parent / "static" / "molstar"
URL = "/app/static/molstar"
PLUGIN, STYLESHEET = "pdbe-molstar-plugin.js", "pdbe-molstar-light.css"
#: PDBe's base URL; every file and API request of the plugin starts with it (``pdbeUrl``).
PDBE_URL = "https://www.ebi.ac.uk/pdbe/"


def pdbe_url() -> str:
    """Where the browser fetches PDBe's files: ``EXPLORER_PDBE_URL`` (``/pdbe/`` on the public
    server, a path of the explorer's own domain) or PDBe itself."""
    return (os.environ.get("EXPLORER_PDBE_URL") or "").strip() or PDBE_URL


#: Class colours, chosen so that every pair stays apart (OKLab distance >= 10) in simulated
#: protanopia, deuteranopia and tritanopia and >= 15 in normal vision: crimson and orange for
#: what differs, sky blue for what is outside the alignment, dark teal for identical binding-site
#: residues, mid grey for the rest of a compared chain (dark enough to stand apart from the
#: near white of chains not compared: OKLab distance 27), near white for chains not compared.
COLORS = {
    SUBSTITUTED: "#C1154F",
    MISSING: "#F26C0D",
    UNALIGNED: "#00AAFF",
    "site identical": "#006A80",
    IDENTICAL: "#9A9A9A",
    NOT_COMPARED: "#F2F2F2",
    "ligand": "#E6B800",
}
LEGEND = {
    SUBSTITUTED: "substituted in the target",
    MISSING: "missing in the target (gap)",
    UNALIGNED: "outside the alignment",
    "site identical": "binding site, identical",
    IDENTICAL: "identical (compared chain)",
    NOT_COMPARED: "chain not compared",
    "ligand": "ligand carbons (other atoms by element)",
}
#: Ligand atoms other than carbon, in Jmol's element colours (``type_symbol`` as Mol* stores it,
#: upper case). Elements not listed keep the ligand colour.
ELEMENTS = {
    "N": "#3050F8",
    "O": "#FF0D0D",
    "S": "#FFFF30",
    "P": "#FF8000",
    "F": "#90E050",
    "CL": "#1FF01F",
    "BR": "#A62929",
    "I": "#940094",
    "B": "#FFB5B5",
    "SE": "#FFA100",
    "SI": "#F0C8A0",
    "AS": "#BD80E3",
    "H": "#FFFFFF",
    "D": "#FFFFFF",
    "FE": "#E06633",
    "ZN": "#7D80B0",
    "CU": "#C88033",
    "CO": "#F090A0",
    "NI": "#50D050",
    "MN": "#9C7AC7",
    "MG": "#8AFF00",
    "CA": "#3DFF00",
    "NA": "#AB5CF2",
    "K": "#8F40D4",
    "HG": "#B8B8D0",
    "PT": "#D0D0E0",
    "RU": "#248F8F",
    "V": "#A6A6AB",
}


def available() -> bool:
    return (STATIC / PLUGIN).is_file() and (STATIC / STYLESHEET).is_file()


def _rgb(hex_color: str) -> dict[str, int]:
    h = hex_color.lstrip("#")
    return {"r": int(h[0:2], 16), "g": int(h[2:4], 16), "b": int(h[4:6], 16)}


def spec(
    pdb_id: str,
    ligand_asym_id: str,
    chains: dict[str, ChainComparison],
    site: list[SiteResidue],
) -> dict:
    """What the page shows: colour ranges per compared chain, side chains and labels for the
    binding site, and the ligand copy to zoom on."""
    select = []
    for asym, comparison in sorted(chains.items()):
        for cls, first, last in ranges(
            comparison.residues, (SUBSTITUTED, MISSING, UNALIGNED, IDENTICAL)
        ):
            select.append(
                {
                    "label_asym_id": asym,
                    "beg_label_seq_id": first,
                    "end_label_seq_id": last,
                    "color": _rgb(COLORS[cls]),
                }
            )
    tooltips = []
    for r in site:
        if r.position is None:
            query = {"label_asym_id": r.label_asym_id, "auth_seq_id": r.auth_seq_id}
        else:
            query = {"label_asym_id": r.label_asym_id, "label_seq_id": r.position}
        color = _rgb(COLORS["site identical"] if r.cls == IDENTICAL else COLORS[r.cls])
        # representationColor: the added side-chain sticks take the class colour too (they are
        # a separate representation, which pdbe-molstar otherwise colours by element).
        select.append({**query, "color": color, "sideChain": True, "representationColor": color})
        tooltips.append({**query, "tooltip": f"binding site: {r.cls} ({r.label})"})
    ligand = {"label_asym_id": ligand_asym_id}
    # Every selected item needs its own colour (pdbe-molstar paints one without it orange).
    # Later items paint over earlier ones: the whole copy gold, then its heteroatoms.
    gold = _rgb(COLORS["ligand"])
    select.append({**ligand, "color": gold, "sideChain": True, "representationColor": gold})
    for symbol, hex_color in ELEMENTS.items():
        c = _rgb(hex_color)
        select.append({**ligand, "type_symbol": symbol, "color": c, "representationColor": c})
    # The sequence panel: the same classes per residue, the ligand copy gold (no elements).
    sequence = [
        {k: v for k, v in item.items() if k not in ("sideChain", "representationColor")}
        for item in select
        if "type_symbol" not in item
    ]
    return {
        "pdb": pdb_id.lower(),
        "ligand": ligand,
        "select": select,
        "sequence": sequence,
        "tooltips": tooltips,
        "other": _rgb(COLORS[NOT_COMPARED]),
    }


def _luminance(hex_color: str) -> float:
    """WCAG relative luminance."""

    def channel(v: int) -> float:
        x = v / 255
        return x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4

    c = _rgb(hex_color)
    return 0.2126 * channel(c["r"]) + 0.7152 * channel(c["g"]) + 0.0722 * channel(c["b"])


#: The sequence panel's letter colour (``.msp-sequence-present`` in the light stylesheet).
SEQUENCE_TEXT = "#332B1F"


def light_text_css() -> str:
    """White letters in the sequence panel on class colours where white reads better than the
    panel's dark text. The panel sets each residue's colour inline as
    ``background-color: rgb(r, g, b)``, so an attribute selector finds them."""
    text = _luminance(SEQUENCE_TEXT)
    rules = []
    for hex_color in dict.fromkeys(COLORS.values()):
        bg = _luminance(hex_color)
        if (1.05) / (bg + 0.05) > (bg + 0.05) / (text + 0.05):
            c = _rgb(hex_color)
            rules.append(
                f'.msp-sequence-wrapper span[style*="rgb({c["r"]}, {c["g"]}, {c["b"]})"]'
                " { color: #fff; }"
            )
    return "\n".join(rules)


def _json(value: object) -> str:
    """JSON safe inside a ``<script>`` element."""
    return json.dumps(value).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def viewer_html(view: dict, height: int = 640, pdbe: str | None = None) -> str:
    pdbe = pdbe or pdbe_url()
    return f"""<!DOCTYPE html>
<html><head><meta charset="utf-8">
<link rel="stylesheet" href="{URL}/{STYLESHEET}">
<script src="{URL}/{PLUGIN}"></script>
<style>html, body {{ margin: 0; }} #viewer {{ position: relative; width: 100%;
  height: {height}px; }}
{light_text_css()}</style>
</head><body>
<div id="viewer"></div>
<script>
const view = {_json(view)};
const box = document.getElementById("viewer");
if (typeof PDBeMolstarPlugin === "undefined") {{
  box.textContent = "The 3D viewer's code did not load from {URL}/ "
    + "(static serving off, or deploy/fetch_molstar.py not run).";
}} else {{
  const viewer = new PDBeMolstarPlugin();
  viewer.events.loadComplete.subscribe(async (ok) => {{
    if (!ok) {{ box.textContent = "PDBe could not deliver " + view.pdb + "."; return; }}
    await viewer.visual.select({{ data: view.select, nonSelectedColor: view.other }});
    await viewer.visual.sequenceColor({{ data: view.sequence, nonSelectedColor: view.other }});
    await viewer.visual.tooltips({{ data: view.tooltips }});
    // Directly and without animation: visual.focus animates, and the plugin's own camera
    // reset at the end of loading can still be running and win.
    const ligand = viewer.getLociForParams([view.ligand]);
    viewer.plugin.managers.camera.focusLoci(ligand, {{ durationMs: 0, minRadius: 12 }});
  }});
  viewer.render(box, {{
    // The sequence panel is a control panel: controls on, every other panel off.
    // Absolute, as the plugin builds its URLs by appending to it; a path like /pdbe/ is the
    // explorer's own domain, forwarded to PDBe by the server.
    pdbeUrl: new URL({_json(pdbe)}, document.baseURI).href,
    moleculeId: view.pdb, hideControls: false, sequencePanel: true, leftPanel: false,
    rightPanel: false, logPanel: false, pdbeLink: false,
    selectInteraction: false, landscape: true, bgColor: {{ r: 255, g: 255, b: 255 }},
  }});
}}
</script>
</body></html>"""
