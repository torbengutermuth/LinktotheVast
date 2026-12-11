"""Five-set Venn diagram: which (PDB entry, ligand) complexes each resource links to activities.

Usage: uv run --with matplotlib python paper/analysis/venn_five.py [database]   (default linker)

matplotlib is not a project dependency; `uv run --with` adds it for this run only.

The five resources have no common triplet: PDBbind and BindingDB rows carry no ChEMBL target,
and BioChemGraph's targets are UniProt accessions. The unit they share is the complex, a pair
(PDB entry, CCD/HET code of the ligand):

- ActivityFinder: the PDB entry and HET code of its published links
  (data/activityfinder/2025-04-25/af_quadruplets.tsv, from activityfinder_triplets.sql);
- BioChemGraph: PDB and LIG of its simple report of 2026-11-29;
- BindingDB: every reactant set (any curation, ChEMBL imports included) with a complex, a PDB
  entry in both its ligand list ("PDB ID(s) for Ligand-Target Complex") and the PDB list of a
  target chain, with its "Ligand HET ID in PDB". The ligand list alone names any entry that
  contains the ligand: 59,787 pairs, of which 6,604 are complexes in this sense and only
  36,694 have the ligand code in the entry at all (2026-12-10);
- PDBbind v2020: the PDB entry and ligand code of each index line;
- LinktotheVast: entry links at levels 1-4, all three activity sources, all methods, including
  PDBbind values linked to complexes other than the one they were curated for (those are part
  of LinktotheVast; the PDBbind set holds only PDBbind's own complexes).

Writes data/builds/paper_2026-12-11/venn_five_<database>.json and .tsv (the count of every
one of the 31 regions, the table view of the figure) and paper/figures/venn_five.pdf/.png.
Read-only on the database.
"""

from __future__ import annotations

import csv
import itertools
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.patches import Ellipse  # noqa: E402
from sqlalchemy import create_engine, text  # noqa: E402
from sqlalchemy.engine import make_url  # noqa: E402

from linktothevast.config import get_settings  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BUILD = ROOT / "data/builds/paper_2026-12-11"
AF = ROOT / "data/activityfinder/2025-04-25/af_quadruplets.tsv"
BCG = ROOT / "data/biochemgraph/2026-11-29/bioactivity_report_simple.tsv"
FIGURES = ROOT / "paper/figures"

NAMES = ["ActivityFinder", "BioChemGraph", "BindingDB", "PDBbind", "LinktotheVast"]

SQL = {
    "BindingDB": """
        SELECT DISTINCT upper(trim(p)), upper(trim(rs.ligand_het_id))
        FROM bindingdb_staging.reactant_sets rs,
             unnest(string_to_array(rs.complex_pdb_ids, ',')) p
        WHERE rs.complex_pdb_ids IS NOT NULL AND trim(p) <> ''
          AND rs.ligand_het_id IS NOT NULL AND trim(rs.ligand_het_id) <> ''
          AND EXISTS (SELECT 1 FROM bindingdb_staging.chains c
                      WHERE c.reactant_set_id = rs.reactant_set_id
                        AND upper(trim(p)) = ANY (string_to_array(upper(c.pdb_ids), ',')))""",
    "PDBbind": """
        SELECT DISTINCT upper(pdb_id), upper(comp_id) FROM pdbbind_staging.affinities
        WHERE comp_id IS NOT NULL""",
    # Every entry link at levels 1-4, PDBbind values linked to other complexes included: they are
    # part of LinktotheVast. The PDBbind set above holds only the complexes PDBbind curated.
    "LinktotheVast": """
        SELECT DISTINCT upper(pdb_id), upper(comp_id) FROM derived.entry_link_details
        WHERE molecule_link_type_id <= 4""",
}

# Ellipses of the classic symmetric five-set Venn diagram (centre x, centre y, angle), all
# 0.87 x 0.50 in a unit square; every one of the 31 regions is non-empty.
ELLIPSES = [
    (0.428, 0.449, 155.0),
    (0.469, 0.543, 82.0),
    (0.558, 0.523, 10.0),
    (0.578, 0.432, 118.0),
    (0.489, 0.383, 46.0),
]
WIDTH, HEIGHT = 0.87, 0.50
# Where each set's name goes, outside its own lobe.
NAME_AT = [
    (-0.06, 0.80, "left"),
    (0.62, 0.985, "left"),
    (1.08, 0.84, "right"),
    (1.08, 0.17, "right"),
    (0.13, 0.03, "right"),
]

# Reference palette: sequential blue, steps 100-500 (lighter half, so that dark ink stays
# readable on most regions); a neutral tint for empty regions; text inks; chart chrome.
BLUES = [
    "#cce3fd",
    "#b6d5f8",
    "#9dc8f7",
    "#84b9f3",
    "#6aabf1",
    "#519ced",
    "#338ced",
    "#257de0",
    "#2370cd",
]
EMPTY = "#efefef"
# Label nudges (data units) for regions whose deepest point crowds a neighbour's label or an
# outline; keys are region bitmasks (1 ActivityFinder, 2 BioChemGraph, 4 BindingDB,
# 8 PDBbind, 16 LinktotheVast).
NUDGE = {
    17: (0.016, -0.002),
    21: (0.004, 0.012),
    22: (0.018, -0.014),
    24: (0.022, -0.010),
    26: (-0.010, 0.002),
}
INK, INK_ON_DARK, OUTLINE = "#191919", "#ffffff", "#666666"


# BindingDB's ligand list alone (no target chain condition), for the text.
BDB_LIGAND_LIST = """
    SELECT count(DISTINCT (upper(trim(p)), upper(trim(rs.ligand_het_id))))
    FROM bindingdb_staging.reactant_sets rs, unnest(string_to_array(rs.complex_pdb_ids, ',')) p
    WHERE rs.complex_pdb_ids IS NOT NULL AND trim(p) <> ''
      AND rs.ligand_het_id IS NOT NULL AND trim(rs.ligand_het_id) <> ''"""


def bindingdb_ligand_list(database: str) -> int:
    url = make_url(str(get_settings().database_url)).set(database=database)
    with create_engine(url).connect() as conn:
        return conn.execute(text(BDB_LIGAND_LIST)).scalar_one()


def load_sets(database: str) -> dict[str, set[tuple[str, str]]]:
    sets: dict[str, set[tuple[str, str]]] = {}
    with AF.open() as f:
        sets["ActivityFinder"] = {
            (r["pdb_id"].upper(), r["het_code"].upper()) for r in csv.DictReader(f, delimiter="\t")
        }
    with BCG.open() as f:
        sets["BioChemGraph"] = {
            (r["PDB"].upper(), r["LIG"].upper()) for r in csv.DictReader(f, delimiter="\t")
        }
    url = make_url(str(get_settings().database_url)).set(database=database)
    with create_engine(url).connect() as conn:
        for name, sql in SQL.items():
            sets[name] = {(a, b) for a, b in conn.execute(text(sql))}
    return sets


def regions(sets: dict[str, set[tuple[str, str]]]) -> dict[int, int]:
    """Count of every exclusive region; bit i of the key = member of NAMES[i]."""
    membership: dict[tuple[str, str], int] = {}
    for i, name in enumerate(NAMES):
        for pair in sets[name]:
            membership[pair] = membership.get(pair, 0) | (1 << i)
    counts = dict.fromkeys(range(1, 32), 0)
    for mask in membership.values():
        counts[mask] += 1
    return counts


def region_raster(n: int = 900) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Region bitmask of every pixel of the unit square."""
    xs = (np.arange(n) + 0.5) / n
    x, y = np.meshgrid(xs, xs)
    mask = np.zeros((n, n), dtype=np.int32)
    for i, (cx, cy, angle) in enumerate(ELLIPSES):
        a = np.radians(angle)
        dx, dy = x - cx, y - cy
        u = (dx * np.cos(a) + dy * np.sin(a)) / (WIDTH / 2)
        v = (-dx * np.sin(a) + dy * np.cos(a)) / (HEIGHT / 2)
        mask |= ((u * u + v * v) <= 1).astype(np.int32) << i
    return x, y, mask


def deepest_point(region: np.ndarray, xs: np.ndarray, ys: np.ndarray) -> tuple[float, float]:
    """The point of a region farthest inside it (repeated 4-neighbour erosion)."""
    current = region.copy()
    while True:
        eroded = (
            current
            & np.roll(current, 1, 0)
            & np.roll(current, -1, 0)
            & np.roll(current, 1, 1)
            & np.roll(current, -1, 1)
        )
        if not eroded.any():
            break
        current = eroded
    rows, cols = np.nonzero(current)
    k = len(rows) // 2
    return float(xs[rows[k], cols[k]]), float(ys[rows[k], cols[k]])


def draw(sets: dict[str, set[tuple[str, str]]], counts: dict[int, int], out: Path) -> None:
    x, y, mask = region_raster()
    cmap = LinearSegmentedColormap.from_list("blues", BLUES)
    norm = LogNorm(vmin=1, vmax=max(counts.values()))
    image = np.ones((*mask.shape, 4))  # white outside every set
    for code, count in counts.items():
        image[mask == code] = cmap(norm(count)) if count else matplotlib.colors.to_rgba(EMPTY)

    fig, ax = plt.subplots(figsize=(8.6, 8.0))
    ax.imshow(image, origin="lower", extent=(0, 1, 0, 1), interpolation="nearest")
    for cx, cy, angle in ELLIPSES:
        ax.add_patch(Ellipse((cx, cy), WIDTH, HEIGHT, angle=angle, fill=False, lw=1.0, ec=OUTLINE))
    for code, count in counts.items():
        px, py = deepest_point(mask == code, x, y)
        dx, dy = NUDGE.get(code, (0.0, 0.0))
        px, py = px + dx, py + dy
        dark = count and norm(count) > 0.8
        ax.text(
            px,
            py,
            f"{count:,}",
            ha="center",
            va="center",
            fontsize=8.5,
            color=INK_ON_DARK if dark else INK,
        )
    for name, (nx, ny, align) in zip(NAMES, NAME_AT, strict=True):
        ax.text(
            nx,
            ny,
            f"{name}\n{len(sets[name]):,}",
            ha=align,
            va="center",
            fontsize=11,
            color=INK,
            fontweight="bold",
            linespacing=1.3,
        )
    ax.set_xlim(-0.08, 1.1)
    ax.set_ylim(-0.03, 1.03)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out.with_suffix(".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    database = sys.argv[1] if len(sys.argv) > 1 else "linker"
    sets = load_sets(database)
    counts = regions(sets)
    label = lambda code: " & ".join(n for i, n in enumerate(NAMES) if code >> i & 1)  # noqa: E731
    result = {
        "unit": "(PDB entry, ligand code)",
        "totals": {name: len(sets[name]) for name in NAMES},
        "union": sum(counts.values()),
        "bindingdb_ligand_list_pairs": bindingdb_ligand_list(database),
        "regions": {
            label(c): counts[c] for c in sorted(counts, key=lambda c: (bin(c).count("1"), c))
        },
    }
    pairwise = {}
    for a, b in itertools.combinations(NAMES, 2):
        pairwise[f"{a} & {b}"] = len(sets[a] & sets[b])
    result["pairwise"] = pairwise
    (BUILD / f"venn_five_{database}.json").write_text(json.dumps(result, indent=1))
    with (BUILD / f"venn_five_{database}.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([*NAMES, "complexes"])
        for code in sorted(counts, key=lambda c: (-bin(c).count("1"), c)):
            w.writerow([*("x" if code >> i & 1 else "" for i in range(5)), counts[code]])
    FIGURES.mkdir(exist_ok=True)
    draw(sets, counts, FIGURES / "venn_five")
    print(json.dumps({k: result[k] for k in ("totals", "union")}, indent=1))
    print("all five:", counts[31], "empty regions:", [label(c) for c, v in counts.items() if not v])


if __name__ == "__main__":
    main()
