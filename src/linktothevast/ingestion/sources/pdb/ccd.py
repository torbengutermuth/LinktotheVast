"""Chemical Component Dictionary (CCD): download location and parser.

``components.cif.gz`` holds one mmCIF data block per chemical component.
Blocks are streamed one at a time, so the whole dictionary is never held in
memory, and each is parsed with gemmi.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gemmi import cif

CCD_URL = "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz"
CCD_FILE = "components.cif.gz"

#: ``_chem_comp`` items copied into the component table (item → column).
CHEM_COMP_ITEMS = {
    "id": "comp_id",
    "name": "name",
    "type": "type",
    "pdbx_type": "pdbx_type",
    "formula": "formula",
    "formula_weight": "formula_weight",
    "pdbx_formal_charge": "formal_charge",
    "pdbx_synonyms": "synonyms",
    "one_letter_code": "one_letter_code",
    "three_letter_code": "three_letter_code",
    "mon_nstd_parent_comp_id": "parent_comp_id",
    "pdbx_release_status": "release_status",
    "pdbx_replaced_by": "replaced_by",
    "pdbx_initial_date": "initial_date",
    "pdbx_modified_date": "modified_date",
    "pdbx_ambiguous_flag": "ambiguous_flag",
}
FLOAT_COLUMNS = {"formula_weight"}
INT_COLUMNS = {"formal_charge"}

#: Preferred (type, program) for the convenience SMILES column, best first.
SMILES_PREFERENCE = (
    ("SMILES_CANONICAL", "OpenEye OEToolkits"),
    ("SMILES_CANONICAL", "CACTVS"),
    ("SMILES", "OpenEye OEToolkits"),
    ("SMILES", "CACTVS"),
    ("SMILES", "ACDLabs"),
)


@dataclass
class Component:
    """One parsed CCD entry."""

    row: dict[str, Any]
    descriptors: list[dict[str, Any]]


def _value(raw: str) -> str | None:
    return None if cif.is_null(raw) else cif.as_string(raw)


def _category(block: cif.Block, name: str) -> list[dict[str, str | None]]:
    table = block.find_mmcif_category(name)
    tags = [tag[len(name) :] for tag in table.tags]
    return [dict(zip(tags, (_value(v) for v in row), strict=True)) for row in table]


def iter_cif_blocks(path: Path) -> Iterator[str]:
    """Yield the text of each ``data_`` block of a (gzipped) CIF file.

    A new block starts at a ``data_`` line outside a semicolon text field.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    lines: list[str] = []
    in_text_field = False
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(";"):
                in_text_field = not in_text_field
            elif not in_text_field and line.startswith("data_") and lines:
                yield "".join(lines)
                lines = []
            lines.append(line)
    if lines:
        yield "".join(lines)


def parse_component(text: str) -> Component:
    """Parse one CCD data block into a component row and its descriptor rows."""
    block = cif.read_string(text).sole_block()
    chem_comp = _category(block, "_chem_comp.")
    if not chem_comp:
        raise ValueError(f"block {block.name} has no _chem_comp category")
    item = chem_comp[0]
    row: dict[str, Any] = {column: item.get(key) for key, column in CHEM_COMP_ITEMS.items()}
    row["comp_id"] = row["comp_id"] or block.name
    for column in FLOAT_COLUMNS:
        row[column] = float(row[column]) if row[column] is not None else None
    for column in INT_COLUMNS:
        row[column] = int(row[column]) if row[column] is not None else None

    atoms = _category(block, "_chem_comp_atom.")
    row["n_atoms"] = len(atoms)
    row["n_heavy_atoms"] = sum(
        1 for a in atoms if (a.get("type_symbol") or "").upper() not in {"H", "D"}
    )

    descriptors = [
        {
            "comp_id": row["comp_id"],
            "type": d.get("type"),
            "program": d.get("program"),
            "program_version": d.get("program_version"),
            "descriptor": d.get("descriptor"),
        }
        for d in _category(block, "_pdbx_chem_comp_descriptor.")
    ]
    by_kind = {(d["type"], d["program"]): d["descriptor"] for d in descriptors}
    row["smiles"] = next((by_kind[k] for k in SMILES_PREFERENCE if by_kind.get(k)), None)
    row["inchi"] = next((d["descriptor"] for d in descriptors if d["type"] == "InChI"), None)
    row["inchikey"] = next((d["descriptor"] for d in descriptors if d["type"] == "InChIKey"), None)
    row["cif_block"] = text
    return Component(row, descriptors)


def iter_components(path: Path) -> Iterator[Component]:
    for text in iter_cif_blocks(path):
        yield parse_component(text)
