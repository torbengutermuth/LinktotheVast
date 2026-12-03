"""Parse PDBbind's plain-text index files and normalize the binding data the ChEMBL way.

Pure functions, no I/O beyond reading lines, so every rule is unit tested
(decision D17). Two layouts of the binding data exist:

- **v2020** (``PDBbind_v2020_plain_text_index``): ``INDEX_general_PL_data.2020``,
  one protein-ligand complex per line (example values made up)::

      1abc  2.20  2012   5.30  Ki=5uM        // 1abc.pdf (ABC) incomplete ligand structure

  PDB code, resolution (``NMR`` for NMR structures), release year,
  -log(Kd/Ki/IC50 in M), the measurement as published, then after ``//`` the
  reference, the ligand name in parentheses, and an optional note. Next to it
  ``INDEX_general_PL_name.2020`` (PDB code, release year, UniProt ID or
  ``------``, protein name) and ``INDEX_refined_data.2020`` (the refined set).
- **v2020.R1** (the free PDBbind+ package of 2025: the v2020 complexes still in
  v2024, with revised binding data): ``INDEX_general_PL.2020R1.lst``, the same
  lines without the -logK column::

      1abc  2.20  2012  Ki=5uM        // 1abc.pdf (ABC) incomplete ligand structure

  It has no name or refined-set file.

**Ligand:** a single CCD code becomes ``comp_id``; R1 pads short codes with
underscores (``_Y3`` is ``Y3``). Everything else is kept with a reason instead
of being guessed: peptides (``(5-mer)``), several codes (``(ABC&DEF)``,
``(SIA-GAL)``, ``(GLA/GLB)``), a code with a qualifier (``(FMN ox)``, the
redox state), and names that are not a code at all.

**Measurement:** ``type`` (Kd, Ki, IC50), ``relation`` (=, <, >, <=, >=, ~),
``value`` and ``units`` as published; ``standard_*`` in nM as ChEMBL does,
with ChEMBL's unit and endpoint identifiers (checked against ChEMBL 37), and
``pchembl_value`` = -log10(molar) rounded to two decimals only for ``=``
(ChEMBL's rule). Unknown types or units are not parsed, never approximated.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation

#: File name prefixes of the index files; ``<prefix>.<version>[.lst]``, e.g. ``.2020``.
DATA_FILE = "INDEX_general_PL_data"  # v2020
R1_DATA_FILE = "INDEX_general_PL"  # v2020.R1 (INDEX_general_PL.2020R1.lst)
NAME_FILE = "INDEX_general_PL_name"
REFINED_FILE = "INDEX_refined_data"
#: One of these holds the binding data (the first one present is used).
DATA_FILES = (DATA_FILE, R1_DATA_FILE)
OPTIONAL_FILES = (NAME_FILE, REFINED_FILE)
INDEX_FILES = (*DATA_FILES, *OPTIONAL_FILES)

# Skip reasons recorded while parsing (more are added by the build, D17).
PEPTIDE = "peptide"
SEVERAL_CODES = "several_codes"
QUALIFIED_CODE = "qualified_code"
UNPARSED_LIGAND = "unparsed_ligand"
UNPARSED_AFFINITY = "unparsed_affinity"
UNPARSED_LINE = "unparsed_line"
DUPLICATE_PDB_ID = "duplicate_pdb_id"

#: The measurement types PDBbind uses, in ChEMBL's spelling.
TYPES = {"kd": "Kd", "ki": "Ki", "ic50": "IC50"}
#: Factor from the published unit to nM.
TO_NM = {
    "fM": Decimal("0.000001"),
    "pM": Decimal("0.001"),
    "nM": Decimal(1),
    "uM": Decimal(1000),
    "mM": Decimal(1000000),
    "M": Decimal(1000000000),
}
RELATIONS = ("<=", ">=", "=", "<", ">", "~")
#: ChEMBL's identifiers for nM and for the three endpoints (ChEMBL 37, ``activities``).
STANDARD_UNITS = "nM"
UO_NM = "UO_0000065"
QUDT_NM = "http://www.openphacts.org/units/Nanomolar"
BAO_ENDPOINTS = {"Kd": "BAO_0000034", "Ki": "BAO_0000192", "IC50": "BAO_0000190"}
#: PDBbind gives -logK with two decimals; larger differences to our value are reported.
NEG_LOG_TOLERANCE = 0.015

_AFFINITY = re.compile(
    r"^(?P<type>[A-Za-z0-9]+?)(?P<relation><=|>=|=|<|>|~)"
    r"(?P<value>[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)(?P<units>[a-zA-Z]+)$"
)
_CODE = re.compile(r"^[A-Za-z0-9]{1,5}$")
_PEPTIDE = re.compile(r"^[0-9]+-mer$", re.IGNORECASE)
_CODE_SEPARATORS = re.compile(r"\s*[-&/+,]\s*")
_QUALIFIED = re.compile(r"^([A-Za-z0-9]{1,5})\s+[a-z]+$")
_REFERENCE = re.compile(r"^(?P<reference>\S+)\s+\((?P<ligand>[^)]*)\)\s*(?P<note>.*)$")


@dataclass(frozen=True)
class Measurement:
    """A PDBbind measurement as published and standardized (ChEMBL's ``activities`` fields)."""

    type: str
    relation: str
    value: Decimal
    units: str
    standard_value: Decimal
    pchembl_value: Decimal | None
    #: -log10 of the molar value whatever the relation, to compare with PDBbind's column.
    neg_log_value: float | None

    @property
    def standard_type(self) -> str:
        return self.type

    @property
    def standard_relation(self) -> str:
        return self.relation

    @property
    def bao_endpoint(self) -> str:
        return BAO_ENDPOINTS[self.type]


def parse_affinity(text: str) -> Measurement | None:
    """``Kd=8.2uM`` → :class:`Measurement`; ``None`` for anything not exactly understood."""
    match = _AFFINITY.match(text.strip())
    if match is None:
        return None
    kind = TYPES.get(match["type"].lower())
    factor = TO_NM.get(match["units"])
    if kind is None or factor is None:
        return None
    try:
        value = Decimal(match["value"])
    except InvalidOperation:  # pragma: no cover - the pattern only admits numbers
        return None
    standard = value * factor
    neg_log = round(-math.log10(standard * Decimal("1e-9")), 2) if standard > 0 else None
    pchembl = (
        Decimal(f"{neg_log:.2f}") if match["relation"] == "=" and neg_log is not None else None
    )
    return Measurement(
        type=kind,
        relation=match["relation"],
        value=value,
        units=match["units"],
        standard_value=standard,
        pchembl_value=pchembl,
        neg_log_value=neg_log,
    )


def parse_ligand(name: str) -> tuple[str | None, str | None]:
    """The ligand name (without parentheses) → ``(comp_id, None)`` or ``(None, reason)``."""
    name = name.strip()
    padded = name.lstrip("_")  # R1 pads 1- and 2-character codes: __U, _Y3
    if _CODE.match(padded):
        return padded.upper(), None
    if _PEPTIDE.match(name):
        return None, PEPTIDE
    if _QUALIFIED.match(name):
        return None, QUALIFIED_CODE
    parts = [p for p in _CODE_SEPARATORS.split(name) if p]
    if len(parts) > 1 and all(_CODE.match(p) for p in parts):
        return None, SEVERAL_CODES
    return None, UNPARSED_LIGAND


@dataclass(frozen=True)
class AffinityRecord:
    """One line of the data file, parsed as far as possible (``skip_reason`` says why not)."""

    line_number: int
    line: str
    pdb_id: str | None = None
    resolution: str | None = None
    release_year: int | None = None
    neg_log_affinity: Decimal | None = None
    affinity: str | None = None
    reference: str | None = None
    ligand_name: str | None = None
    note: str | None = None
    comp_id: str | None = None
    measurement: Measurement | None = None
    skip_reason: str | None = None

    @property
    def neg_log_mismatch(self) -> bool:
        """Our -log10(molar) differs from PDBbind's column by more than its rounding."""
        if self.measurement is None or self.measurement.neg_log_value is None:
            return False
        if self.neg_log_affinity is None:
            return False
        difference = abs(self.measurement.neg_log_value - float(self.neg_log_affinity))
        return difference > NEG_LOG_TOLERANCE


def _decimal(text: str) -> Decimal | None:
    if not text:
        return None
    try:
        return Decimal(text)
    except InvalidOperation:
        return None


def _year(text: str) -> int | None:
    return int(text) if text.isdigit() else None


def parse_data_line(line: str, line_number: int) -> AffinityRecord:
    """One line of a binding-data file: v2020 (with -logK) or v2020.R1 (without)."""
    stripped = line.rstrip("\r\n")
    left, separator, right = stripped.partition("//")
    fields = left.split()
    if not separator or len(fields) not in (4, 5):
        return AffinityRecord(line_number, stripped, skip_reason=UNPARSED_LINE)
    if len(fields) == 4:
        fields.insert(3, "")
    pdb_id, resolution, year, neg_log, affinity = fields
    match = _REFERENCE.match(right.strip())
    if match is None:
        return AffinityRecord(
            line_number,
            stripped,
            pdb_id=pdb_id.upper(),
            resolution=resolution,
            release_year=_year(year),
            neg_log_affinity=_decimal(neg_log),
            affinity=affinity,
            skip_reason=UNPARSED_LINE,
        )
    comp_id, ligand_reason = parse_ligand(match["ligand"])
    measurement = parse_affinity(affinity)
    return AffinityRecord(
        line_number,
        stripped,
        pdb_id=pdb_id.upper(),
        resolution=resolution,
        release_year=_year(year),
        neg_log_affinity=_decimal(neg_log),
        affinity=affinity,
        reference=match["reference"],
        ligand_name=match["ligand"].strip(),
        note=match["note"].strip() or None,
        comp_id=comp_id,
        measurement=measurement,
        skip_reason=ligand_reason or (UNPARSED_AFFINITY if measurement is None else None),
    )


@dataclass(frozen=True)
class ProteinName:
    pdb_id: str
    release_year: int | None
    uniprot_id: str | None
    protein_name: str | None


def parse_name_line(line: str) -> ProteinName | None:
    """One line of ``INDEX_general_PL_name``; ``None`` if it has no PDB code."""
    fields = line.strip().split(maxsplit=3)
    if len(fields) < 3:
        return None
    pdb_id, year, uniprot = fields[:3]
    name = fields[3].strip() if len(fields) > 3 else None
    return ProteinName(
        pdb_id=pdb_id.upper(),
        release_year=_year(year),
        uniprot_id=None if set(uniprot) == {"-"} else uniprot,
        protein_name=name or None,
    )


def _content(lines: Iterable[str]) -> Iterator[tuple[int, str]]:
    """``(line number, line)`` for every line that is not a comment or blank."""
    for number, line in enumerate(lines, start=1):
        if line.strip() and not line.lstrip().startswith("#"):
            yield number, line


def parse_data_file(lines: Iterable[str]) -> list[AffinityRecord]:
    """All records of a data file; later lines for an already seen PDB code are marked."""
    seen: set[str] = set()
    records = []
    for number, line in _content(lines):
        record = parse_data_line(line, number)
        if record.pdb_id is not None and record.pdb_id in seen:
            record = AffinityRecord(**{**record.__dict__, "skip_reason": DUPLICATE_PDB_ID})
        elif record.pdb_id is not None:
            seen.add(record.pdb_id)
        records.append(record)
    return records


def parse_name_file(lines: Iterable[str]) -> dict[str, ProteinName]:
    """PDB code → protein name record (the first line wins if a code repeats)."""
    names: dict[str, ProteinName] = {}
    for _number, line in _content(lines):
        record = parse_name_line(line)
        if record is not None:
            names.setdefault(record.pdb_id, record)
    return names


def refined_ids(lines: Iterable[str]) -> set[str]:
    """PDB codes of the refined set."""
    records = (parse_data_line(line, number) for number, line in _content(lines))
    return {r.pdb_id for r in records if r.pdb_id}


def file_version(name: str) -> str:
    """``INDEX_general_PL.2020R1.lst`` → ``2020R1``; ``INDEX_general_PL_data.2020`` → ``2020``."""
    suffix = name.split(".", 1)[1] if "." in name else ""
    return suffix.removesuffix(".lst")


@dataclass
class ParseCounts:
    """What parsing found, for ``load_info`` and the terminal."""

    lines: int = 0
    by_reason: dict[str, int] = field(default_factory=dict)
    neg_log_mismatches: int = 0

    @classmethod
    def of(cls, records: Iterable[AffinityRecord]) -> ParseCounts:
        counts = cls()
        for r in records:
            counts.lines += 1
            if r.skip_reason:
                counts.by_reason[r.skip_reason] = counts.by_reason.get(r.skip_reason, 0) + 1
            counts.neg_log_mismatches += r.neg_log_mismatch
        return counts
