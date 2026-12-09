"""Parse BindingDB's ``BindingDB_All.tsv`` and normalize its measurements the ChEMBL way.

Pure functions over lines of text, so every rule is unit tested (decision D18).

**Layout** (checked on release 202612): one header line, then one line per
*reactant set* (ligand + target + the measurements of one curated record),
tab separated. 40 leading columns (ligand, target name, the six measurement
columns, conditions, curation source, citation, cross references) are
followed by the number of protein chains and 50 blocks of 12 columns, one per
chain (``BindingDB Target Chain Sequence <n>``, its PDB IDs, and UniProt
names and IDs). Columns are found by their header names, not positions.

**Measurements:** ``Ki (nM)``, ``IC50 (nM)``, ``Kd (nM)``, ``EC50 (nM)``,
``koff (s-1)``, ``kon (M-1-s-1)``; a value is a number with an optional
``<`` or ``>`` (rarely ``> 1000`` with a space). Each filled column becomes
one measurement in ChEMBL's ``activities`` fields: ``standard_*`` in nM (s-1,
M-1.s-1 for the rates) with ChEMBL 37's unit and endpoint identifiers, and
``pchembl_value`` = -log10(molar) rounded to two decimals for ``=`` on the
four nM types (ChEMBL's rule). A value that isn't exactly understood is kept
unparsed (``relation`` and ``value`` empty, ``skip_reason`` set).

**Chains:** a sequence is upper-cased (a few are written in lower case) and
whitespace is removed. Sequences with anything but letters (stray digits and
punctuation in a handful of chains) are invalid, and the whole row is skipped
rather than guessed at.

**Stereo of the ligand SMILES:** BindingDB writes ChemAxon CXSMILES. Stereo is
read as absolute, also with the flag ``|r|`` (all stereocentres relative): in
BindingDB the drawn configuration matches the name's CIP label as often with
it as without it (``molecules.registration.CXSMILES``, D18). The SMILES is
stored as given, flag included.
"""

from __future__ import annotations

import hashlib
import math
import re
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation

#: The data file inside ``BindingDB_All_<release>_tsv.zip``.
DATA_FILE = "BindingDB_All.tsv"
#: The curation source of the rows BindingDB imported from ChEMBL (left out of the build).
CHEMBL_SOURCE = "ChEMBL"

# Header names of the columns we read.
REACTANT_SET_ID = "BindingDB Reactant_set_id"
SMILES = "Ligand SMILES"
INCHI = "Ligand InChI"
INCHIKEY = "Ligand InChI Key"
MONOMER_ID = "BindingDB MonomerID"
LIGAND_NAME = "BindingDB Ligand Name"
TARGET_NAME = "Target Name"
ORGANISM = "Target Source Organism According to Curator or DataSource"
PH = "pH"
TEMPERATURE = "Temp (C)"
DATA_SOURCE = "Curation/DataSource"
ARTICLE_DOI = "Article DOI"
ENTRY_DOI = "BindingDB Entry DOI"
PMID = "PMID"
PUBCHEM_AID = "PubChem AID"
PATENT = "Patent Number"
AUTHORS = "Authors"
PUBLICATION_DATE = "Date of publication"
DATE_IN_BINDINGDB = "Date in BindingDB"
INSTITUTION = "Institution"
LIGAND_HET_ID = "Ligand HET ID in PDB"
COMPLEX_PDB_IDS = "PDB ID(s) for Ligand-Target Complex"
PUBCHEM_CID = "PubChem CID"
CHEBI_ID = "ChEBI ID of Ligand"
CHEMBL_ID = "ChEMBL ID of Ligand"
DRUGBANK_ID = "DrugBank ID of Ligand"
N_CHAINS = "Number of Protein Chains in Target (>1 implies a multichain complex)"
CHAIN_SEQUENCE = "BindingDB Target Chain Sequence {n}"
CHAIN_PDB_IDS = "PDB ID(s) of Target Chain {n}"
CHAIN_SWISSPROT_NAME = "UniProt (SwissProt) Recommended Name of Target Chain {n}"
CHAIN_SWISSPROT_ENTRY = "UniProt (SwissProt) Entry Name of Target Chain {n}"
CHAIN_SWISSPROT_ID = "UniProt (SwissProt) Primary ID of Target Chain {n}"
CHAIN_TREMBL_NAME = "UniProt (TrEMBL) Submitted Name of Target Chain {n}"
CHAIN_TREMBL_ENTRY = "UniProt (TrEMBL) Entry Name of Target Chain {n}"
CHAIN_TREMBL_ID = "UniProt (TrEMBL) Primary ID of Target Chain {n}"
REQUIRED = (REACTANT_SET_ID, SMILES, MONOMER_ID, TARGET_NAME, DATA_SOURCE, N_CHAINS)

# Row skip reasons recorded while parsing (more are added by the build, D18).
NO_SMILES = "no_smiles"
NO_SEQUENCE = "no_sequence"
INVALID_SEQUENCE = "invalid_sequence"
NO_MEASUREMENT = "no_measurement"
UNPARSED_LINE = "unparsed_line"
# Measurement skip reason.
UNPARSED_VALUE = "unparsed_value"


@dataclass(frozen=True)
class MeasurementKind:
    """One measurement column and how ChEMBL writes that measurement."""

    column: str
    type: str
    units: str
    standard_units: str
    bao_endpoint: str
    uo_units: str | None = None
    qudt_units: str | None = None
    #: ChEMBL computes pChEMBL only for these (nM) types.
    has_pchembl: bool = False


#: ChEMBL's identifiers checked against ChEMBL 37's ``activities`` (most frequent spelling;
#: ChEMBL writes rates as ``koff``/``k_off`` and ``kon``/``k_on`` with several units).
_NM = {
    "units": "nM",
    "standard_units": "nM",
    "uo_units": "UO_0000065",
    "qudt_units": "http://www.openphacts.org/units/Nanomolar",
    "has_pchembl": True,
}
MEASUREMENT_KINDS = (
    MeasurementKind("Ki (nM)", "Ki", bao_endpoint="BAO_0000192", **_NM),
    MeasurementKind("IC50 (nM)", "IC50", bao_endpoint="BAO_0000190", **_NM),
    MeasurementKind("Kd (nM)", "Kd", bao_endpoint="BAO_0000034", **_NM),
    MeasurementKind("EC50 (nM)", "EC50", bao_endpoint="BAO_0000188", **_NM),
    MeasurementKind("koff (s-1)", "koff", "s-1", "s-1", "BAO_0000479"),
    MeasurementKind("kon (M-1-s-1)", "kon", "M-1-s-1", "M-1.s-1", "BAO_0000480"),
)

_VALUE = re.compile(r"^(?P<relation>[<>]?)\s*(?P<value>[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)$")
_SEQUENCE = re.compile(r"^[A-Z]+$")
_WHITESPACE = re.compile(r"\s+")
_MUTATION = re.compile(
    r"(?<![A-Za-z0-9])[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY*](?![A-Za-z0-9])"
)
_DATE = re.compile(r"^(\d{1,2})/(\d{1,2})/(\d{4})$")
_TEMPERATURE = re.compile(r"^(-?[0-9]*\.?[0-9]+)\s*C$")


@dataclass(frozen=True)
class Measurement:
    """One BindingDB measurement as published and standardized (ChEMBL's ``activities``)."""

    type: str
    text: str
    relation: str | None = None
    value: Decimal | None = None
    units: str | None = None
    standard_type: str | None = None
    standard_relation: str | None = None
    standard_value: Decimal | None = None
    standard_units: str | None = None
    pchembl_value: Decimal | None = None
    uo_units: str | None = None
    qudt_units: str | None = None
    bao_endpoint: str | None = None
    skip_reason: str | None = None

    @property
    def parsed(self) -> bool:
        return self.skip_reason is None


def parse_value(kind: MeasurementKind, text: str) -> Measurement:
    """``>10000`` in column ``Ki (nM)`` → :class:`Measurement`; unparsed if not understood."""
    match = _VALUE.match(text.strip())
    if match is None:
        return Measurement(kind.type, text, skip_reason=UNPARSED_VALUE)
    try:
        value = Decimal(match["value"])
    except InvalidOperation:  # pragma: no cover - the pattern only admits numbers
        return Measurement(kind.type, text, skip_reason=UNPARSED_VALUE)
    relation = match["relation"] or "="
    pchembl = None
    if kind.has_pchembl and relation == "=" and value > 0:
        pchembl = Decimal(f"{-math.log10(value * Decimal('1e-9')):.2f}")
    return Measurement(
        type=kind.type,
        text=text,
        relation=relation,
        value=value,
        units=kind.units,
        standard_type=kind.type,
        standard_relation=relation,
        standard_value=value,
        standard_units=kind.standard_units,
        pchembl_value=pchembl,
        uo_units=kind.uo_units,
        qudt_units=kind.qudt_units,
        bao_endpoint=kind.bao_endpoint,
    )


def clean_sequence(text: str) -> str | None:
    """Upper case without whitespace; ``None`` if anything but letters remains."""
    sequence = _WHITESPACE.sub("", text).upper()
    return sequence if _SEQUENCE.match(sequence) else None


def sequence_md5(sequence: str) -> str:
    return hashlib.md5(sequence.encode("ascii"), usedforsecurity=False).hexdigest()


def sequence_set_md5(md5s: Iterable[str]) -> str:
    """MD5 of the sorted distinct sequence MD5s, as ``structure_targets.sequence_set_md5``."""
    joined = ",".join(sorted(set(md5s)))
    return hashlib.md5(joined.encode("ascii"), usedforsecurity=False).hexdigest()


def named_mutations(target_name: str) -> str | None:
    """The point mutations a target name lists (``Kinase [T315I,E255K]`` → ``T315I,E255K``).

    Only a record of what the name says: BindingDB's sequence does not always
    carry them (D18).
    """
    found = []
    for bracket in re.findall(r"\[([^\]]*)\]", target_name):
        found.extend(m for m in _MUTATION.findall(bracket) if m not in found)
    return ",".join(found) or None


def parse_date(text: str) -> str | None:
    """``2/9/1994`` (m/d/yyyy) → ``1994-02-09``; ``None`` if empty or not a date."""
    match = _DATE.match(text.strip())
    if match is None:
        return None
    month, day, year = (int(g) for g in match.groups())
    if not (1 <= month <= 12 and 1 <= day <= 31):
        return None
    return f"{year:04d}-{month:02d}-{day:02d}"


def parse_decimal(text: str) -> Decimal | None:
    try:
        return Decimal(text.strip()) if text.strip() else None
    except InvalidOperation:
        return None


def parse_temperature(text: str) -> Decimal | None:
    """``30.00 C`` → 30.00."""
    match = _TEMPERATURE.match(text.strip())
    return Decimal(match.group(1)) if match else None


def parse_int(text: str) -> int | None:
    text = text.strip()
    return int(text) if text.isdigit() else None


@dataclass(frozen=True)
class Chain:
    """One protein chain of a BindingDB target."""

    number: int
    #: As written in the file (for the record), and cleaned (``None`` if invalid).
    raw_sequence: str
    sequence: str | None
    pdb_ids: str | None = None
    swissprot_name: str | None = None
    swissprot_entry: str | None = None
    swissprot_id: str | None = None
    trembl_name: str | None = None
    trembl_entry: str | None = None
    trembl_id: str | None = None

    @property
    def sequence_md5(self) -> str | None:
        return sequence_md5(self.sequence) if self.sequence else None

    @property
    def accession(self) -> str | None:
        return self.swissprot_id or self.trembl_id


@dataclass
class ReactantSet:
    """One data line: ligand, target chains, measurements, curation and citation."""

    line_number: int
    reactant_set_id: int | None = None
    fields: dict[str, str] = field(default_factory=dict)
    measurements: list[Measurement] = field(default_factory=list)
    chains: list[Chain] = field(default_factory=list)
    skip_reason: str | None = None

    def get(self, name: str) -> str | None:
        value = self.fields.get(name, "").strip()
        return value or None

    @property
    def data_source(self) -> str | None:
        return self.get(DATA_SOURCE)

    @property
    def from_chembl(self) -> bool:
        return self.data_source == CHEMBL_SOURCE

    @property
    def sequence_set_md5(self) -> str | None:
        md5s = [c.sequence_md5 for c in self.chains]
        if not md5s or None in md5s:
            return None
        return sequence_set_md5(m for m in md5s if m)

    @property
    def n_distinct_sequences(self) -> int:
        return len({c.sequence for c in self.chains if c.sequence})


class HeaderError(ValueError):
    """The header lacks columns we need: the file format changed."""


@dataclass(frozen=True)
class Header:
    """Column positions by name, and the number of chain blocks."""

    columns: dict[str, int]
    n_chain_blocks: int

    @classmethod
    def parse(cls, line: str) -> Header:
        names = line.rstrip("\r\n").split("\t")
        columns: dict[str, int] = {}
        for i, name in enumerate(names):
            columns.setdefault(name.strip(), i)
        missing = [
            n for n in (*REQUIRED, *(k.column for k in MEASUREMENT_KINDS)) if n not in columns
        ]
        if missing:
            raise HeaderError(f"BindingDB TSV header lacks {missing}")
        n = 0
        while CHAIN_SEQUENCE.format(n=n + 1) in columns:
            n += 1
        if n == 0:
            raise HeaderError("BindingDB TSV header has no chain sequence columns")
        return cls(columns, n)


#: Leading fields kept by name (everything the staging table stores).
FIELDS = (
    REACTANT_SET_ID, SMILES, INCHI, INCHIKEY, MONOMER_ID, LIGAND_NAME, TARGET_NAME, ORGANISM,
    PH, TEMPERATURE, DATA_SOURCE, ARTICLE_DOI, ENTRY_DOI, PMID, PUBCHEM_AID, PATENT, AUTHORS,
    PUBLICATION_DATE, DATE_IN_BINDINGDB, INSTITUTION, LIGAND_HET_ID, COMPLEX_PDB_IDS,
    PUBCHEM_CID, CHEBI_ID, CHEMBL_ID, DRUGBANK_ID, N_CHAINS,
    *(k.column for k in MEASUREMENT_KINDS),
)  # fmt: skip


def _chain(values: Sequence[str], columns: dict[str, int], n: int) -> Chain | None:
    def get(template: str) -> str | None:
        i = columns.get(template.format(n=n))
        value = values[i].strip() if i is not None and i < len(values) else ""
        return value or None

    raw = get(CHAIN_SEQUENCE)
    if raw is None:
        return None
    return Chain(
        number=n,
        raw_sequence=raw,
        sequence=clean_sequence(raw),
        pdb_ids=get(CHAIN_PDB_IDS),
        swissprot_name=get(CHAIN_SWISSPROT_NAME),
        swissprot_entry=get(CHAIN_SWISSPROT_ENTRY),
        swissprot_id=get(CHAIN_SWISSPROT_ID),
        trembl_name=get(CHAIN_TREMBL_NAME),
        trembl_entry=get(CHAIN_TREMBL_ENTRY),
        trembl_id=get(CHAIN_TREMBL_ID),
    )


def parse_line(line: str, header: Header, line_number: int) -> ReactantSet:
    """One data line → :class:`ReactantSet` (``skip_reason`` set if it can't be used)."""
    values = line.rstrip("\r\n").split("\t")
    row = ReactantSet(line_number)
    columns = header.columns
    if len(values) <= max(columns[n] for n in REQUIRED):
        row.skip_reason = UNPARSED_LINE
        return row
    row.fields = {
        name: values[columns[name]] for name in FIELDS if columns.get(name, 1 << 30) < len(values)
    }
    row.reactant_set_id = parse_int(row.fields[REACTANT_SET_ID])
    if row.reactant_set_id is None or parse_int(row.fields[MONOMER_ID]) is None:
        row.skip_reason = UNPARSED_LINE
        return row
    for kind in MEASUREMENT_KINDS:
        text = row.fields.get(kind.column, "").strip()
        if text:
            row.measurements.append(parse_value(kind, text))
    for n in range(1, header.n_chain_blocks + 1):
        chain = _chain(values, columns, n)
        if chain is not None:
            row.chains.append(chain)
    if not row.get(SMILES):
        row.skip_reason = NO_SMILES
    elif not row.chains:
        row.skip_reason = NO_SEQUENCE
    elif any(c.sequence is None for c in row.chains):
        row.skip_reason = INVALID_SEQUENCE
    elif not any(m.parsed for m in row.measurements):
        row.skip_reason = NO_MEASUREMENT
    return row


def parse_lines(lines: Iterable[str]) -> Iterator[ReactantSet]:
    """The data lines of a TSV (the first line is the header)."""
    it = iter(lines)
    try:
        first = next(it)
    except StopIteration:
        raise HeaderError("empty BindingDB TSV") from None
    header = Header.parse(first)
    for number, line in enumerate(it, start=2):
        if line.strip():
            yield parse_line(line, header, number)
