"""Download the UniProt sequences of the accessions annotated to the public targets (D21).

The accessions come from a database's ``ids.public_target_accessions`` (filled by the
builds), so this download follows a build: ``download uniprot`` fetches only accessions
that the release directory doesn't hold yet, and ``load uniprot`` loads them.

Files live in ``DATA_DIR/uniprot/<UniProt release>/`` (the API's ``X-UniProt-Release``,
e.g. ``2026_04``): one TSV per batch of requested accessions (``batches/<hash>.tsv``,
written atomically, recorded in the manifest), so an interrupted run resumes with the next
batch. A run that sees another UniProt release than the directory's stops: the next run
starts the new release's directory.

How an accession is resolved (column ``resolved``):

- ``current``: an entry (or isoform, ``P00519-2``) of the current release, from the
  ``/uniprotkb/accessions`` endpoint (up to 500 per request).
- ``secondary``: a secondary accession, merged into another entry. That endpoint leaves
  such accessions out; their own URL redirects to the entry, whose sequence is stored
  (``accession`` is the entry's).
- ``deleted``: an inactive entry; its last sequence comes from UniParc (``uniparc_id``),
  without a sequence version.
- ``demerged``: split into several entries (``note`` lists them); no sequence.
- ``not_found``: UniProt doesn't know it. ``invalid``: not shaped like an accession
  (never requested).

The pure parts (accession check, TSV and redirect parsing, batch files) are tested
offline; HTTP goes through :mod:`linktothevast.ingestion.http` with an injectable client.
"""

from __future__ import annotations

import csv
import hashlib
import io
import logging
import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import httpx

from linktothevast.ingestion.base import (
    MANIFEST_NAME,
    Manifest,
    atomic_write_text,
    utc_now,
)
from linktothevast.ingestion.http import (
    DownloadError,
    RetryPolicy,
    make_client,
    request_with_retry,
)

logger = logging.getLogger(__name__)

SOURCE = "uniprot"
BASE_URL = "https://rest.uniprot.org"
RELEASE_HEADER = "X-UniProt-Release"
BATCH_SIZE = 500
#: UniProtKB fields of a sequence record (the TSV column labels follow in ENTRY_LABELS).
ENTRY_FIELDS = (
    "accession",
    "id",
    "reviewed",
    "protein_name",
    "gene_primary",
    "organism_id",
    "sequence_version",
    "sequence",
)
ENTRY_LABELS = {
    "Entry": "accession",
    "Entry Name": "entry_name",
    "Reviewed": "reviewed",
    "Protein names": "protein_name",
    "Gene Names (primary)": "gene",
    "Organism (ID)": "organism_id",
    "Sequence version": "sequence_version",
    "Sequence": "sequence",
}
#: Columns of a batch file, in order.
COLUMNS = (
    "requested_accession",
    "resolved",
    "accession",
    "entry_name",
    "reviewed",
    "protein_name",
    "gene",
    "organism_id",
    "sequence_version",
    "uniparc_id",
    "note",
    "sequence",
)
RESOLVED = ("current", "secondary", "deleted", "demerged", "not_found", "invalid")
#: UniProt's accession format (https://www.uniprot.org/help/accession_numbers), with an
#: optional isoform suffix.
ACCESSION = re.compile(
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?"
)
_LOCATION = re.compile(r"/uniprotkb/([A-Z0-9-]+?)(?:\.[a-z]+)?(?:\?|$)")


class UniprotFilesError(RuntimeError):
    """No (complete) UniProt download where one is needed."""


def is_accession(value: str) -> bool:
    return ACCESSION.fullmatch(value) is not None


def batch_name(accessions: Sequence[str]) -> str:
    """A stable name for a batch: the hash of its sorted accessions."""
    return hashlib.sha256("\n".join(sorted(accessions)).encode()).hexdigest()[:16]


def parse_entries(text: str) -> dict[str, dict[str, Any]]:
    """UniProtKB TSV (fields :data:`ENTRY_FIELDS`) -> record per accession."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t", quoting=csv.QUOTE_NONE)
    records = {}
    for row in reader:
        record = {ENTRY_LABELS[k]: (v or None) for k, v in row.items() if k in ENTRY_LABELS}
        if record.get("reviewed") is not None:
            record["reviewed"] = record["reviewed"] == "reviewed"
        records[record["accession"]] = record
    return records


def parse_uniparc(text: str) -> dict[str, str]:
    """UniParc TSV (fields ``upi,sequence``) -> sequence per UniParc ID."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t", quoting=csv.QUOTE_NONE)
    return {row["Entry"]: row["Sequence"] for row in reader}


def redirect_target(location: str) -> str | None:
    """The accession a secondary accession's URL redirects to (``/uniprotkb/P00519?from=``)."""
    match = _LOCATION.search(location)
    return match.group(1) if match else None


@dataclass(frozen=True)
class Lookup:
    """What a single accession's URL said about an accession the batch endpoint left out."""

    resolved: str
    target: str | None = None  # secondary: the entry it was merged into
    uniparc_id: str | None = None  # deleted: its last sequence
    note: str | None = None


def parse_lookup(status: int, location: str | None, body: dict[str, Any] | None) -> Lookup:
    """Classify the answer of ``GET /uniprotkb/<accession>.json`` (redirects not followed)."""
    if status in (301, 302, 303, 307, 308):
        target = redirect_target(location or "")
        return Lookup("secondary", target=target) if target else Lookup("not_found")
    if status != 200 or not body:
        return Lookup("not_found")
    reason = body.get("inactiveReason") or {}
    kind = reason.get("inactiveReasonType")
    uniparc = (body.get("extraAttributes") or {}).get("uniParcId")
    targets = reason.get("mergeDemergeTo") or []
    if body.get("entryType") != "Inactive":
        # Active under its own accession but not returned by the batch: fetch it again.
        return Lookup("secondary", target=body.get("primaryAccession"))
    if kind == "MERGED" and len(targets) == 1:
        return Lookup("secondary", target=targets[0])
    if kind == "DELETED":
        return Lookup("deleted", uniparc_id=uniparc, note=reason.get("deletedReason"))
    if kind in ("DEMERGED", "MERGED"):
        return Lookup("demerged", note=" ".join(targets) or None)
    return Lookup("not_found", note=kind)


def write_batch(path: Path, rows: Iterable[dict[str, Any]]) -> int:
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    n = 0
    for row in rows:
        writer.writerow(["" if row.get(c) is None else _cell(row.get(c)) for c in COLUMNS])
        n += 1
    atomic_write_text(path, buffer.getvalue())
    return n


def _cell(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value).replace("\t", " ").replace("\n", " ")


def read_batch(path: Path) -> list[dict[str, str | None]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [{k: (v if v != "" else None) for k, v in row.items()} for row in reader]


@dataclass
class UniprotDownload:
    release: str
    directory: Path
    requested: int = 0
    fetched: int = 0  # accessions fetched in this run
    batches: int = 0  # batch files written in this run
    by_resolved: dict[str, int] = field(default_factory=dict)


class _Release:
    """The UniProt release of every response must be the directory's."""

    def __init__(self) -> None:
        self.value: str | None = None

    def check(self, response: httpx.Response) -> None:
        release = response.headers.get(RELEASE_HEADER)
        if not release:
            return
        if self.value is None:
            self.value = release
        elif release != self.value:
            raise DownloadError(
                f"UniProt changed from release {self.value} to {release} during the "
                "download; run `download uniprot` again to fetch the new release"
            )


class _Api:
    def __init__(self, client: httpx.Client, policy: RetryPolicy | None) -> None:
        self.client = client
        self.policy = policy
        self.release = _Release()

    def _get(self, path: str, **params: str) -> httpx.Response:
        response = request_with_retry(
            self.client, "GET", f"{BASE_URL}{path}", policy=self.policy, params=params
        )
        self.release.check(response)
        return response

    def probe(self) -> str:
        """The current UniProt release."""
        self._get("/uniprotkb/accessions", accessions="P00519", format="tsv", fields="accession")
        if self.release.value is None:
            raise DownloadError(f"UniProt sent no {RELEASE_HEADER} header")
        return self.release.value

    def entries(self, accessions: Sequence[str]) -> dict[str, dict[str, Any]]:
        if not accessions:
            return {}
        response = self._get(
            "/uniprotkb/accessions",
            accessions=",".join(accessions),
            format="tsv",
            fields=",".join(ENTRY_FIELDS),
        )
        return parse_entries(response.text)

    def uniparc(self, upis: Sequence[str]) -> dict[str, str]:
        if not upis:
            return {}
        response = self._get(
            "/uniparc/upis", upis=",".join(upis), format="tsv", fields="upi,sequence"
        )
        return parse_uniparc(response.text)

    def lookup(self, accession: str) -> Lookup:
        url = f"{BASE_URL}/uniprotkb/{accession}.json"
        try:
            response = request_with_retry(
                self.client,
                "GET",
                url,
                policy=self.policy,
                params={"fields": "accession"},
                follow_redirects=False,
            )
        except httpx.HTTPStatusError as exc:
            status = exc.response.status_code
            if status in (301, 302, 303, 307, 308):
                return parse_lookup(status, exc.response.headers.get("Location"), None)
            if status in (400, 404, 410):
                return Lookup("not_found")
            raise
        self.release.check(response)
        return parse_lookup(response.status_code, None, response.json())


def resolve_batch(api: _Api, accessions: Sequence[str]) -> list[dict[str, Any]]:
    """Rows for one batch: every requested accession exactly once."""
    rows: list[dict[str, Any]] = []
    valid = [a for a in accessions if is_accession(a)]
    rows += [
        {"requested_accession": a, "resolved": "invalid"} for a in accessions if a not in valid
    ]
    found = api.entries(valid)
    rows += [
        {"requested_accession": a, "resolved": "current", **found[a]} for a in valid if a in found
    ]
    lookups = {a: api.lookup(a) for a in valid if a not in found}
    targets = sorted({x.target for x in lookups.values() if x.target} - set(found))
    merged = {**found, **api.entries(targets)}
    sequences = api.uniparc(sorted({x.uniparc_id for x in lookups.values() if x.uniparc_id}))
    for accession, x in lookups.items():
        row: dict[str, Any] = {"requested_accession": accession, "note": x.note}
        if x.resolved == "secondary" and x.target in merged:
            row |= {**merged[x.target], "resolved": "secondary"}
        elif x.resolved == "secondary":
            row |= {"resolved": "not_found", "note": f"redirects to {x.target}"}
        elif x.resolved == "deleted":
            row |= {
                "resolved": "deleted",
                "accession": accession,
                "uniparc_id": x.uniparc_id,
                "sequence": sequences.get(x.uniparc_id or ""),
            }
        else:
            row |= {"resolved": x.resolved}
        rows.append(row)
    return rows


def fetched_accessions(manifest: Manifest, directory: Path) -> set[str]:
    """Accessions already answered by a completed batch of ``directory``."""
    done: set[str] = set()
    for name, item in manifest.items.items():
        if name.startswith("batch:") and manifest.is_done(name):
            done.update(r["requested_accession"] for r in read_batch(directory / item["file"]))
    return done


def download_uniprot(
    data_dir: Path,
    accessions: Iterable[str],
    *,
    batch_size: int = BATCH_SIZE,
    client: httpx.Client | None = None,
    policy: RetryPolicy | None = None,
    progress: Callable[[int, int], None] | None = None,
) -> UniprotDownload:
    """Fetch every accession of ``accessions`` that the current release's directory lacks."""
    wanted = sorted({a.strip() for a in accessions if a and a.strip()})
    own_client = client is None
    client = client or make_client()
    try:
        api = _Api(client, policy)
        release = api.probe()
        directory = data_dir / SOURCE / release
        manifest = Manifest.load_or_create(directory, source=SOURCE, release=release)
        done = fetched_accessions(manifest, directory)
        pending = [a for a in wanted if a not in done]
        result = UniprotDownload(release, directory, requested=len(wanted))
        logger.info(
            "UniProt %s: %d accessions requested, %d already fetched, %d to fetch",
            release,
            len(wanted),
            len(wanted) - len(pending),
            len(pending),
        )
        if pending:
            manifest.mark_complete(False)
        for start in range(0, len(pending), batch_size):
            batch = pending[start : start + batch_size]
            name = batch_name(batch)
            rows = resolve_batch(api, batch)
            file = f"batches/{name}.tsv"
            write_batch(directory / file, rows)
            counts: dict[str, int] = {}
            for row in rows:
                counts[row["resolved"]] = counts.get(row["resolved"], 0) + 1
                result.by_resolved[row["resolved"]] = result.by_resolved.get(row["resolved"], 0) + 1
            manifest.record(
                f"batch:{name}",
                status="complete",
                file=file,
                accessions=len(batch),
                resolved=counts,
                sha256=hashlib.sha256((directory / file).read_bytes()).hexdigest(),
            )
            result.fetched += len(batch)
            result.batches += 1
            if progress:
                progress(result.fetched, len(pending))
        manifest.data["accessions"] = len(set(wanted) | done)
        manifest.data["updated"] = utc_now()
        manifest.mark_complete(True)
        return result
    finally:
        if own_client:
            client.close()


def latest_release(data_dir: Path) -> str:
    """The newest UniProt release with a complete download in ``DATA_DIR/uniprot``."""
    complete = [
        p.name
        for p in (data_dir / SOURCE).glob("*")
        if (p / MANIFEST_NAME).exists()
        and Manifest.load_or_create(p, source=SOURCE, release=p.name).complete
    ]
    if not complete:
        raise UniprotFilesError("No UniProt sequences downloaded; run `download uniprot`")
    return max(complete)


def batch_files(release_dir: Path) -> list[Path]:
    """The completed batch files of a release, in manifest order."""
    if not (release_dir / MANIFEST_NAME).exists():
        raise UniprotFilesError(
            f"UniProt {release_dir.name} is not downloaded; run `download uniprot`"
        )
    manifest = Manifest.load_or_create(release_dir, source=SOURCE, release=release_dir.name)
    if not manifest.complete:
        raise UniprotFilesError(
            f"UniProt {release_dir.name} is not completely downloaded; run `download uniprot`"
        )
    return [
        release_dir / item["file"]
        for name, item in manifest.items.items()
        if name.startswith("batch:") and manifest.is_done(name)
    ]
