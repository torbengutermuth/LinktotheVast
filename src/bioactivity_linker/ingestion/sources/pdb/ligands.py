"""Ligand placements in PDB entries, from the RCSB Data API (GraphQL).

For every entry this records the non-polymer ligand instances (CCD component,
chain and residue position), their neighbouring polymer residues as computed
by RCSB (closest atom pair per residue, within 5 Å), covalent
connections, the "ligand of interest" flag, the label ↔ author chain mapping
of polymer and glycan (branched) chains, and the canonical SEQRES sequence of
each polymer entity, which fills gaps in ``pdb_seqres.txt``. Coordinate files
are not downloaded.

Entries are fetched in batches written as ``ligands/batch_NNNNN.json.gz``.
Batch files are written atomically and skipped when present, so an
interrupted download resumes where it stopped. A batch that fails after
retries is split in halves until the failing entries are isolated.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
from collections.abc import Iterator, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import httpx
from tqdm import tqdm

from bioactivity_linker.ingestion.base import Manifest, atomic_write_bytes, atomic_write_text
from bioactivity_linker.ingestion.http import RetryPolicy, request_with_retry

logger = logging.getLogger(__name__)

ENTRY_IDS_URL = "https://data.rcsb.org/rest/v1/holdings/current/entry_ids"
GRAPHQL_URL = "https://data.rcsb.org/graphql"
LIGANDS_DIR = "ligands"
ENTRY_IDS_FILE = "entry_ids.json"
DEFAULT_BATCH_SIZE = 100

QUERY = """
query ($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    rcsb_entry_info { experimental_method resolution_combined }
    rcsb_accession_info { initial_release_date }
    rcsb_primary_citation { pdbx_database_id_DOI pdbx_database_id_PubMed }
    polymer_entities {
      rcsb_polymer_entity_container_identifiers { entity_id }
      rcsb_polymer_entity { pdbx_description }
      entity_poly { rcsb_entity_polymer_type pdbx_seq_one_letter_code_can }
      rcsb_entity_source_organism { ncbi_taxonomy_id ncbi_scientific_name }
      polymer_entity_instances {
        rcsb_polymer_entity_instance_container_identifiers { asym_id auth_asym_id }
      }
    }
    branched_entities {
      rcsb_branched_entity_container_identifiers { entity_id }
      branched_entity_instances {
        rcsb_branched_entity_instance_container_identifiers { asym_id auth_asym_id }
      }
    }
    nonpolymer_entities {
      rcsb_nonpolymer_entity_container_identifiers { entity_id nonpolymer_comp_id prd_id }
      nonpolymer_entity_instances {
        rcsb_nonpolymer_entity_instance_container_identifiers {
          asym_id auth_asym_id auth_seq_id comp_id
        }
        rcsb_nonpolymer_instance_validation_score { is_subject_of_investigation alt_id }
        rcsb_nonpolymer_struct_conn { connect_type connect_partner { label_asym_id } }
        rcsb_target_neighbors {
          target_asym_id target_entity_id target_auth_seq_id target_seq_id target_comp_id
          target_is_bound atom_id target_atom_id distance
        }
      }
    }
  }
}
"""

#: Identifies the query a batch file was fetched with; batches from another query are stale.
QUERY_SHA256 = hashlib.sha256(QUERY.encode("utf-8")).hexdigest()

#: ``pdb_seqres`` molecule types for RCSB polymer types.
MOL_TYPES = {"Protein": "protein", "DNA": "na", "RNA": "na", "NA-hybrid": "na"}

#: Retries per request; failing batches are additionally split, so keep this modest.
GRAPHQL_RETRY = RetryPolicy(attempts=4, base_delay=2.0, max_delay=30.0)


class GraphQLError(RuntimeError):
    """The GraphQL endpoint returned errors and no data."""


def fetch_entry_ids(client: httpx.Client, *, policy: RetryPolicy | None = None) -> list[str]:
    """All current (released) PDB entry IDs, upper-case and sorted."""
    response = request_with_retry(client, "GET", ENTRY_IDS_URL, policy=policy)
    return sorted({str(i).upper() for i in response.json()})


def query_entries(
    client: httpx.Client, ids: Sequence[str], *, policy: RetryPolicy | None = None
) -> list[dict[str, Any]]:
    """Run :data:`QUERY` for ``ids``; return the non-null entries."""
    response = request_with_retry(
        client,
        "POST",
        GRAPHQL_URL,
        json={"query": QUERY, "variables": {"ids": list(ids)}},
        policy=policy or GRAPHQL_RETRY,
    )
    payload = response.json()
    data = payload.get("data") or {}
    if payload.get("errors"):
        if not data.get("entries"):
            raise GraphQLError(str(payload["errors"])[:500])
        logger.warning("GraphQL returned partial errors: %s", str(payload["errors"])[:300])
    return [entry for entry in data.get("entries") or [] if entry]


def fetch_batch(
    client: httpx.Client, ids: Sequence[str], *, policy: RetryPolicy | None = None
) -> tuple[list[dict[str, Any]], list[str]]:
    """Fetch ``ids``; on failure split recursively. Returns (entries, failed IDs)."""
    try:
        return query_entries(client, ids, policy=policy), []
    except (httpx.HTTPError, GraphQLError, ValueError) as exc:
        if len(ids) == 1:
            logger.error("Giving up on entry %s: %s", ids[0], exc)
            return [], list(ids)
        logger.warning("Batch of %d entries failed (%s); splitting", len(ids), exc)
        mid = len(ids) // 2
        left, left_failed = fetch_batch(client, ids[:mid], policy=policy)
        right, right_failed = fetch_batch(client, ids[mid:], policy=policy)
        return left + right, left_failed + right_failed


def batch_path(directory: Path, index: int) -> Path:
    return directory / f"batch_{index:05d}.json.gz"


def iter_batch_files(release_dir: Path) -> Iterator[Path]:
    yield from sorted((release_dir / LIGANDS_DIR).glob("batch_*.json.gz"))


def read_batch(path: Path) -> dict[str, Any]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


@dataclass
class LigandDownloadSummary:
    n_entries: int
    n_batches: int
    batch_size: int
    missing_ids: list[str] = field(default_factory=list)
    failed_ids: list[str] = field(default_factory=list)
    limited: bool = False

    @property
    def complete(self) -> bool:
        return not self.failed_ids and not self.limited


def _run_batch(
    client: httpx.Client, index: int, ids: list[str], directory: Path, policy: RetryPolicy | None
) -> tuple[list[str], list[str]]:
    entries, failed = fetch_batch(client, ids, policy=policy)
    if failed:
        return [], failed  # no batch file: the whole batch is retried on the next run
    returned = {entry["rcsb_id"].upper() for entry in entries}
    missing = [i for i in ids if i not in returned]
    payload = {"ids": ids, "missing": missing, "entries": entries}
    atomic_write_bytes(
        batch_path(directory, index), gzip.compress(json.dumps(payload).encode("utf-8"))
    )
    return missing, []


def download_ligands(
    client: httpx.Client,
    release_dir: Path,
    manifest: Manifest,
    *,
    batch_size: int = DEFAULT_BATCH_SIZE,
    workers: int = 4,
    limit: int | None = None,
    policy: RetryPolicy | None = None,
    progress: bool = False,
) -> LigandDownloadSummary:
    """Download ligand placement data for every entry in the release's ID snapshot."""
    directory = release_dir / LIGANDS_DIR
    directory.mkdir(parents=True, exist_ok=True)

    ids_path = release_dir / ENTRY_IDS_FILE
    if ids_path.exists():
        entry_ids = json.loads(ids_path.read_text(encoding="utf-8"))
    else:
        entry_ids = fetch_entry_ids(client)
        atomic_write_text(ids_path, json.dumps(entry_ids))
        logger.info("Saved snapshot of %d entry IDs", len(entry_ids))

    previous = manifest.items.get("ligands", {})
    stale = list(iter_batch_files(release_dir))
    if stale and previous.get("query_sha256") != QUERY_SHA256:
        logger.warning("Discarding %d batch files fetched with a different query", len(stale))
        for path in stale:
            path.unlink()
        previous = {}
    stored_size = previous.get("batch_size")
    if stored_size and stored_size != batch_size:
        logger.warning("Keeping batch size %d from the existing download", stored_size)
        batch_size = stored_size
    manifest.record(
        "ligands",
        **{
            **previous,
            "status": "in_progress",
            "batch_size": batch_size,
            "n_entries": len(entry_ids),
            "source_url": GRAPHQL_URL,
            "query_sha256": QUERY_SHA256,
        },
    )

    selected = entry_ids[:limit] if limit else entry_ids
    batches = [selected[i : i + batch_size] for i in range(0, len(selected), batch_size)]
    todo = [(i, b) for i, b in enumerate(batches) if not batch_path(directory, i).exists()]
    logger.info("%d of %d ligand batches to download", len(todo), len(batches))

    failed: list[str] = []
    with (
        ThreadPoolExecutor(max_workers=workers) as pool,
        tqdm(
            total=len(batches),
            initial=len(batches) - len(todo),
            unit="batch",
            desc="ligands",
            disable=not progress,
        ) as bar,
    ):
        futures = [pool.submit(_run_batch, client, i, b, directory, policy) for i, b in todo]
        for future in as_completed(futures):
            _, batch_failed = future.result()
            failed.extend(batch_failed)
            bar.update(1)

    missing = sorted(
        i for path in iter_batch_files(release_dir) for i in read_batch(path)["missing"]
    )
    summary = LigandDownloadSummary(
        n_entries=len(selected),
        n_batches=len(batches),
        batch_size=batch_size,
        missing_ids=missing,
        failed_ids=sorted(failed),
        limited=bool(limit),
    )
    status = "complete" if summary.complete else ("partial" if limit else "incomplete")
    manifest.record(
        "ligands",
        status=status,
        batch_size=batch_size,
        n_entries=len(entry_ids),
        n_selected=len(selected),
        n_batches=len(batches),
        missing_ids=missing,
        failed_ids=summary.failed_ids,
        source_url=GRAPHQL_URL,
        query_sha256=QUERY_SHA256,
    )
    return summary


def is_current(manifest: Manifest) -> bool:
    """Whether the release's ligand data is complete and was fetched with :data:`QUERY`."""
    item = manifest.items.get("ligands", {})
    return manifest.is_done("ligands") and item.get("query_sha256") == QUERY_SHA256


# --- Parsing ---------------------------------------------------------------------------


def _first(items: list[dict[str, Any]] | None) -> dict[str, Any]:
    return (items or [{}])[0] or {}


def entry_rows(entry: dict[str, Any]) -> dict[str, list[dict[str, Any]]]:
    """Flatten one GraphQL entry into rows for the PDB staging tables."""
    entry_id = entry["rcsb_id"].upper()
    info = entry.get("rcsb_entry_info") or {}
    citation = entry.get("rcsb_primary_citation") or {}
    resolutions = [r for r in info.get("resolution_combined") or [] if r is not None]
    rows: dict[str, list[dict[str, Any]]] = {
        "entries": [
            {
                "entry_id": entry_id,
                "experimental_method": info.get("experimental_method"),
                "resolution": min(resolutions) if resolutions else None,
                "initial_release_date": (entry.get("rcsb_accession_info") or {}).get(
                    "initial_release_date"
                ),
                "doi": citation.get("pdbx_database_id_DOI"),
                "pubmed_id": citation.get("pdbx_database_id_PubMed"),
            }
        ],
        "polymer_chains": [],
        "ligand_instances": [],
        "ligand_chain_contacts": [],
        "ligand_neighbor_residues": [],
        "rcsb_chain_sequences": [],
    }

    auth_chain: dict[str, str | None] = {}
    chain_kind: dict[str, str] = {}
    for entity in entry.get("polymer_entities") or []:
        entity_id = (entity.get("rcsb_polymer_entity_container_identifiers") or {}).get("entity_id")
        organisms = entity.get("rcsb_entity_source_organism") or []
        taxa = sorted({str(o["ncbi_taxonomy_id"]) for o in organisms if o.get("ncbi_taxonomy_id")})
        names = sorted(
            {o["ncbi_scientific_name"] for o in organisms if o.get("ncbi_scientific_name")}
        )
        poly = entity.get("entity_poly") or {}
        polymer_type = poly.get("rcsb_entity_polymer_type")
        sequence = "".join((poly.get("pdbx_seq_one_letter_code_can") or "").split())
        description = (entity.get("rcsb_polymer_entity") or {}).get("pdbx_description")
        for instance in entity.get("polymer_entity_instances") or []:
            ids = instance.get("rcsb_polymer_entity_instance_container_identifiers") or {}
            auth_chain[ids.get("asym_id")] = ids.get("auth_asym_id")
            chain_kind[ids.get("asym_id")] = "polymer"
            rows["rcsb_chain_sequences"].append(
                {
                    "entry_id": entry_id,
                    "auth_asym_id": ids.get("auth_asym_id"),
                    "mol_type": MOL_TYPES.get(polymer_type, "other"),
                    "length": len(sequence),
                    "description": description,
                    "sequence": sequence,
                }
            )
            rows["polymer_chains"].append(
                {
                    "entry_id": entry_id,
                    "entity_id": entity_id,
                    "asym_id": ids.get("asym_id"),
                    "auth_asym_id": ids.get("auth_asym_id"),
                    "polymer_type": polymer_type,
                    "taxonomy_ids": ";".join(taxa) or None,
                    "organisms": ";".join(names) or None,
                }
            )

    for entity in entry.get("branched_entities") or []:
        for instance in entity.get("branched_entity_instances") or []:
            ids = instance.get("rcsb_branched_entity_instance_container_identifiers") or {}
            auth_chain[ids.get("asym_id")] = ids.get("auth_asym_id")
            chain_kind[ids.get("asym_id")] = "branched"

    for entity in entry.get("nonpolymer_entities") or []:
        entity_ids = entity.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        for instance in entity.get("nonpolymer_entity_instances") or []:
            ids = instance.get("rcsb_nonpolymer_entity_instance_container_identifiers") or {}
            asym_id = ids.get("asym_id")
            scores = instance.get("rcsb_nonpolymer_instance_validation_score") or []
            flags = {s.get("is_subject_of_investigation") for s in scores if s}
            loi = True if "Y" in flags else (False if "N" in flags else None)
            conns = instance.get("rcsb_nonpolymer_struct_conn") or []
            covalent_partners = sorted(
                {
                    (c.get("connect_partner") or {}).get("label_asym_id")
                    for c in conns
                    if c.get("connect_type") == "covalent bond"
                }
                - {None}
            )
            neighbors = instance.get("rcsb_target_neighbors") or []
            rows["ligand_instances"].append(
                {
                    "entry_id": entry_id,
                    "entity_id": entity_ids.get("entity_id"),
                    "asym_id": asym_id,
                    "auth_asym_id": ids.get("auth_asym_id"),
                    "auth_seq_id": ids.get("auth_seq_id"),
                    "resid_chain": f"{ids.get('auth_seq_id')}_{ids.get('auth_asym_id')}",
                    "comp_id": ids.get("comp_id") or entity_ids.get("nonpolymer_comp_id"),
                    "prd_id": entity_ids.get("prd_id"),
                    "is_subject_of_investigation": loi,
                    "is_covalent_to_polymer": any(
                        chain_kind.get(p) == "polymer" for p in covalent_partners
                    ),
                    "covalent_partner_asym_ids": ",".join(covalent_partners) or None,
                    "n_neighbor_residues": len(neighbors),
                }
            )
            contacts: dict[str, dict[str, Any]] = {}
            for n in neighbors:
                target = n.get("target_asym_id")
                rows["ligand_neighbor_residues"].append(
                    {
                        "entry_id": entry_id,
                        "ligand_asym_id": asym_id,
                        "target_asym_id": target,
                        "target_entity_id": n.get("target_entity_id"),
                        "target_auth_seq_id": n.get("target_auth_seq_id"),
                        "target_seq_id": n.get("target_seq_id"),
                        "target_comp_id": n.get("target_comp_id"),
                        "ligand_atom_id": n.get("atom_id"),
                        "target_atom_id": n.get("target_atom_id"),
                        "distance": n.get("distance"),
                        "target_is_bound": n.get("target_is_bound"),
                    }
                )
                contact = contacts.setdefault(
                    target,
                    {
                        "entry_id": entry_id,
                        "ligand_asym_id": asym_id,
                        "target_asym_id": target,
                        "target_auth_asym_id": auth_chain.get(target),
                        "target_kind": chain_kind.get(target),
                        "target_entity_id": n.get("target_entity_id"),
                        "min_distance": n.get("distance"),
                        "n_residues": 0,
                    },
                )
                contact["n_residues"] += 1
                distance = n.get("distance")
                if distance is not None and (
                    contact["min_distance"] is None or distance < contact["min_distance"]
                ):
                    contact["min_distance"] = distance
            rows["ligand_chain_contacts"].extend(contacts.values())
    return rows
