"""Link structure entries to activity entries, per ligand copy (decision D4).

``bioactivity-linker link entries`` fills ``derived.entry_links`` (the links
only) and ``derived.entry_link_details`` (one lookup row per link). A ligand
copy of a structure entry and an activity entry are linked when

1. their molecules are linked (``derived.molecule_links``, any type), and
2. a sequence pair that passes the identity rule (``sequence_matches.is_linked``,
   set by ``link targets``) joins a protein chain **the ligand copy touches**
   (``pdb_staging.ligand_chain_contacts``, RCSB's ~5 Å neighbours) to a
   sequence of the activity's target. A target link through a chain the
   ligand does not touch (a nanobody, a fusion partner, another protein of
   the entry) is discarded.

Each ligand copy gets its own links, because the residues around two copies
can differ (decided 2026-12-03). For every (ligand copy, activity target),
the binding site is compared with the target's sequences
(``sequences/sites.py``): on every touched chain with a linked sequence, its
best linked activity sequence (by bit score) and the best alignment's
``btop`` classify each binding-site residue as identical, substituted, gap,
or unaligned. That comparison does not depend on the molecules, so it is
computed once per (copy, target) and shared by all links through it.

When several chains are compared (a ligand between the subunits of a complex
target), the distinct sequence pairs are merged into one identity, coverage,
and bit score (``sequences/merge.py``), and the link records how complete the
match is on both sides: structure sequences used of the entry's, activity
sequences used of the target's, and ``site_coverage``, the share of the
binding site's protein residues the target accounts for (decided 2026-12-03).

Order of the link commands: ``link molecules`` → ``link sequences`` →
``link targets`` → ``link entries``. Each of the first three empties the
entry links, which would otherwise describe stale links.
"""

from __future__ import annotations

import json
import logging
import time
from collections.abc import Iterator
from dataclasses import dataclass, field

from sqlalchemy import Connection, text

from bioactivity_linker.db.engine import CORE_SCHEMA, DERIVED_SCHEMA, make_engine
from bioactivity_linker.ingestion.entries import copy_rows
from bioactivity_linker.linking.sides import MUST_MATCH, LinkError, require_matching_builds
from bioactivity_linker.sequences.merge import PairMatch, merge_matches
from bioactivity_linker.sequences.search import record_run_info
from bioactivity_linker.sequences.sites import SiteComparison, compare_site, residues_from_arrays

logger = logging.getLogger(__name__)

C, D, S = CORE_SCHEMA, DERIVED_SCHEMA, "pdb_staging"
WORK_MEM = "512MB"
COMPONENT = "entry_links"
#: The entry link tables, emptied by every link step they depend on.
TABLES = ("entry_link_details", "entry_links")
#: Ligand copies per batch of the binding-site comparison.
BATCH = 20_000

#: Ligand copies whose molecule has at least one molecule link: the only ones
#: that can be linked at all.
INSTANCES = f"""
CREATE TEMP TABLE tmp_instances AS
SELECT i.structure_ligand_instance_id, i.structure_entry_id, i.pdb_id, i.asym_id
FROM {C}.structure_ligand_instances i
JOIN {C}.structure_entries e USING (structure_entry_id)
WHERE EXISTS (SELECT 1 FROM {D}.molecule_links ml
              WHERE ml.structure_molecule_id = e.structure_molecule_id)
"""

#: The binding-site residues of each copy (one row per residue, closest distance).
SITE_RESIDUES = f"""
CREATE TEMP TABLE tmp_site_residues AS
SELECT i.structure_ligand_instance_id, n.target_asym_id AS asym_id, n.target_seq_id,
       n.target_auth_seq_id, n.target_comp_id, min(n.distance) AS distance
FROM tmp_instances i
JOIN {S}.ligand_neighbor_residues n ON n.entry_id = i.pdb_id AND n.ligand_asym_id = i.asym_id
GROUP BY 1, 2, 3, 4, 5
"""

#: Per copy: residues in total and on protein chains with a sequence (the
#: denominator of ``site_coverage``), and the protein chains it touches.
INSTANCE_TOTALS = f"""
CREATE TEMP TABLE tmp_instance_totals AS
SELECT i.structure_ligand_instance_id, COALESCE(r.n, 0) AS n_residues,
       COALESCE(p.n, 0) AS n_protein_residues, COALESCE(c.n, 0) AS n_contact_chains
FROM tmp_instances i
LEFT JOIN (
    SELECT structure_ligand_instance_id, COUNT(*) AS n FROM tmp_site_residues GROUP BY 1
) r USING (structure_ligand_instance_id)
LEFT JOIN (
    SELECT r.structure_ligand_instance_id, COUNT(*) AS n
    FROM tmp_site_residues r
    JOIN tmp_instances i3 USING (structure_ligand_instance_id)
    JOIN {C}.structure_chains ch ON ch.pdb_id = i3.pdb_id AND ch.asym_id = r.asym_id
    WHERE ch.structure_sequence_id IS NOT NULL
    GROUP BY 1
) p USING (structure_ligand_instance_id)
LEFT JOIN (
    SELECT i2.structure_ligand_instance_id, COUNT(DISTINCT ch.asym_id) AS n
    FROM tmp_instances i2
    JOIN {S}.ligand_chain_contacts lc ON lc.entry_id = i2.pdb_id AND lc.ligand_asym_id = i2.asym_id
    JOIN {C}.structure_chains ch ON ch.pdb_id = lc.entry_id AND ch.asym_id = lc.target_asym_id
    WHERE ch.structure_sequence_id IS NOT NULL
    GROUP BY 1
) c USING (structure_ligand_instance_id)
"""

#: Per (copy, activity target, touched chain): the chain's best linked activity
#: sequence among the target's sequences, with the best alignment.
COMPARED = f"""
CREATE TEMP TABLE tmp_compared AS
SELECT DISTINCT ON (i.structure_ligand_instance_id, ats.activity_target_id, ch.asym_id)
       i.structure_ligand_instance_id, ats.activity_target_id, ch.asym_id, ch.auth_asym_id,
       m.structure_sequence_id, m.activity_sequence_id, m.identity, m.shorter_coverage,
       m.evalue, m.bit_score, al.btop, al.structure_start, al.activity_start,
       al.n_identical, al.alignment_length, LEAST(ss.length, sa.length) AS shorter_length,
       ats.accession
FROM tmp_instances i
JOIN {S}.ligand_chain_contacts lc ON lc.entry_id = i.pdb_id AND lc.ligand_asym_id = i.asym_id
JOIN {C}.structure_chains ch ON ch.pdb_id = lc.entry_id AND ch.asym_id = lc.target_asym_id
JOIN {D}.sequence_matches m ON m.structure_sequence_id = ch.structure_sequence_id AND m.is_linked
JOIN {C}.activity_target_sequences ats ON ats.activity_sequence_id = m.activity_sequence_id
JOIN {D}.sequence_alignments al
  ON al.structure_sequence_id = m.structure_sequence_id
 AND al.activity_sequence_id = m.activity_sequence_id AND al.hsp_index = 1
JOIN {C}.structure_sequences ss ON ss.structure_sequence_id = m.structure_sequence_id
JOIN {C}.activity_sequences sa ON sa.activity_sequence_id = m.activity_sequence_id
ORDER BY i.structure_ligand_instance_id, ats.activity_target_id, ch.asym_id,
         m.bit_score DESC, m.identity DESC, m.activity_sequence_id
"""

#: One batch of compared chains with their binding-site residues as arrays.
COMPARED_BATCH = """
SELECT c.structure_ligand_instance_id, c.activity_target_id, c.asym_id, c.auth_asym_id,
       c.structure_sequence_id, c.activity_sequence_id, c.identity, c.shorter_coverage,
       c.evalue, c.bit_score, c.btop, c.structure_start, c.activity_start,
       c.n_identical, c.alignment_length, c.shorter_length, c.accession,
       r.positions, r.auth_seq_ids, r.comp_ids
FROM tmp_compared c
LEFT JOIN (
    SELECT structure_ligand_instance_id, asym_id,
           array_agg(target_seq_id ORDER BY target_seq_id, target_auth_seq_id) AS positions,
           array_agg(target_auth_seq_id ORDER BY target_seq_id, target_auth_seq_id)
               AS auth_seq_ids,
           array_agg(target_comp_id ORDER BY target_seq_id, target_auth_seq_id) AS comp_ids
    FROM tmp_site_residues
    WHERE structure_ligand_instance_id >= :low AND structure_ligand_instance_id < :high
    GROUP BY 1, 2
) r USING (structure_ligand_instance_id, asym_id)
WHERE c.structure_ligand_instance_id >= :low AND c.structure_ligand_instance_id < :high
ORDER BY c.structure_ligand_instance_id, c.activity_target_id, c.asym_id
"""

SITES_DDL = """
CREATE TEMP TABLE tmp_sites (
    structure_ligand_instance_id bigint, activity_target_id bigint,
    structure_sequence_id bigint, activity_sequence_id bigint, identity numeric,
    shorter_coverage numeric, evalue double precision, bit_score double precision,
    best_pair_identity numeric, n_matched_structure_sequences smallint,
    n_matched_activity_sequences smallint, compared_pairs text, n_compared_chains smallint,
    n_site_residues integer, n_site_identical integer, n_site_substituted integer,
    n_site_gaps integer, n_site_unaligned integer, has_site_mutation boolean,
    site_mutations text,
    PRIMARY KEY (structure_ligand_instance_id, activity_target_id)
)
"""
SITES_COLUMNS = (
    "structure_ligand_instance_id",
    "activity_target_id",
    "structure_sequence_id",
    "activity_sequence_id",
    "identity",
    "shorter_coverage",
    "evalue",
    "bit_score",
    "best_pair_identity",
    "n_matched_structure_sequences",
    "n_matched_activity_sequences",
    "compared_pairs",
    "n_compared_chains",
    "n_site_residues",
    "n_site_identical",
    "n_site_substituted",
    "n_site_gaps",
    "n_site_unaligned",
    "has_site_mutation",
    "site_mutations",
)

#: Every link: linked molecules, and a compared chain for the activity's target.
LINKS = f"""
CREATE TEMP TABLE tmp_links AS
SELECT row_number() OVER (ORDER BY i.structure_ligand_instance_id, ae.activity_entry_id)
           AS entry_link_id,
       i.structure_entry_id, i.structure_ligand_instance_id, ae.activity_entry_id,
       ml.structure_molecule_id, ml.activity_molecule_id, ml.molecule_link_type_id,
       ml.subset_direction, ml.same_inchi, ae.activity_target_id, ae.chembl_activity_id
FROM tmp_instances i
JOIN {C}.structure_entries e USING (structure_entry_id)
JOIN {D}.molecule_links ml ON ml.structure_molecule_id = e.structure_molecule_id
JOIN {C}.activity_entries ae ON ae.activity_molecule_id = ml.activity_molecule_id
JOIN tmp_sites s
  ON s.structure_ligand_instance_id = i.structure_ligand_instance_id
 AND s.activity_target_id = ae.activity_target_id
"""

INSERT_LINKS = f"""
INSERT INTO {D}.entry_links
    (entry_link_id, structure_entry_id, structure_ligand_instance_id, activity_entry_id)
SELECT entry_link_id, structure_entry_id, structure_ligand_instance_id, activity_entry_id
FROM tmp_links
"""

INSERT_DETAILS = f"""
INSERT INTO {D}.entry_link_details
    (entry_link_id, structure_entry_id, structure_ligand_instance_id, activity_entry_id,
     pdb_id, comp_id, ligand_asym_id, ligand_auth_asym_id, ligand_auth_seq_id,
     chembl_activity_id, structure_molecule_id, activity_molecule_id, molecule_link_type_id,
     subset_direction, same_inchi, structure_target_id, activity_target_id,
     structure_sequence_id, activity_sequence_id, identity, shorter_coverage, evalue,
     bit_score, best_pair_identity, n_matched_structure_sequences, n_structure_sequences,
     n_matched_activity_sequences, n_activity_sequences, compared_pairs,
     n_contact_chains, n_compared_chains, n_site_residues, n_site_identical,
     n_site_substituted, n_site_gaps, n_site_unaligned, n_site_other_chain_residues,
     site_coverage, has_site_mutation, site_mutations)
SELECT l.entry_link_id, l.structure_entry_id, l.structure_ligand_instance_id,
       l.activity_entry_id, li.pdb_id, li.comp_id, li.asym_id, li.auth_asym_id,
       li.auth_seq_id, l.chembl_activity_id, l.structure_molecule_id, l.activity_molecule_id,
       l.molecule_link_type_id, l.subset_direction, l.same_inchi, e.structure_target_id,
       l.activity_target_id, s.structure_sequence_id, s.activity_sequence_id, s.identity,
       s.shorter_coverage, s.evalue, s.bit_score, s.best_pair_identity,
       s.n_matched_structure_sequences, st.n_sequences, s.n_matched_activity_sequences,
       at.n_sequences, s.compared_pairs, t.n_contact_chains, s.n_compared_chains,
       s.n_site_residues, s.n_site_identical, s.n_site_substituted, s.n_site_gaps,
       s.n_site_unaligned, t.n_residues - s.n_site_residues,
       CASE WHEN t.n_protein_residues > 0
            THEN round((s.n_site_identical + s.n_site_substituted + s.n_site_gaps)::numeric
                       / t.n_protein_residues, 3) END,
       s.has_site_mutation, s.site_mutations
FROM tmp_links l
JOIN {C}.structure_ligand_instances li USING (structure_ligand_instance_id)
JOIN {C}.structure_entries e ON e.structure_entry_id = l.structure_entry_id
JOIN {C}.structure_targets st ON st.structure_target_id = e.structure_target_id
JOIN {C}.activity_targets at ON at.activity_target_id = l.activity_target_id
JOIN tmp_sites s
  ON s.structure_ligand_instance_id = l.structure_ligand_instance_id
 AND s.activity_target_id = l.activity_target_id
JOIN tmp_instance_totals t ON t.structure_ligand_instance_id = l.structure_ligand_instance_id
"""


@dataclass
class EntryLinkResult:
    sample: str
    n_instances: int = 0
    n_compared_chains: int = 0
    n_sites: int = 0
    n_sites_with_mutation: int = 0
    n_links: int = 0
    n_links_with_mutation: int = 0
    by_type: dict[str, int] = field(default_factory=dict)
    seconds: dict[str, float] = field(default_factory=dict)


def _site_rows(conn: Connection, low: int, high: int) -> Iterator[tuple]:
    """One ``tmp_sites`` row per (ligand copy, activity target) in ``[low, high)``."""
    rows = conn.execute(text(COMPARED_BATCH), {"low": low, "high": high}).all()
    key = None
    total, pairs, labels = SiteComparison(), [], []

    def finish() -> tuple:
        assert key is not None and pairs
        merged = merge_matches(pairs)
        return (
            *key,
            merged.best.structure_sequence_id,
            merged.best.activity_sequence_id,
            merged.identity,
            merged.shorter_coverage,
            merged.evalue,
            merged.bit_score,
            merged.best.identity,
            merged.n_structure_sequences,
            merged.n_activity_sequences,
            " ".join(labels),
            len(labels),
            total.n_residues,
            total.n_identical,
            total.n_substituted,
            total.n_gaps,
            total.n_unaligned,
            total.has_mutation,
            " ".join(total.mutations) or None,
        )

    for row in rows:
        row_key = (row.structure_ligand_instance_id, row.activity_target_id)
        if row_key != key:
            if key is not None:
                yield finish()
            key, total, pairs, labels = row_key, SiteComparison(), [], []
        pairs.append(
            PairMatch(
                row.structure_sequence_id,
                row.activity_sequence_id,
                float(row.identity),
                row.n_identical,
                row.alignment_length,
                row.bit_score,
                row.evalue,
                float(row.shorter_coverage),
                row.shorter_length,
            )
        )
        chain = row.auth_asym_id or row.asym_id
        labels.append(f"{chain}:{row.accession or row.activity_sequence_id} {row.identity:.1f}")
        residues = residues_from_arrays(row.positions, row.auth_seq_ids, row.comp_ids)
        total.add(
            compare_site(
                row.btop,
                row.structure_start,
                row.activity_start,
                residues,
                chain=chain,
            )
        )
    if key is not None:
        yield finish()


def _timed(result: EntryLinkResult, name: str, started: float) -> None:
    result.seconds[name] = time.monotonic() - started
    logger.info("%s (%.0f s)", name, result.seconds[name])


def _run_info(conn: Connection, component: str) -> dict[str, str]:
    rows = conn.execute(
        text(f"SELECT key, value FROM {D}.run_info WHERE component = :c"), {"c": component}
    ).all()
    return dict(rows)


def link_entries(database_url: str) -> EntryLinkResult:
    """Rebuild ``derived.entry_links`` and ``entry_link_details``; see the module docstring."""
    engine = make_engine(database_url)
    try:
        with engine.connect() as conn:
            structure = require_matching_builds(conn, MUST_MATCH)
            for table, command in (
                ("molecule_links", "link molecules"),
                ("sequence_matches", "link sequences"),
            ):
                if not conn.execute(text(f"SELECT EXISTS (SELECT 1 FROM {D}.{table})")).scalar():
                    raise LinkError(f"{D}.{table} is empty; run `{command}` first")
            result = EntryLinkResult(structure["sample"])
            conn.execute(text(f"SET work_mem = '{WORK_MEM}'"))
            conn.execute(text(f"TRUNCATE {', '.join(f'{D}.{t}' for t in TABLES)}"))

            started = time.monotonic()
            for statement, table in (
                (INSTANCES, "tmp_instances"),
                (SITE_RESIDUES, "tmp_site_residues"),
                (INSTANCE_TOTALS, "tmp_instance_totals"),
                (COMPARED, "tmp_compared"),
            ):
                conn.execute(text(statement))
                conn.execute(text(f"ANALYZE {table}"))
            conn.execute(text("CREATE INDEX ON tmp_site_residues (structure_ligand_instance_id)"))
            conn.execute(text("CREATE INDEX ON tmp_compared (structure_ligand_instance_id)"))
            result.n_instances = conn.execute(text("SELECT COUNT(*) FROM tmp_instances")).scalar()
            result.n_compared_chains = conn.execute(
                text("SELECT COUNT(*) FROM tmp_compared")
            ).scalar()
            _timed(result, "contacts", started)

            started = time.monotonic()
            conn.execute(text(SITES_DDL))
            low, high = conn.execute(
                text(
                    "SELECT min(structure_ligand_instance_id), max(structure_ligand_instance_id) "
                    "FROM tmp_compared"
                )
            ).one()
            if low is not None:
                for start in range(low, high + 1, BATCH):
                    rows = list(_site_rows(conn, start, start + BATCH))
                    copy_rows(conn, "tmp_sites", SITES_COLUMNS, rows)
            conn.execute(text("ANALYZE tmp_sites"))
            result.n_sites, result.n_sites_with_mutation = conn.execute(
                text("SELECT COUNT(*), COUNT(*) FILTER (WHERE has_site_mutation) FROM tmp_sites")
            ).one()
            _timed(result, "binding sites", started)

            started = time.monotonic()
            conn.execute(text(LINKS))
            conn.execute(text("ANALYZE tmp_links"))
            conn.execute(text(INSERT_LINKS))
            conn.execute(text(INSERT_DETAILS))
            _timed(result, "entry links", started)

            result.by_type = dict(
                conn.execute(
                    text(
                        f"SELECT t.name, COUNT(d.entry_link_id) "
                        f"FROM {D}.molecule_link_types t "
                        f"LEFT JOIN {D}.entry_link_details d USING (molecule_link_type_id) "
                        f"GROUP BY t.molecule_link_type_id, t.name "
                        f"ORDER BY t.molecule_link_type_id"
                    )
                ).all()
            )
            result.n_links, result.n_links_with_mutation = conn.execute(
                text(
                    f"SELECT COUNT(*), COUNT(*) FILTER (WHERE has_site_mutation) "
                    f"FROM {D}.entry_link_details"
                )
            ).one()
            molecules, targets = _run_info(conn, "molecule_links"), _run_info(conn, "target_links")
            record_run_info(
                conn,
                COMPONENT,
                {
                    "sample": structure["sample"],
                    "min_scaffold_atoms": molecules.get("min_scaffold_atoms"),
                    "target_rule": json.dumps(
                        {k: targets.get(k) for k in ("min_identity", "min_coverage", "max_evalue")}
                    ),
                    "n_instances": result.n_instances,
                    "n_compared_chains": result.n_compared_chains,
                    "n_sites": result.n_sites,
                    "n_sites_with_mutation": result.n_sites_with_mutation,
                    "n_entry_links": result.n_links,
                    "n_entry_links_with_mutation": result.n_links_with_mutation,
                    **{f"n_{name}": n for name, n in result.by_type.items()},
                },
            )
            conn.commit()
            for table in TABLES:
                conn.execute(text(f"ANALYZE {D}.{table}"))
            conn.commit()
    finally:
        engine.dispose()
    return result
