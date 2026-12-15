"""PDB entry: everything known about one PDB code. A 3D view of a ligand copy and how the
chains it touches differ from a linked activity target, its ligands (kept or not, and why),
chains and targets, the activity targets and molecules it links to, the assays and documents
behind those links, and the activity values by type."""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st

import molstar
from common import (
    bar_chart,
    best_links_sql,
    fmt,
    has_column,
    histogram,
    licensed,
    link_types,
    link_types_key,
    metric,
    pdb_entries_sql,
    pdbbind_hidden_note,
    query,
    show_table,
    sidebar,
    source_colors,
    tanimoto_slider,
    target_label,
    target_sequence_sql,
)
from residues import CLASSES, NOT_COMPARED, classify_site, compare_chain_hsps
from uniprot import ReferenceComparison, compare_to_reference

db = sidebar()
st.title("PDB entry")
pdbbind_hidden_note("Links to PDBbind measurements")

pdb = st.text_input("PDB code", value="3QRJ", key="pdb_code").strip().upper()
if not re.fullmatch(r"[0-9][A-Z0-9]{3}", pdb):
    st.info("Type a four-character PDB code, e.g. 3QRJ, 1IEP, 2HYY.")
    st.stop()


def optional(sql: str, params: dict) -> pd.DataFrame:
    """Staging schemas are optional (e.g. in a sample database): empty frame if missing."""
    try:
        return query(db, sql, params)
    except Exception:  # noqa: BLE001
        return pd.DataFrame()


P = {"p": pdb}


@st.cache_data(show_spinner=False, max_entries=2000)
def uniprot_comparison(sequence: str, reference: str) -> ReferenceComparison:
    return compare_to_reference(sequence, reference)


UNIPROT_URL = "https://www.uniprot.org/uniprotkb/{}/entry"
RESOLVED_NOTE = {
    "secondary": "secondary accession, now {accession}",
    "deleted": "deleted from UniProtKB; its last sequence (UniParc {uniparc_id})",
    "demerged": "split into {note}; no sequence",
    "not_found": "unknown to UniProt",
    "invalid": "not a UniProt accession",
}


def uniprot_table(
    target: int | None, compared: pd.DataFrame, site: list
) -> tuple[list[dict], dict[tuple[str, int], str]]:
    """Rows of the UniProt table (D21) and each binding-site residue's UniProt position.

    Compared: the chains compared with the target (every binding-site chain without one),
    each with its SIFTS accessions and those of the target sequence it was aligned with,
    then the target's own sequences with their accessions."""
    items = []
    if target is not None and not compared.empty:
        chain_rows = [
            (r.asym_id, r.auth_asym_id, r.sequence, r.accession) for r in compared.itertuples()
        ]
    else:
        site_chains = sorted({r.label_asym_id for r in site})
        found = query(
            db,
            """SELECT c.asym_id, c.auth_asym_id, s.sequence
               FROM core.structure_chains c JOIN core.structure_sequences s
                 USING (structure_sequence_id)
               WHERE c.pdb_id = :p AND c.asym_id = ANY(:a) ORDER BY 1""",
            {"p": pdb, "a": site_chains},
        )
        chain_rows = [(r.asym_id, r.auth_asym_id, r.sequence, None) for r in found.itertuples()]
    sifts: dict[str, list[str]] = {}
    for r in optional(
        """SELECT auth_asym_id, accession FROM pdb_staging.sifts_chain_uniprot
           WHERE entry_id = :p ORDER BY auth_asym_id, sp_beg""",
        P,
    ).itertuples():
        sifts.setdefault(r.auth_asym_id, [])
        if r.accession not in sifts[r.auth_asym_id]:
            sifts[r.auth_asym_id].append(r.accession)
    for asym, auth_id, sequence, annotated in chain_rows:
        accessions = [(a, "SIFTS") for a in sifts.get(auth_id, [])]
        accessions += [
            (a, "target") for a in (annotated or "").split() if a not in sifts.get(auth_id, [])
        ]
        items.append((f"chain {auth_id}", asym, sequence, accessions, None))
    if target is not None:
        own = query(
            db,
            """SELECT ats.accession, ats.is_variant, s.sequence, t.mutation, t.source
               FROM core.activity_target_sequences ats
               JOIN core.activity_sequences s USING (activity_sequence_id)
               JOIN core.activity_targets t USING (activity_target_id)
               WHERE ats.activity_target_id = :t ORDER BY ats.activity_sequence_id""",
            {"t": target},
        )
        for i, r in enumerate(own.itertuples(), 1):
            label = f"target sequence {i}" + (" (variant)" if r.is_variant else "")
            accessions = [(a, r.source) for a in (r.accession or "").split()]
            items.append((label, None, r.sequence, accessions, r.mutation or None))
    wanted = sorted({a for *_, accessions, _ in items for a, _ in accessions})
    if not wanted:
        return [], {}
    entries = {
        r.requested_accession: r
        for r in optional(
            """SELECT requested_accession, resolved, accession, entry_name, reviewed,
                      uniparc_id, note, sequence
               FROM uniprot_staging.sequences WHERE requested_accession = ANY(:a)""",
            {"a": wanted},
        ).itertuples()
    }
    positions: dict[str, set[int]] = {}
    for r in site:
        if r.position is not None:
            positions.setdefault(r.label_asym_id, set()).add(r.position)
    rows: list[dict] = []
    site_uniprot: dict[tuple[str, int], str] = {}
    for label, asym, sequence, accessions, mutation in items:
        for accession, annotated_by in accessions:
            row = {
                "sequence": label,
                "UniProt": UNIPROT_URL.format(accession),
                "annotated by": annotated_by,
            }
            u = entries.get(accession)
            if u is None:
                rows.append({**row, "note": "not downloaded (`download|load uniprot`)"})
                continue
            note = RESOLVED_NOTE.get(u.resolved, "").format(**u._asdict())
            if not u.sequence:
                rows.append({**row, "entry": u.entry_name, "note": note})
                continue
            cmp = uniprot_comparison(sequence, u.sequence)
            row |= {
                "entry": u.entry_name,
                "reviewed": bool(u.reviewed),
                "covers": f"{cmp.first}–{cmp.last} of {cmp.reference_length}",
                "identity": round(cmp.identity, 1),
            }
            if not cmp.reliable:
                rows.append({**row, "note": "no reliable alignment"})
                continue
            labels = [d.label for d in cmp.differences]
            in_site = [d.label for d in cmp.in_site(positions.get(asym, set()))]
            rows.append(
                {
                    **row,
                    "differences": len(labels),
                    "in binding site": " ".join(in_site),
                    "all differences": " ".join(labels[:40]) + (" …" if len(labels) > 40 else ""),
                    "annotated mutation": mutation,
                    "note": note,
                }
            )
            for pos in positions.get(asym, set()) if asym else ():
                ref = cmp.to_reference.get(pos)
                if ref and (asym, pos) not in site_uniprot:
                    site_uniprot[(asym, pos)] = f"{u.accession} {u.sequence[ref - 1]}{ref}"
    return rows, site_uniprot


# --------------------------------------------------------------------------- header
meta = optional(
    """SELECT experimental_method, resolution, initial_release_date, doi, pubmed_id
       FROM pdb_staging.entries WHERE entry_id = :p""",
    P,
)
if (
    meta.empty
    and query(db, "SELECT 1 FROM core.structure_chains WHERE pdb_id = :p LIMIT 1", P).empty
):
    st.warning(f"{pdb} is neither in pdb_staging nor in the core tables.")
    st.stop()
links_md = f"[RCSB](https://www.rcsb.org/structure/{pdb}) · [PDBe](https://www.ebi.ac.uk/pdbe/entry/pdb/{pdb.lower()})"
if not meta.empty:
    m = meta.iloc[0]
    doi = f" · [doi:{m.doi}](https://doi.org/{m.doi})" if m.doi else ""
    res = f"{m.resolution} Å" if pd.notna(m.resolution) else "no resolution"
    st.markdown(
        f"**{pdb}** · {m.experimental_method} · {res} · released {m.initial_release_date}"
        f"{doi} · {links_md}"
    )
else:
    st.markdown(f"**{pdb}** · {links_md}")

# --------------------------------------------------------------------------- filters
c = st.columns([2, 3, 2, 1])
ligand_codes = query(
    db,
    "SELECT DISTINCT trim(comp_id) AS c FROM derived.entry_link_details WHERE pdb_id = :p "
    "ORDER BY 1",
    P,
).c.tolist()
ligand = c[0].selectbox("Linked ligand", ["all", *ligand_codes], key="pdb_ligand")
type_names = link_types(db)
types = c[1].multiselect(
    "Molecule link types",
    type_names,
    default=type_names,
    key=link_types_key("pdb_types", db, type_names),
)
min_tanimoto = tanimoto_slider(c[2], "pdb_tanimoto", db)
has_tanimoto = has_column(db, "derived", "entry_link_details", "tanimoto")
best = c[3].checkbox(
    "Best links only",
    key="pdb_best",
    help="Per ligand copy and activity source: the most specific molecule link type left by "
    "the type and Tanimoto filters, and in it the best Tanimoto band, target and coefficient.",
)

where = ["d.pdb_id = :p", "lt.name = ANY(:types)"]
params = {"p": pdb, "types": types}
if ligand != "all":
    where.append("trim(d.comp_id) = :lig")
    params["lig"] = ligand
if min_tanimoto is not None:
    where.append("d.tanimoto >= :min_tanimoto")
    params["min_tanimoto"] = min_tanimoto
#: The best links under the type and Tanimoto filters (the stored ones without filters).
best_sql = best_links_sql(
    "d",
    all_types=set(types) == set(type_names),
    min_tanimoto=min_tanimoto,
    ranked=has_column(db, "derived", "entry_link_details", "level_rank"),
    scope="x.pdb_id = :p",
)
if best:
    where.append(best_sql)
LINKS = f"""
SELECT d.*, lt.name AS link_type, {best_sql} AS is_best_here
FROM derived.entry_link_details d
JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
WHERE {" AND ".join(where)}
"""

# --------------------------------------------------------------------------- overview numbers
ligands = optional(
    """
    SELECT l.comp_id, c.name,
      count(*) AS copies,
      string_agg(l.auth_asym_id || ':' || l.auth_seq_id, ' ' ORDER BY l.auth_asym_id) AS copies_at,
      (SELECT string_agg(DISTINCT cc.target_auth_asym_id, ',')
       FROM pdb_staging.ligand_chain_contacts cc
       WHERE cc.entry_id = :p AND cc.ligand_asym_id = ANY(array_agg(l.asym_id))) AS contact_chains,
      bool_or(l.is_subject_of_investigation) AS of_interest,
      bool_or(l.is_covalent_to_polymer) AS covalent,
      max(u.status) AS unwanted_status, max(u.categories) AS unwanted_categories,
      (SELECT m.smiles FROM core.structure_molecule_sources s
       JOIN core.structure_molecules m USING (structure_molecule_id)
       WHERE s.comp_id = l.comp_id LIMIT 1) AS core_smiles,
      max(c.smiles) AS ccd_smiles,
      EXISTS (SELECT 1 FROM core.structure_entries e
              JOIN core.structure_molecule_sources s USING (structure_molecule_id)
              WHERE e.pdb_id = :p AND s.comp_id = l.comp_id) AS has_entry,
      (SELECT count(*) FROM derived.entry_link_details d
       WHERE d.pdb_id = :p AND d.comp_id = l.comp_id) AS entry_links,
      (SELECT count(*) FROM derived.entry_link_details d
       WHERE d.pdb_id = :p AND d.comp_id = l.comp_id AND d.is_best_link) AS best_links
    FROM pdb_staging.ligand_instances l
    LEFT JOIN pdb_staging.ccd_components c ON c.comp_id = l.comp_id
    LEFT JOIN pdb_staging.unwanted_ligands u ON u.het_code = l.comp_id
    WHERE l.entry_id = :p
    GROUP BY l.comp_id, c.name
    ORDER BY entry_links DESC, l.comp_id
    """,
    P,
)
if not ligands.empty:
    ligands["status"] = [
        "excluded"
        if r.unwanted_status == "exclude"
        else "kept"
        if r.has_entry
        else "no linkable part"
        if pd.isna(r.core_smiles)
        else "no protein target"
        for r in ligands.itertuples()
    ]
    ligands["smiles"] = ligands.core_smiles.fillna(ligands.ccd_smiles)

summary = query(
    db,
    f"""
    WITH l AS ({LINKS})
    SELECT count(*) AS links, count(*) FILTER (WHERE is_best_here) AS best,
           count(DISTINCT activity_entry_id) AS activities,
           count(DISTINCT activity_molecule_id) AS molecules,
           count(DISTINCT activity_target_id) AS targets,
           (SELECT count(DISTINCT ad.activity_assay_id) FROM core.activity_entry_details ad
            WHERE ad.activity_entry_id IN (SELECT activity_entry_id FROM l)) AS assays,
           (SELECT count(DISTINCT ad.activity_document_id) FROM core.activity_entry_details ad
            WHERE ad.activity_entry_id IN (SELECT activity_entry_id FROM l)) AS documents
    FROM l
    """,
    params,
).iloc[0]
chains = query(
    db,
    """SELECT c.auth_asym_id AS chain, c.asym_id, c.entity_id, c.polymer_type, c.organisms,
              s.length, c.structure_sequence_id
       FROM core.structure_chains c
       LEFT JOIN core.structure_sequences s USING (structure_sequence_id)
       WHERE c.pdb_id = :p ORDER BY c.auth_asym_id""",
    P,
)

c = st.columns(5)
kept = int((ligands.status == "kept").sum()) if not ligands.empty else 0
c[0].metric("Ligands (kept / all)", f"{kept} / {len(ligands)}", border=True)
metric(c[1], "Polymer chains", len(chains))
metric(c[2], "Entry links", summary.links, help=f"{fmt(summary.best)} best links")
metric(c[3], "Activity values", summary.activities, help="distinct linked activity entries")
metric(c[4], "Linked activity molecules", summary.molecules)
c = st.columns(5)
metric(c[0], "Linked activity targets", summary.targets)
metric(c[1], "Assays", summary.assays)
metric(c[2], "Documents", summary.documents)
metric(c[3], "Best links", summary.best)
st.caption(
    "Link numbers follow the filters above (ligand, link types, best links); the ligand and "
    "chain tables always show the whole entry."
)

tabs = st.tabs(
    [
        "3D structure",
        "Ligands",
        "Chains & targets",
        "Linked molecules",
        "Assays",
        "Activity values",
        "Direct measurements",
    ]
)

# --------------------------------------------------------------------------- 3D structure
with tabs[0]:
    copies = optional(
        """SELECT li.asym_id, trim(li.comp_id) AS comp_id, li.auth_asym_id, li.auth_seq_id,
                  (SELECT count(*) FROM derived.entry_link_details d
                   WHERE d.pdb_id = :p AND d.ligand_asym_id = li.asym_id) AS links
           FROM pdb_staging.ligand_instances li WHERE li.entry_id = :p
           ORDER BY links DESC, comp_id, li.auth_asym_id, li.auth_seq_id""",
        P,
    )
    if ligand != "all" and not copies.empty:
        copies = copies[copies.comp_id == ligand]
    if not molstar.available():
        st.info(
            "The 3D viewer is not installed here: run `uv run python deploy/fetch_molstar.py` "
            "in the explorer folder (the Docker image does it while building)."
        )
    elif not st.get_option("server.enableStaticServing"):
        st.info(
            "The 3D viewer needs Streamlit's static file serving: start the explorer from the "
            "explorer folder (it reads `.streamlit/config.toml`) or with "
            "`--server.enableStaticServing=true`, and restart it if it was already running."
        )
    elif copies.empty:
        st.info("No ligand copies of this entry in pdb_staging.")
    else:
        c3 = st.columns([1, 2])
        copy_labels = {
            r.asym_id: f"{r.comp_id} {r.auth_asym_id}:{r.auth_seq_id}"
            + (f" · {r.links} entry links" if r.links else " · not linked")
            for r in copies.itertuples()
        }
        copy = c3[0].selectbox(
            "Ligand copy", list(copy_labels), format_func=copy_labels.get, key=f"pdb_3d_copy_{pdb}"
        )
        targets3d = query(
            db,
            """SELECT d.activity_target_id, t.source, t.chembl_id, t.name, t.mutation,
                      count(*) AS links,
                      bool_or(d.is_best_link) AS best, bool_or(d.has_site_mutation) AS mutated,
                      max(d.site_coverage) AS site_coverage, max(d.identity) AS identity
               FROM derived.entry_link_details d
               JOIN core.activity_targets t USING (activity_target_id)
               WHERE d.pdb_id = :p AND d.ligand_asym_id = :l
               GROUP BY 1, 2, 3, 4, 5
               ORDER BY best DESC, t.chembl_id NULLS LAST, t.mutation NULLS FIRST, links DESC""",
            {"p": pdb, "l": copy},
        )
        target_labels = {None: "none: binding site only"} | {
            int(r.activity_target_id): " · ".join(
                [
                    target_label(
                        r.chembl_id, r.name, r.mutation, r.source, int(r.activity_target_id)
                    ),
                    r.source,
                    f"{r.links} links",
                ]
            )
            + (" · best" if r.best else "")
            + (" · binding site differs" if r.mutated else "")
            for r in targets3d.itertuples()
        }
        target3d = c3[1].selectbox(
            "Linked activity target",
            list(target_labels),
            index=1 if len(target_labels) > 1 else 0,
            format_func=target_labels.get,
            key=f"pdb_3d_target_{pdb}_{copy}",
        )

        # Per chain of the entry: the target's linked sequence with the best (chained)
        # alignment; its chained HSPs, best first (D3 amendment, 2026-12-11).
        compared = pd.DataFrame()
        if target3d is not None:
            compared = query(
                db,
                """SELECT ch.asym_id, ch.auth_asym_id, ss.sequence, ats.accession,
                          m.activity_sequence_id, m.identity, m.bit_score,
                          array_agg(al.btop ORDER BY al.hsp_index) AS btops,
                          array_agg(al.structure_start ORDER BY al.hsp_index) AS s_starts,
                          array_agg(al.activity_start ORDER BY al.hsp_index) AS a_starts
                   FROM core.structure_chains ch
                   JOIN core.structure_sequences ss USING (structure_sequence_id)
                   JOIN derived.sequence_matches m
                     ON m.structure_sequence_id = ch.structure_sequence_id AND m.is_linked
                   JOIN core.activity_target_sequences ats
                     ON ats.activity_sequence_id = m.activity_sequence_id
                    AND ats.activity_target_id = :t
                   JOIN derived.sequence_alignments al
                     ON al.structure_sequence_id = m.structure_sequence_id
                    AND al.activity_sequence_id = m.activity_sequence_id
                    AND (al.is_chained OR al.hsp_index = 1)
                   WHERE ch.pdb_id = :p
                   GROUP BY 1, 2, 3, 4, 5, 6, 7
                   ORDER BY ch.asym_id, m.bit_score DESC""",
                {"p": pdb, "t": target3d},
            ).drop_duplicates("asym_id")
        chain_cmp = {
            r.asym_id: compare_chain_hsps(
                r.sequence, list(zip(r.btops, r.s_starts, r.a_starts, strict=True))
            )
            for r in compared.itertuples()
        }
        auth = dict(zip(chains.asym_id, chains.chain, strict=False))
        site_rows = optional(
            """SELECT target_asym_id, target_seq_id, target_auth_seq_id, target_comp_id,
                      min(distance) AS distance
               FROM pdb_staging.ligand_neighbor_residues
               WHERE entry_id = :p AND ligand_asym_id = :l
               GROUP BY 1, 2, 3, 4""",
            {"p": pdb, "l": copy},
        )
        site = classify_site(
            (
                (
                    r.target_asym_id,
                    auth.get(r.target_asym_id),
                    None if pd.isna(r.target_seq_id) else int(r.target_seq_id),
                    None if pd.isna(r.target_auth_seq_id) else int(r.target_auth_seq_id),
                    r.target_comp_id,
                    None if pd.isna(r.distance) else round(float(r.distance), 2),
                )
                for r in site_rows.itertuples()
            ),
            chain_cmp,
        )
        uniprot_rows, site_uniprot = uniprot_table(target3d, compared, site)

        st.iframe(molstar.viewer_html(molstar.spec(pdb, copy, chain_cmp, site)), height=660)
        swatch = (
            '<span style="display:inline-block;width:0.8em;height:0.8em;border-radius:2px;'
            'margin:0 0.3em 0 1em;outline:1px solid #888;background:{}"></span>{}'
        )
        st.html(
            "<div style='font-size:0.85rem'>"
            + "".join(swatch.format(molstar.COLORS[k], v) for k, v in molstar.LEGEND.items())
            + "</div>"
        )
        st.caption(
            "Each chain of the entry is compared with the selected target through the stored "
            "BLAST alignment of its sequence with the target's best-scoring linked sequence "
            "(D3, D4). Binding-site residues (within ~5 Å of the copy, from RCSB) show their "
            "side chains in their class colour; hover for details. The sequence above the view "
            "(chain switchable in its header) has the same colours: hover a residue to "
            "highlight it, click to zoom to it. Coordinates come from PDBe; the viewer "
            "(PDBe Mol*, self-hosted) runs in your browser."
        )
        left, right = st.columns([3, 2])
        with left:
            n_site = {cls: sum(r.cls == cls for r in site) for cls in CLASSES}
            st.markdown(
                f"**Binding site** ({len(site)} residues: "
                + ", ".join(f"{n} {cls}" for cls, n in n_site.items() if n)
                + ")"
            )
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "class": r.cls,
                            "residue": r.label,
                            "UniProt": site_uniprot.get((r.label_asym_id, r.position)),
                            "distance": r.distance,
                        }
                        for r in site
                    ]
                ),
                hide_index=True,
            )
        with right:
            st.markdown("**Compared chains**")
            rows = []
            for r in compared.itertuples():
                cmp = chain_cmp[r.asym_id]
                counts = cmp.counts()
                differ = [
                    f"{x.structure_residue}{x.position}{x.activity_residue}"
                    for x in cmp.residues
                    if x.cls == "substituted"
                ]
                rows.append(
                    {
                        "chain": r.auth_asym_id,
                        "accession": r.accession,
                        "identity": r.identity,
                        **counts,
                        "insertions in target": cmp.n_insertions,
                        "substitutions (SEQRES numbering)": " ".join(differ[:40])
                        + (" …" if len(differ) > 40 else ""),
                    }
                )
            if rows:
                st.dataframe(pd.DataFrame(rows), hide_index=True)
            else:
                st.caption(
                    "No chain compared: choose a linked activity target."
                    if target3d is None
                    else "No chain of this entry has a linked sequence of the target."
                )
            not_compared = sum(r.cls == NOT_COMPARED for r in site)
            if not_compared and target3d is not None:
                st.caption(
                    f"{not_compared} binding-site residues lie on chains without a linked "
                    "sequence of this target (e.g. a partner protein or another copy)."
                )

        st.markdown("**UniProt** (D21): differences from the annotated UniProt sequences")
        if uniprot_rows:
            st.dataframe(
                pd.DataFrame(uniprot_rows),
                hide_index=True,
                column_config={
                    "UniProt": st.column_config.LinkColumn(
                        display_text=r"https://www\.uniprot\.org/uniprotkb/([^/]+)/entry"
                    ),
                    "identity": st.column_config.NumberColumn(format="%.1f %%"),
                },
            )
            st.caption(
                "Each compared chain (or, without a target, each binding-site chain) and each "
                "of the target's sequences against the UniProt entries annotated to it: by "
                "SIFTS for the chain, by ChEMBL or BindingDB for the target's sequences "
                "(*target*: the accession of the target sequence the chain was aligned with). "
                "Local alignment; differences in UniProt numbering (K103N substitution, "
                "K103del, K103_L104insGSG); residues outside the covered range (tags, other "
                "domains) are not differences. *in binding site*: differences at the copy's "
                "neighbour residues. *annotated mutation*: ChEMBL's own variant description. "
                "Sequences from UniProt (CC BY 4.0)."
            )
        else:
            st.caption("No UniProt accession is annotated to these chains or this target.")

# --------------------------------------------------------------------------- ligands
with tabs[1]:
    if ligands.empty:
        st.info("No ligand instances in pdb_staging for this entry.")
    else:
        st.caption(
            "Every non-polymer ligand of the entry. *kept*: it forms structure entries; "
            "*excluded*: `exclude` on the unwanted-ligand list; *no linkable part*: it did not "
            "standardize or has only counterion/unwanted parts."
        )
        show_table(
            ligands[
                [
                    "comp_id",
                    "name",
                    "status",
                    "smiles",
                    "copies",
                    "copies_at",
                    "contact_chains",
                    "of_interest",
                    "covalent",
                    "entry_links",
                    "best_links",
                    "unwanted_categories",
                ]
            ],
            key="pdb_ligands",
        )

# --------------------------------------------------------------------------- chains and targets
with tabs[2]:
    desc = optional(
        "SELECT auth_asym_id AS chain, description FROM pdb_staging.seqres WHERE entry_id = :p",
        P,
    )
    if not desc.empty:
        chains = chains.merge(desc, on="chain", how="left")
    st.markdown("**Polymer chains**")
    st.dataframe(chains, hide_index=True)
    st.markdown("**Activity targets linked to this entry's structure target(s)** (D3)")
    tl = query(
        db,
        f"""
        SELECT tl.structure_target_id, t.activity_target_id, t.source, t.chembl_id,
               coalesce(t.pref_name, t.name) AS name, {target_sequence_sql()},
               t.target_type, t.organism, tl.best_identity, tl.best_coverage, tl.best_evalue,
               (SELECT count(*) FROM derived.entry_link_details d
                WHERE d.pdb_id = :p AND d.activity_target_id = t.activity_target_id)
                 AS entry_links_here,
               (SELECT count(*) FROM derived.entry_link_details d
                WHERE d.pdb_id = :p AND d.activity_target_id = t.activity_target_id
                  AND d.is_best_link) AS best_links_here
        FROM derived.target_links tl JOIN core.activity_targets t USING (activity_target_id)
        WHERE tl.structure_target_id IN (SELECT structure_target_id FROM {pdb_entries_sql(db)} e
                                         WHERE e.pdb_id = :p)
        ORDER BY entry_links_here DESC, tl.best_bit_score DESC
        """,
        P,
    )
    if not tl.empty and tl.chembl_id.duplicated(keep=False).any():
        st.caption(
            "ChEMBL gives one target ID to a protein and all its variants; *sequence* says "
            "which one a row is (*canonical*: the UniProt sequence, no mutation named; "
            "*variant*: the mutations an assay, or BindingDB's target name, names; D16)."
        )
    st.caption(
        f"{len(tl)} activity targets pass the sequence rule; "
        f"{int((tl.entry_links_here > 0).sum()) if not tl.empty else 0} of them have entry "
        "links here (a linked target only gives entry links when a molecule also links)."
    )
    st.dataframe(tl, hide_index=True)

# --------------------------------------------------------------------------- linked molecules
with tabs[3]:
    mols = query(
        db,
        f"""
        WITH l AS ({LINKS})
        SELECT l.activity_molecule_id,
          (SELECT string_agg(DISTINCT coalesce(s.chembl_id, 'CCD ' || trim(s.comp_id),
                                               'BDBM' || s.bindingdb_monomer_id), ', ')
           FROM core.activity_molecule_sources s
           WHERE s.activity_molecule_id = l.activity_molecule_id) AS ids,
          string_agg(DISTINCT trim(l.comp_id), ', ') AS pdb_ligands,
          string_agg(DISTINCT l.link_type, ', ') AS link_types,
          {"max(l.tanimoto) AS tanimoto," if has_tanimoto else ""}
          count(DISTINCT l.activity_entry_id) AS activity_values,
          count(DISTINCT l.activity_target_id) AS targets,
          round(percentile_cont(0.5) WITHIN GROUP (ORDER BY ad.pchembl_value)::numeric, 2)
            AS median_pchembl,
          m.smiles
        FROM l
        JOIN core.activity_entry_details ad ON ad.activity_entry_id = l.activity_entry_id
        JOIN core.activity_molecules m ON m.activity_molecule_id = l.activity_molecule_id
        GROUP BY l.activity_molecule_id, m.smiles
        ORDER BY min(l.molecule_link_type_id), activity_values DESC
        LIMIT 300
        """,
        params,
    )
    st.caption(
        f"{fmt(summary.molecules)} activity molecules, most specific link type first "
        "(at most 300 shown)."
    )
    if not mols.empty:
        show_table(mols, key="pdb_mols")

# --------------------------------------------------------------------------- assays
with tabs[4]:
    assays = query(
        db,
        f"""
        WITH e AS (SELECT DISTINCT activity_entry_id FROM ({LINKS}) l)
        SELECT ae.source, a.chembl_id AS assay, a.assay_type, a.confidence_score,
               a.description, t.chembl_id AS target, t.name AS target_name,
               doc.chembl_id AS document, doc.year, doc.doi,
               count(*) AS activity_values, count(ad.pchembl_value) AS with_pchembl,
               round(percentile_cont(0.5) WITHIN GROUP (ORDER BY ad.pchembl_value)::numeric, 2)
                 AS median_pchembl,
               string_agg(DISTINCT ad.standard_type, ', ') AS types
        FROM e
        JOIN core.activity_entries ae USING (activity_entry_id)
        JOIN core.activity_entry_details ad USING (activity_entry_id)
        JOIN core.activity_targets t ON t.activity_target_id = ae.activity_target_id
        LEFT JOIN core.activity_assays a ON a.activity_assay_id = ad.activity_assay_id
        LEFT JOIN core.activity_documents doc
          ON doc.activity_document_id = ad.activity_document_id
        GROUP BY ae.source, a.chembl_id, a.assay_type, a.confidence_score, a.description,
                 t.chembl_id, t.name, doc.chembl_id, doc.year, doc.doi
        ORDER BY activity_values DESC
        LIMIT 1000
        """,
        params,
    )
    st.caption(
        f"{fmt(len(assays))} assays (at most 1000), most activity values first. BindingDB and "
        "PDBbind values have no ChEMBL assay and are grouped by document."
    )
    st.dataframe(assays, hide_index=True)

# --------------------------------------------------------------------------- activity values
with tabs[5]:
    values = query(
        db,
        f"""
        WITH e AS (SELECT DISTINCT activity_entry_id FROM ({LINKS}) l)
        SELECT ae.source, coalesce(ad.standard_type, '(none)') AS standard_type,
               ad.standard_units, ad.activity_entry_id, ad.standard_relation,
               ad.standard_value, ad.pchembl_value
        FROM e
        JOIN core.activity_entries ae USING (activity_entry_id)
        JOIN core.activity_entry_details ad USING (activity_entry_id)
        """,
        params,
    )
    if values.empty:
        st.info("No linked activity values with these filters.")
    else:
        values["standard_value"] = pd.to_numeric(values.standard_value)
        values["pchembl_value"] = pd.to_numeric(values.pchembl_value)
        by_type = (
            values.groupby(["standard_type", "standard_units"], dropna=False)
            .agg(
                values=("activity_entry_id", "size"),
                with_pchembl=("pchembl_value", "count"),
                exact=("standard_relation", lambda s: int((s == "=").sum())),
                median_pchembl=("pchembl_value", "median"),
                min_pchembl=("pchembl_value", "min"),
                max_pchembl=("pchembl_value", "max"),
                median_value=("standard_value", "median"),
            )
            .reset_index()
            .sort_values("values", ascending=False)
        )
        by_type["median_pchembl"] = by_type.median_pchembl.round(2)
        left, right = st.columns([3, 2])
        with left:
            st.markdown("**Activity values by type** (distinct linked activities)")
            st.dataframe(by_type, hide_index=True, height=min(38 + 35 * len(by_type), 600))
        with right:
            top = values.groupby(["standard_type", "source"], as_index=False).size()
            keep = top.groupby("standard_type")["size"].sum().nlargest(15).index
            bar_chart(
                top[top.standard_type.isin(keep)].rename(columns={"size": "n"}),
                "standard_type",
                color="source",
                colors=source_colors(),
                title="Values per type (top 15)",
            )
        p = values.dropna(subset=["pchembl_value"])
        if not p.empty:
            p = p.assign(bin=(p.pchembl_value.clip(2, 12) // 0.25) * 0.25)
            hist = p.groupby(["source", "bin"], as_index=False).size().rename(columns={"size": "n"})
            histogram(
                hist,
                "pChEMBL value",
                0.25,
                color="source",
                colors=source_colors(),
                title=f"pChEMBL of the linked values ({fmt(len(p))})",
            )

# --------------------------------------------------------------------------- direct measurements
with tabs[6]:
    st.caption(
        "Measurements that the sources attach to this PDB entry themselves, independent of "
        "the linking: PDBbind's affinity for the complex, and BindingDB records whose "
        "ligand–target pair lists this entry as a complex structure."
    )
    pdbbind = query(
        db,
        """SELECT trim(ad.comp_id) AS ligand, ad.type, ad.relation, ad.value, ad.units,
                  ad.standard_type, ad.standard_value, ad.standard_units, ad.pchembl_value,
                  m.smiles
           FROM core.activity_entries e
           JOIN core.activity_entry_details ad USING (activity_entry_id)
           JOIN core.activity_molecules m USING (activity_molecule_id)
           WHERE e.pdbbind_pdb_id = :p""",
        P,
    )
    st.markdown(f"**PDBbind** ({len(pdbbind)})" if licensed() else "**PDBbind**")
    pdbbind_hidden_note("PDBbind's measurements for this entry")
    if not pdbbind.empty:
        show_table(pdbbind, key="pdb_pdbbind")
    rs = optional(
        """SELECT reactant_set_id FROM bindingdb_staging.reactant_sets
           WHERE complex_pdb_ids ~ ('\\m' || :p || '\\M')""",
        P,
    )
    bdb = pd.DataFrame()
    if not rs.empty:
        bdb = query(
            db,
            """SELECT e.bindingdb_reactant_set_id, t.name AS target,
                      ad.standard_type, ad.standard_relation, ad.standard_value,
                      ad.standard_units, ad.pchembl_value, m.smiles
               FROM core.activity_entries e
               JOIN core.activity_entry_details ad USING (activity_entry_id)
               JOIN core.activity_targets t USING (activity_target_id)
               JOIN core.activity_molecules m USING (activity_molecule_id)
               WHERE e.bindingdb_reactant_set_id = ANY(:r)
               ORDER BY ad.standard_type, ad.standard_value""",
            {"r": [int(x) for x in rs.reactant_set_id]},
        )
    st.markdown(
        f"**BindingDB** ({len(rs)} reactant sets name {pdb}; {len(bdb)} of their measurements "
        "are in core. The others were left out by the build: ChEMBL imports (D18) or skipped "
        "rows)"
    )
    if not bdb.empty:
        show_table(bdb.head(300), key="pdb_bindingdb")
