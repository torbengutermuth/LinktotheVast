"""PDB entry: everything known about one PDB code. Its ligands (kept or not, and why), chains
and targets, the activity targets and molecules it links to, the assays and documents behind
those links, and the activity values by type."""

from __future__ import annotations

import re

import pandas as pd
import streamlit as st

from common import (
    bar_chart,
    fmt,
    histogram,
    licensed,
    link_types,
    link_types_key,
    metric,
    pdbbind_hidden_note,
    query,
    show_table,
    sidebar,
    source_colors,
)

db, _ = sidebar()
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
c = st.columns([2, 3, 1])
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
best = c[2].checkbox("Best links only", key="pdb_best")

where = ["d.pdb_id = :p", "lt.name = ANY(:types)"]
params = {"p": pdb, "types": types}
if ligand != "all":
    where.append("trim(d.comp_id) = :lig")
    params["lig"] = ligand
if best:
    where.append("d.is_best_link")
LINKS = f"""
SELECT d.*, lt.name AS link_type FROM derived.entry_link_details d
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
    SELECT count(*) AS links, count(*) FILTER (WHERE is_best_link) AS best,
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
        "Ligands",
        "Chains & targets",
        "Linked molecules",
        "Assays",
        "Activity values",
        "Direct measurements",
    ]
)

# --------------------------------------------------------------------------- ligands
with tabs[0]:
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
with tabs[1]:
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
        """
        SELECT tl.structure_target_id, t.activity_target_id, t.source, t.chembl_id, t.name,
               t.target_type, t.organism, tl.best_identity, tl.best_coverage, tl.best_evalue,
               (SELECT count(*) FROM derived.entry_link_details d
                WHERE d.pdb_id = :p AND d.activity_target_id = t.activity_target_id)
                 AS entry_links_here,
               (SELECT count(*) FROM derived.entry_link_details d
                WHERE d.pdb_id = :p AND d.activity_target_id = t.activity_target_id
                  AND d.is_best_link) AS best_links_here
        FROM derived.target_links tl JOIN core.activity_targets t USING (activity_target_id)
        WHERE tl.structure_target_id IN (SELECT structure_target_id FROM core.structure_entries
                                         WHERE pdb_id = :p)
        ORDER BY entry_links_here DESC, tl.best_bit_score DESC
        """,
        P,
    )
    st.caption(
        f"{len(tl)} activity targets pass the sequence rule; "
        f"{int((tl.entry_links_here > 0).sum()) if not tl.empty else 0} of them have entry "
        "links here (a linked target only gives entry links when a molecule also links)."
    )
    st.dataframe(tl, hide_index=True)

# --------------------------------------------------------------------------- linked molecules
with tabs[2]:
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
with tabs[3]:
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
with tabs[4]:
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
with tabs[5]:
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
