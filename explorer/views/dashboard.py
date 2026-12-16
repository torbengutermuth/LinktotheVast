"""Dashboard: what is in the database, at a glance."""

from __future__ import annotations

import pandas as pd
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Descriptors

from common import (
    bar_chart,
    fmt,
    histogram,
    licensed,
    link_types,
    metric,
    pdb_entries_sql,
    pdbbind_hidden_note,
    side_colors,
    sidebar,
    source_colors,
    stats,
    tier,
)

db = sidebar()
st.title("LinktotheVast")

# --------------------------------------------------------------------------- build info
info = stats(db, "SELECT side, key, value FROM core.build_info")
get = {(r.side, r.key): r.value for r in info.itertuples()}
parts = [
    f"activity build {get.get(('activity', 'built_at'), '?')[:16]}",
    f"structure build {get.get(('structure', 'built_at'), '?')[:16]}",
    f"PDB {get.get(('structure', 'pdb_release'), '?')}",
    get.get(("activity", "chembl_version"), "ChEMBL ?"),
    f"BindingDB {get.get(('activity', 'bindingdb_release'), '–')}",
    f"PDBbind {get.get(('activity', 'pdbbind_release'), '–')}" if licensed() else None,
    f"sample: {get.get(('activity', 'sample'), '?')}",
]
st.caption(" · ".join(p for p in parts if p))
pdbbind_hidden_note("PDBbind entries, molecules, targets and links")

# --------------------------------------------------------------------------- counts
counts = stats(
    db,
    f"""
    SELECT
      (SELECT count(*) FROM {pdb_entries_sql(db)} p) AS all_pdb_entries,
      (SELECT count(DISTINCT pdb_id) FROM core.structure_entries) AS pdb_entries,
      (SELECT count(*) FROM core.structure_entries) AS structure_entries,
      (SELECT count(*) FROM core.structure_ligand_instances) AS ligand_instances,
      (SELECT count(*) FROM core.structure_molecules) AS structure_molecules,
      (SELECT count(*) FROM core.structure_targets) AS structure_targets,
      (SELECT count(*) FROM core.structure_sequences) AS structure_sequences,
      (SELECT count(*) FROM core.activity_entries) AS activity_entries,
      (SELECT count(*) FROM core.activity_molecules) AS activity_molecules,
      (SELECT count(*) FROM core.activity_targets) AS activity_targets,
      (SELECT count(*) FROM core.activity_sequences) AS activity_sequences,
      (SELECT count(*) FROM core.activity_assays) AS activity_assays,
      (SELECT count(*) FROM core.activity_documents) AS activity_documents
    """,
).iloc[0]
by_source = stats(
    db,
    """
    SELECT s.source,
      (SELECT count(*) FROM core.activity_entries e WHERE e.source = s.source) AS entries,
      (SELECT count(*) FROM core.activity_molecules m WHERE m.source = s.source) AS molecules,
      (SELECT count(*) FROM core.activity_targets t WHERE t.source = s.source) AS targets
    FROM (SELECT DISTINCT source FROM core.activity_targets) s
    ORDER BY entries DESC
    """,
)

st.subheader("Entries")
left, right = st.columns(2, gap="large")
with left:
    st.markdown("**Structure side** (PDB)")
    c = st.columns(3)
    metric(
        c[0],
        "PDB entries with a ligand",
        counts.pdb_entries,
        help="PDB entries with at least one structure entry: a ligand that is not excluded "
        "(unwanted-ligand list), standardizes to a linkable part, and sits in an entry with a "
        "protein chain. Entries with no ligand, or only ions and buffer/cryo additives, have none.",
    )
    metric(c[1], "Ligand × target entries", counts.structure_entries)
    metric(c[2], "Ligand instances", counts.ligand_instances)
    c = st.columns(3)
    metric(c[0], "Unique molecules", counts.structure_molecules)
    metric(
        c[1],
        "Targets",
        counts.structure_targets,
        help=f"Protein sequence sets of {fmt(counts.all_pdb_entries)} PDB entries: every entry "
        "with a protein chain, also those without a usable ligand (D23), which get target links "
        "but no entry links.",
    )
    metric(c[2], "Unique sequences", counts.structure_sequences)
with right:
    st.markdown("**Activity side** (ChEMBL, BindingDB" + (", PDBbind)" if licensed() else ")"))
    c = st.columns(3)
    metric(c[0], "Activity entries", counts.activity_entries)
    metric(c[1], "Assays", counts.activity_assays)
    metric(c[2], "Documents", counts.activity_documents)
    c = st.columns(3)
    metric(c[0], "Unique molecules", counts.activity_molecules)
    metric(c[1], "Targets", counts.activity_targets)
    metric(c[2], "Unique sequences", counts.activity_sequences)
    st.dataframe(
        by_source.assign(**{c: by_source[c].map(fmt) for c in ("entries", "molecules", "targets")}),
        hide_index=True,
        width="stretch",
    )

# --------------------------------------------------------------------------- links
st.subheader("Links")
mol_links = stats(
    db,
    """
    SELECT lt.name AS link_type, lt.molecule_link_type_id, count(*) AS n
    FROM derived.molecule_links JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
    GROUP BY 1, 2 ORDER BY 2
    """,
)
mol_linked = stats(
    db,
    """SELECT count(DISTINCT structure_molecule_id) AS s, count(DISTINCT activity_molecule_id) AS a
       FROM derived.molecule_links""",
).iloc[0]
tgt = stats(
    db,
    """
    SELECT count(*) AS n, count(DISTINCT structure_target_id) AS s,
           count(DISTINCT activity_target_id) AS a,
           (SELECT count(*) FROM derived.sequence_matches WHERE is_linked) AS seq_pairs
    FROM derived.target_links
    """,
).iloc[0]
entry = stats(
    db,
    """
    SELECT lt.name AS link_type, d.activity_source AS source, d.target_type,
           d.is_best_link, d.has_site_mutation, count(*) AS n
    FROM derived.entry_link_details d JOIN derived.molecule_link_types lt
      USING (molecule_link_type_id)
    GROUP BY 1, 2, 3, 4, 5
    """,
)
entry_distinct = stats(
    db,
    """
    SELECT count(DISTINCT pdb_id) AS pdb, count(DISTINCT structure_entry_id) AS s_entries,
           count(DISTINCT activity_entry_id) AS a_entries,
           count(DISTINCT structure_molecule_id) AS s_mol,
           count(DISTINCT activity_molecule_id) AS a_mol,
           count(DISTINCT activity_target_id) AS a_tgt
    FROM derived.entry_link_details
    """,
).iloc[0]

c = st.columns(6)
metric(c[0], "Molecule links", mol_links.n.sum())
metric(c[1], "Target links", tgt.n, help="structure target × activity target")
metric(c[2], "Sequence links", tgt.seq_pairs, help="D3 rule passed")
metric(c[3], "Entry links", entry.n.sum())
metric(c[4], "Best entry links", entry[entry.is_best_link].n.sum())
metric(
    c[5], "Binding-site mutation", entry[entry.has_site_mutation.fillna(False).astype(bool)].n.sum()
)
c = st.columns(6)
metric(c[0], "Linked str. molecules", mol_linked.s)
metric(c[1], "Linked act. molecules", mol_linked.a)
metric(c[2], "Linked PDB entries", entry_distinct.pdb)
metric(c[3], "Linked act. entries", entry_distinct.a_entries)
metric(c[4], "Entry-linked molecules", entry_distinct.a_mol)
metric(c[5], "Entry-linked targets", entry_distinct.a_tgt)

#: Link types most specific first (the level order of D2), not by count, in every chart.
level_order = link_types(db)
left, mid, right = st.columns(3, gap="large")
with left:
    bar_chart(
        mol_links,
        "link_type",
        sort=level_order,
        log=True,
        title="Molecule links by type (log scale)",
    )
    st.dataframe(
        mol_links[["link_type"]].assign(links=mol_links.n.map(fmt)),
        hide_index=True,
        width="stretch",
    )
with mid:
    by_type = entry.groupby(["link_type", "source"], as_index=False).n.sum()
    bar_chart(
        by_type,
        "link_type",
        color="source",
        colors=source_colors(),
        sort=level_order,
        title="Entry links by link type",
    )
    best = entry[entry.is_best_link].groupby(["link_type", "source"], as_index=False).n.sum()
    bar_chart(
        best,
        "link_type",
        color="source",
        colors=source_colors(),
        sort=level_order,
        title="Best entry links by link type",
    )
with right:
    # Both are percentages up to 100 inclusive; least() puts 100 % into the last bin
    # (99–100, 98–100) instead of a bin of its own that would end at 101 or 102.
    ident = stats(
        db,
        """SELECT least(floor(best_identity), 99)::float AS bin, count(*) AS n
           FROM derived.target_links GROUP BY 1 ORDER BY 1""",
    )
    histogram(
        ident,
        ["best sequence identity (%)", "last bin 99–100 includes 100"],
        1,
        title="Target links: identity",
    )
    cov = stats(
        db,
        """SELECT least(floor(best_coverage / 2) * 2, 98)::float AS bin, count(*) AS n
           FROM derived.target_links GROUP BY 1 ORDER BY 1""",
    )
    histogram(
        cov,
        ["coverage of the shorter sequence (%)", "last bin 98–100 includes 100"],
        2,
        title="Target links: coverage",
    )

# --------------------------------------------------------------------------- targets
st.subheader("Targets")
left, mid, right = st.columns(3, gap="large")
with left:
    types = stats(
        db,
        """SELECT coalesce(target_type, '(none)') AS target_type, source, count(*) AS n
           FROM core.activity_targets GROUP BY 1, 2""",
    )
    bar_chart(
        types, "target_type", color="source", colors=source_colors(), title="Activity target types"
    )
with mid:
    linked_types = entry.groupby(["target_type", "source"], as_index=False).n.sum()
    linked_types["target_type"] = linked_types.target_type.fillna("(none)")
    bar_chart(
        linked_types,
        "target_type",
        color="source",
        colors=source_colors(),
        title="Entry links by activity target type",
    )
with right:
    nseq = stats(
        db,
        """
        SELECT 'structure' AS side, least(n_sequences, 10) AS k, count(*) AS n
        FROM core.structure_targets GROUP BY 1, 2
        UNION ALL
        SELECT 'activity', least(n_sequences, 10), count(*) FROM core.activity_targets GROUP BY 1, 2
        """,
    )
    nseq["sequences per target"] = nseq.k.map(lambda k: "≥ 10" if k >= 10 else str(k))
    bar_chart(
        nseq,
        "sequences per target",
        color="side",
        colors=side_colors(),
        horizontal=False,
        sort=[str(i) for i in range(1, 10)] + ["≥ 10"],
        title="Sequences per target",
    )

# --------------------------------------------------------------------------- molecules
st.subheader("Molecules")


@st.cache_data(
    ttl=6 * 3600, max_entries=50, show_spinner="Computing molecular weights on a sample …"
)
def mw_sample(
    role: str, db: str, side: str, n_entries: int, source: str, target: int = 10_000
) -> pd.DataFrame:
    """Molecular weight of the largest linkable part, for every k-th entry of one source
    (about ``target`` entries; all of a smaller source).

    One sample per source, so that PDBbind (16,000 entries) isn't lost among ChEMBL's 11
    million. ``role`` (the tier) only keys the cache (stats() reads it from the session): a
    public session must not get the licensed sample. Every k-th key instead of TABLESAMPLE,
    because public sessions read views, which can't be sampled."""
    k = max(1, n_entries // target)
    if side == "activity":
        sql = f"""
        SELECT e.source, (SELECT p.smiles FROM core.activity_molecule_parts p
                          WHERE p.activity_molecule_id = e.activity_molecule_id AND p.is_linkable
                          ORDER BY p.n_heavy_atoms DESC LIMIT 1) AS smiles
        FROM core.activity_entries e
        WHERE e.source = :source AND e.activity_entry_id % {k} = 0"""
    else:
        sql = f"""
        SELECT 'pdb' AS source, (SELECT p.smiles FROM core.structure_molecule_parts p
                          WHERE p.structure_molecule_id = e.structure_molecule_id AND p.is_linkable
                          ORDER BY p.n_heavy_atoms DESC LIMIT 1) AS smiles
        FROM core.structure_entries e WHERE e.structure_entry_id % {k} = 0"""
    df = stats(db, sql, {"source": source}).dropna()
    weights = {}
    for smi in df.smiles.unique():
        mol = Chem.MolFromSmiles(smi)
        weights[smi] = Descriptors.MolWt(mol) if mol is not None else None
    df["mw"] = df.smiles.map(weights)
    df = df.dropna(subset=["mw"])
    df["bin"] = (df.mw.clip(upper=1500) // 25) * 25
    return df.groupby(["source", "bin"], as_index=False).size().rename(columns={"size": "n"})


entries_per_source = stats(
    db, "SELECT source, count(*) AS n FROM core.activity_entries GROUP BY 1 ORDER BY 1"
)
left, mid, right = st.columns(3, gap="large")
with left:
    mw_s = mw_sample(tier(), db, "structure", int(counts.structure_entries), "pdb", 20_000)
    histogram(
        mw_s,
        "molecular weight (Da), ≥ 1500 in the last bin",
        25,
        bar_color=side_colors()["structure"],
        title=f"Structure entries: MW (sample of {fmt(mw_s.n.sum())})",
    )
with mid:
    mw_a = pd.concat(
        [
            mw_sample(tier(), db, "activity", int(r.n), r.source)
            for r in entries_per_source.itertuples()
        ]
    )
    histogram(
        mw_a,
        "molecular weight (Da), ≥ 1500 in the last bin",
        25,
        color="source",
        colors=source_colors(),
        title="Activity entries: MW (sample per source)",
        share=True,
    )
    st.caption(
        "About 10,000 entries per source (all of a smaller one; sample size in the legend), "
        "each source as a share of its own sample."
    )
with right:
    heavy = stats(
        db,
        """
        SELECT 'structure' AS side, least(h, 100)::float AS bin, count(*) AS n FROM (
          SELECT max(n_heavy_atoms) AS h FROM core.structure_molecule_parts WHERE is_linkable
          GROUP BY structure_molecule_id) x GROUP BY 1, 2
        UNION ALL
        SELECT 'activity', least(h, 100)::float, count(*) FROM (
          SELECT max(n_heavy_atoms) AS h FROM core.activity_molecule_parts WHERE is_linkable
          GROUP BY activity_molecule_id) x GROUP BY 1, 2
        """,
    )
    side = st.radio("Side", ["activity", "structure"], horizontal=True, key="heavy_side")
    histogram(
        heavy[heavy.side == side],
        ["heavy atoms of the largest linkable part", "≥ 100 in the last bin"],
        1,
        bar_color=side_colors()[side],
        title="Unique molecules: heavy atoms",
    )

flags = stats(
    db,
    """
    SELECT 'structure' AS side, count(*) FILTER (WHERE is_mixture) AS mixtures,
           count(*) FILTER (WHERE n_linkable_parts > 1) AS several_linkable_parts
    FROM core.structure_molecules
    UNION ALL
    SELECT 'activity', count(*) FILTER (WHERE is_mixture),
           count(*) FILTER (WHERE n_linkable_parts > 1)
    FROM core.activity_molecules
    """,
)
st.caption(
    " · ".join(
        f"{r.side}: {fmt(r.mixtures)} mixtures, {fmt(r.several_linkable_parts)} with several "
        "linkable parts"
        for r in flags.itertuples()
    )
)

# --------------------------------------------------------------------------- activity values
st.subheader("Activity values")
left, right = st.columns([2, 1], gap="large")
with left:
    pchembl = stats(
        db,
        """
        SELECT e.source, floor(greatest(least(d.pchembl_value, 12), 2) / 0.2) * 0.2::float AS bin,
               count(*) AS n
        FROM core.activity_entry_details d JOIN core.activity_entries e USING (activity_entry_id)
        WHERE d.pchembl_value IS NOT NULL GROUP BY 1, 2
        """,
    )
    pchembl["bin"] = pchembl["bin"].astype(float)
    as_share = (
        st.radio(
            "Show",
            ["share per source", "counts (stacked)"],
            horizontal=True,
            key="pchembl_share",
            help="Stacked counts are dominated by ChEMBL; PDBbind's 16,000 values are "
            "about 0.3 % of them and don't show as bars.",
        )
        == "share per source"
    )
    histogram(
        pchembl,
        "pChEMBL value (clipped to 2–12)",
        0.2,
        color="source",
        colors=source_colors(),
        title=f"pChEMBL values ({fmt(pchembl.n.sum())} entries with one)",
        share=as_share,
    )
with right:
    stypes = stats(
        db,
        """SELECT coalesce(standard_type, '(none)') AS standard_type, count(*) AS n
           FROM core.activity_entry_details GROUP BY 1 ORDER BY 2 DESC LIMIT 15""",
    )
    bar_chart(stypes, "standard_type", title="Top 15 standard types")

# --------------------------------------------------------------------------- sequences, PDB
st.subheader("Sequences and structures")
left, mid, right = st.columns(3, gap="large")
seq = stats(
    db,
    """
    SELECT 'structure' AS side, floor(least(length, 2000) / 20) * 20::float AS bin, count(*) AS n
    FROM core.structure_sequences GROUP BY 1, 2
    UNION ALL
    SELECT 'activity', floor(least(length, 2000) / 20) * 20::float, count(*)
    FROM core.activity_sequences GROUP BY 1, 2
    """,
)
with left:
    histogram(
        seq[seq.side == "structure"],
        "residues (≥ 2000 in the last bin)",
        20,
        bar_color=side_colors()["structure"],
        title="Structure sequence lengths",
    )
with mid:
    histogram(
        seq[seq.side == "activity"],
        "residues (≥ 2000 in the last bin)",
        20,
        title="Activity sequence lengths",
    )
with right:
    try:
        res = stats(
            db,
            """
            SELECT floor(least(p.resolution, 5) / 0.1) * 0.1::float AS bin, count(*) AS n
            FROM pdb_staging.entries p
            WHERE p.entry_id IN (SELECT DISTINCT pdb_id FROM core.structure_entries)
              AND p.resolution IS NOT NULL
            GROUP BY 1
            """,
        )
        res["bin"] = res["bin"].astype(float)
        histogram(
            res,
            "resolution (Å, ≥ 5 in the last bin)",
            0.1,
            title="Resolution (PDB entries)",
        )
        methods = stats(
            db,
            """
            SELECT coalesce(p.experimental_method, '(none)') AS method, count(*) AS n
            FROM pdb_staging.entries p
            WHERE p.entry_id IN (SELECT DISTINCT pdb_id FROM core.structure_entries)
            GROUP BY 1
            """,
        )
        bar_chart(methods, "method", title="Experimental methods")
    except Exception as exc:  # noqa: BLE001 - pdb_staging is optional in a sample database
        st.info(f"No PDB metadata (pdb_staging.entries): {type(exc).__name__}")
