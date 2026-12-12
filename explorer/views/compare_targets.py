"""Compare two targets: their sequences aligned with the differences listed, the stored BLAST
comparison, and the molecules or ligands they share."""

from __future__ import annotations

import re

import altair as alt
import pandas as pd
import streamlit as st
from Bio.Align import PairwiseAligner, substitution_matrices

from common import (
    MAIN,
    palette_color,
    pdb_entries_sql,
    query,
    show_table,
    sidebar,
    target_index,
    viridis,
)
from suggest import search_box

db = sidebar()
st.title("Compare targets")
st.caption(
    "Each box takes a ChEMBL target ID, UniProt accession, name, PDB ID (its structure targets), "
    "or a core key as `a:<activity_target_id>` / `s:<structure_target_id>`."
)

UNIPROT = r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"
ACT = """SELECT 'activity' AS side, t.activity_target_id AS target_id,
                coalesce(t.chembl_id || ' ', '') || t.name || ' [' || t.source || ', '
                || coalesce(t.target_type, '?') || ']' AS label
         FROM core.activity_targets t WHERE {} ORDER BY t.activity_target_id LIMIT 100"""
STR = """SELECT 'structure' AS side, e.structure_target_id AS target_id,
                'structure target ' || e.structure_target_id || ' · ' || {} AS label
         FROM {pdb_entries} e WHERE {} GROUP BY e.structure_target_id"""


def candidates(term: str) -> pd.DataFrame:
    if m := re.fullmatch(r"(?i)s:(\d+)", term):
        return query(
            db,
            STR.format(
                "count(DISTINCT e.pdb_id) || ' PDB entries'",
                "e.structure_target_id = :i",
                pdb_entries=pdb_entries_sql(db),
            ),
            {"i": int(m[1])},
        )
    if m := re.fullmatch(r"(?i)(?:a:|id:)?(\d+)", term):
        return query(db, ACT.format("t.activity_target_id = :i"), {"i": int(m[1])})
    if re.fullmatch(r"(?i)CHEMBL\d+", term):
        return query(db, ACT.format("t.chembl_id = :c"), {"c": term.upper()})
    if re.fullmatch(r"[0-9][A-Za-z0-9]{3}", term):
        chains = """(SELECT string_agg(DISTINCT c.auth_asym_id, ',')
                     FROM core.structure_target_sequences ts JOIN core.structure_chains c
                       USING (structure_sequence_id)
                     WHERE ts.structure_target_id = e.structure_target_id
                       AND c.pdb_id = :p)"""
        return query(
            db,
            STR.format(
                f"'{term.upper()} chains ' || coalesce({chains}, '?')",
                "e.pdb_id = :p",
                pdb_entries=pdb_entries_sql(db),
            ),
            {"p": term.upper()},
        )
    if re.fullmatch(UNIPROT, term.upper()):
        return query(
            db,
            ACT.format(
                """t.activity_target_id IN (SELECT activity_target_id
                   FROM core.activity_target_sequences WHERE accession = :a)"""
            ),
            {"a": term.upper()},
        )
    return query(db, ACT.format("(t.name ILIKE :q OR t.pref_name ILIKE :q)"), {"q": f"%{term}%"})


def pick(col, key: str, default: str) -> pd.Series | None:
    with col:
        term, _ = search_box(
            f"cmptgt_{key}",
            f"Target {key}",
            lambda: target_index(db),
            default=default,
            placeholder="a name, gene, ChEMBL ID, UniProt accession, PDB ID …",
        )
    if not term:
        return None
    df = candidates(term).reset_index(drop=True)
    if df.empty:
        col.warning("Nothing found.")
        return None
    i = col.selectbox(
        f"{len(df)} match(es)",
        range(len(df)),
        format_func=lambda i: df.label[i],
        key=f"cmptgt_pick_{key}_{term}",
    )
    return df.iloc[i]


left, right = st.columns(2)
a = pick(left, "A", "CHEMBL1862")
b = pick(right, "B", "CHEMBL4014")
if a is None or b is None:
    st.stop()
ida, idb = int(a.target_id), int(b.target_id)


# --------------------------------------------------------------------------- metadata
def info(row) -> dict:
    tid = int(row.target_id)
    if row.side == "activity":
        r = query(
            db,
            """
            SELECT t.source, t.chembl_id, t.name, t.pref_name, t.target_type, t.organism,
                   t.mutation, t.n_sequences,
              (SELECT count(*) FROM core.activity_entries e
               WHERE e.activity_target_id = t.activity_target_id) AS entries,
              (SELECT count(DISTINCT activity_molecule_id) FROM core.activity_entries e
               WHERE e.activity_target_id = t.activity_target_id) AS molecules,
              (SELECT count(*) FROM derived.target_links tl
               WHERE tl.activity_target_id = t.activity_target_id) AS linked_targets
            FROM core.activity_targets t WHERE t.activity_target_id = :t
            """,
            {"t": tid},
        ).iloc[0]
        return {"side": "activity", **r.to_dict()}
    r = query(
        db,
        f"""
        SELECT t.n_sequences,
          (SELECT count(*) FROM core.structure_entries e
           WHERE e.structure_target_id = t.structure_target_id) AS entries,
          (SELECT count(*) FROM {pdb_entries_sql(db)} e
           WHERE e.structure_target_id = t.structure_target_id) AS pdb_entries,
          (SELECT count(DISTINCT structure_molecule_id) FROM core.structure_entries e
           WHERE e.structure_target_id = t.structure_target_id) AS molecules,
          (SELECT string_agg(DISTINCT c.organisms, '; ') FROM core.structure_target_sequences ts
           JOIN core.structure_chains c USING (structure_sequence_id)
           WHERE ts.structure_target_id = t.structure_target_id) AS organism,
          (SELECT count(*) FROM derived.target_links tl
           WHERE tl.structure_target_id = t.structure_target_id) AS linked_targets
        FROM core.structure_targets t WHERE t.structure_target_id = :t
        """,
        {"t": tid},
    ).iloc[0]
    return {"side": "structure", **r.to_dict()}


table = pd.DataFrame({"A": info(a), "B": info(b)}).astype(str)
table.insert(0, "same", ["✓" if x == y else "✗" for x, y in zip(table.A, table.B)])
st.dataframe(table, width="stretch", height=38 + 35 * len(table))


# --------------------------------------------------------------------------- sequences
def sequences(row) -> pd.DataFrame:
    if row.side == "activity":
        sql = """SELECT s.activity_sequence_id AS sequence_id,
                        coalesce(ts.accession, 'sequence ' || s.activity_sequence_id)
                        || CASE WHEN ts.is_variant THEN ' (variant)' ELSE '' END AS label,
                        s.length, s.sequence
                 FROM core.activity_target_sequences ts JOIN core.activity_sequences s
                   USING (activity_sequence_id)
                 WHERE ts.activity_target_id = :t ORDER BY 1"""
    else:
        sql = """SELECT s.structure_sequence_id AS sequence_id,
                        coalesce((SELECT string_agg(x, ' ') FROM (
                          SELECT c.pdb_id || ':' || c.auth_asym_id AS x FROM core.structure_chains c
                          WHERE c.structure_sequence_id = s.structure_sequence_id
                          ORDER BY 1 LIMIT 3) y), 'sequence ' || s.structure_sequence_id) AS label,
                        s.length, s.sequence
                 FROM core.structure_target_sequences ts JOIN core.structure_sequences s
                   USING (structure_sequence_id)
                 WHERE ts.structure_target_id = :t ORDER BY 1"""
    return query(db, sql, {"t": int(row.target_id)})


@st.cache_data(show_spinner=False, max_entries=500)
def align(seq_a: str, seq_b: str) -> dict:
    """Global alignment with free end gaps, BLOSUM62, gaps -10/-0.5."""
    aligner = PairwiseAligner(
        mode="global",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-0.5,
        end_gap_score=0,
    )
    known = set(aligner.substitution_matrix.alphabet)
    seq_a = "".join(x if x in known else "X" for x in seq_a.upper())
    seq_b = "".join(x if x in known else "X" for x in seq_b.upper())
    aln = aligner.align(seq_a, seq_b)[0]
    ra, rb = aln[0], aln[1]
    matrix = aligner.substitution_matrix
    # Differences, numbered by each sequence; end overhangs are reported separately.
    columns = [i for i in range(len(ra)) if ra[i] != "-" and rb[i] != "-"]
    first, last = (columns[0], columns[-1]) if columns else (0, -1)
    diffs, pa, pb, i = [], 0, 0, 0
    pos_a, pos_b = [], []
    for x, y in zip(ra, rb):
        pa += x != "-"
        pb += y != "-"
        pos_a.append(pa)
        pos_b.append(pb)
    while i < len(ra):
        x, y = ra[i], rb[i]
        if first <= i <= last and x != y:
            if x != "-" and y != "-":
                diffs.append(
                    dict(
                        kind="substitution",
                        change=f"{x}{pos_a[i]}{y}",
                        position_a=pos_a[i],
                        position_b=pos_b[i],
                        length=1,
                    )
                )
                i += 1
                continue
            j = i
            while j <= last and (ra[j] == "-") == (x == "-") and (ra[j] == "-" or rb[j] == "-"):
                j += 1
            if x == "-":
                diffs.append(
                    dict(
                        kind="insertion in B",
                        change=f"ins {rb[i:j]}",
                        position_a=pos_a[i],
                        position_b=pos_b[i],
                        length=j - i,
                    )
                )
            else:
                diffs.append(
                    dict(
                        kind="deletion in B",
                        change=f"del {ra[i:j]}",
                        position_a=pos_a[i],
                        position_b=pos_b[i],
                        length=j - i,
                    )
                )
            i = j
            continue
        i += 1
    identical = sum(x == y and x != "-" for x, y in zip(ra, rb))
    aligned = sum(x != "-" and y != "-" for x, y in zip(ra, rb))
    similar = sum(x != "-" and y != "-" and matrix[x][y] > 0 for x, y in zip(ra, rb))
    return dict(
        a=ra,
        b=rb,
        pos_a=pos_a,
        pos_b=pos_b,
        diffs=diffs,
        identity=100 * identical / max(aligned, 1),
        similarity=100 * similar / max(aligned, 1),
        coverage=100 * aligned / max(min(len(seq_a), len(seq_b)), 1),
        overhang=dict(
            a_start=pos_a[first] - 1 if columns else len(seq_a),
            b_start=pos_b[first] - 1 if columns else len(seq_b),
            a_end=len(seq_a) - pos_a[last] if columns else 0,
            b_end=len(seq_b) - pos_b[last] if columns else 0,
        ),
    )


def alignment_html(r: dict, width: int = 60) -> str:
    rows = []
    for s in range(0, len(r["a"]), width):
        ca, cb = r["a"][s : s + width], r["b"][s : s + width]
        la, lb, mid = [], [], []
        for x, y in zip(ca, cb):
            if x == "-" or y == "-":
                style = "color:#999"
                m = " "
            elif x == y:
                style, m = "", "|"
            else:
                style, m = f"background:{viridis(1.0)};color:#000", " "
            la.append(f'<span style="{style}">{x}</span>' if style else x)
            lb.append(f'<span style="{style}">{y}</span>' if style else y)
            mid.append(m)
        # Number of the first residue shown on the line (the next one if it starts with a gap).
        na = r["pos_a"][s] + (r["a"][s] == "-")
        nb = r["pos_b"][s] + (r["b"][s] == "-")
        rows.append(f"A {na:>5} {''.join(la)}\n        {''.join(mid)}\nB {nb:>5} {''.join(lb)}\n")
    return (
        '<pre style="font-size:13px;line-height:1.25;white-space:pre;overflow-x:auto">'
        + "\n".join(rows)
        + "</pre>"
    )


st.subheader("Sequences")
sa, sb = sequences(a), sequences(b)
if sa.empty or sb.empty:
    st.info("One of the targets has no sequence.")
else:
    pairs = [(i, j) for i in range(min(len(sa), 10)) for j in range(min(len(sb), 10))]
    with st.spinner("Aligning …"):
        results = {(i, j): align(sa.sequence[i], sb.sequence[j]) for i, j in pairs}
    if len(pairs) > 1:
        grid = pd.DataFrame(
            [
                dict(
                    A=sa.label[i],
                    B=sb.label[j],
                    identity=round(r["identity"], 1),
                    coverage=round(r["coverage"], 1),
                    differences=len(r["diffs"]),
                )
                for (i, j), r in results.items()
            ]
        )
        st.caption("Every sequence pair (at most 10 × 10); pick one below to see its alignment.")
        st.dataframe(grid, hide_index=True)
    i, j = st.selectbox(
        "Sequence pair",
        pairs,
        format_func=lambda p: (
            f"{sa.label[p[0]]} ({sa.length[p[0]]} aa)  ×  {sb.label[p[1]]} ({sb.length[p[1]]} aa)"
        ),
    )
    r = results[(i, j)]
    c = st.columns(4)
    c[0].metric("Identity", f"{r['identity']:.1f} %", border=True)
    c[1].metric("Similarity", f"{r['similarity']:.1f} %", border=True)
    c[2].metric("Coverage of the shorter", f"{r['coverage']:.1f} %", border=True)
    c[3].metric("Differences", len(r["diffs"]), border=True)
    oh = r["overhang"]
    st.caption(
        "Global alignment with free end gaps (BLOSUM62, gap −10/−0.5); not the BLAST numbers of "
        f"the D3 rule. Unaligned ends: A {oh['a_start']} N-terminal / {oh['a_end']} C-terminal, "
        f"B {oh['b_start']} / {oh['b_end']} residues."
    )
    if r["diffs"]:
        diffs = pd.DataFrame(r["diffs"])
        numbering = st.radio("Number substitutions in", ["A", "B"], horizontal=True)
        subs = diffs[diffs.kind == "substitution"]
        if numbering == "A":
            labels = subs.change.tolist()
        else:  # same change, written from B's side: B residue, B position, A residue
            labels = [f"{c[-1]}{p}{c[0]}" for c, p in zip(subs.change, subs.position_b)]
        if labels:
            arrow = "A → B" if numbering == "A" else "B → A"
            st.markdown(
                f"**Substitutions ({arrow}, numbered in {numbering}):** " + " ".join(labels[:300])
            )
        with st.expander(f"All differences ({len(diffs)})"):
            st.dataframe(diffs, hide_index=True)
    with st.expander("Alignment", expanded=len(r["a"]) <= 1500):
        st.html(alignment_html(r))

    # Stored BLAST comparison (only structure × activity pairs are searched).
    if {a.side, b.side} == {"structure", "activity"}:
        s_id, a_id = (ida, idb) if a.side == "structure" else (idb, ida)
        tl = query(
            db,
            "SELECT * FROM derived.target_links WHERE structure_target_id = :s AND "
            "activity_target_id = :a",
            {"s": s_id, "a": a_id},
        )
        st.markdown(
            "**Target link (D3):** "
            + ("yes" if not tl.empty else "no, the pair does not pass the D3 rule")
        )
        if not tl.empty:
            st.dataframe(tl, hide_index=True)
        s_seqs = (sa if a.side == "structure" else sb).sequence_id.tolist()
        a_seqs = (sa if a.side == "activity" else sb).sequence_id.tolist()
        sm = query(
            db,
            """SELECT structure_sequence_id, activity_sequence_id, identity, shorter_coverage,
                      evalue, bit_score, n_hsps, is_linked
               FROM derived.sequence_matches
               WHERE structure_sequence_id = ANY(:s) AND activity_sequence_id = ANY(:a)""",
            {"s": [int(x) for x in s_seqs], "a": [int(x) for x in a_seqs]},
        )
        st.caption("Stored BLAST matches between their sequences (derived.sequence_matches):")
        st.dataframe(sm, hide_index=True)

# --------------------------------------------------------------------------- shared molecules
st.subheader("Shared molecules")
if a.side == b.side == "activity":
    m = query(
        db,
        """
        SELECT e.activity_molecule_id,
          count(*) FILTER (WHERE e.activity_target_id = :a) AS n_a,
          count(*) FILTER (WHERE e.activity_target_id = :b) AS n_b,
          percentile_cont(0.5) WITHIN GROUP (ORDER BY d.pchembl_value)
            FILTER (WHERE e.activity_target_id = :a) AS pchembl_a,
          percentile_cont(0.5) WITHIN GROUP (ORDER BY d.pchembl_value)
            FILTER (WHERE e.activity_target_id = :b) AS pchembl_b
        FROM core.activity_entries e JOIN core.activity_entry_details d USING (activity_entry_id)
        WHERE e.activity_target_id IN (:a, :b)
        GROUP BY 1
        """,
        {"a": ida, "b": idb},
    )
    both = m[(m.n_a > 0) & (m.n_b > 0)].copy()
    c = st.columns(4)
    c[0].metric("Molecules of A", f"{int((m.n_a > 0).sum()):,}", border=True)
    c[1].metric("Molecules of B", f"{int((m.n_b > 0).sum()):,}", border=True)
    c[2].metric("Measured on both", f"{len(both):,}", border=True)
    both["delta (B − A)"] = (both.pchembl_b - both.pchembl_a).round(2)
    paired = both.dropna(subset=["pchembl_a", "pchembl_b"])
    c[3].metric("With pChEMBL on both", f"{len(paired):,}", border=True)
    if not paired.empty:
        lo = float(min(paired.pchembl_a.min(), paired.pchembl_b.min())) - 0.2
        hi = float(max(paired.pchembl_a.max(), paired.pchembl_b.max())) + 0.2
        scale = alt.Scale(domain=[lo, hi])
        points = (
            alt.Chart(paired.head(20_000))
            .mark_circle(size=40, opacity=0.5, color=palette_color(MAIN))
            .encode(
                x=alt.X("pchembl_a:Q", title="median pChEMBL on A", scale=scale),
                y=alt.Y("pchembl_b:Q", title="median pChEMBL on B", scale=scale),
                tooltip=[
                    "activity_molecule_id",
                    "pchembl_a",
                    "pchembl_b",
                    "delta (B − A)",
                    "n_a",
                    "n_b",
                ],
            )
        )
        diag = (
            alt.Chart(pd.DataFrame({"x": [lo, hi]}))
            .mark_line(color="#999", strokeDash=[4, 4])
            .encode(x="x:Q", y="x:Q")
        )
        left, right = st.columns([1, 1])
        with left:
            st.altair_chart(points + diag, width="stretch", height=420)
        with right:
            r = paired[["pchembl_a", "pchembl_b"]].corr().iat[0, 1] if len(paired) > 2 else None
            st.markdown(
                f"Median Δ (B − A): **{paired['delta (B − A)'].median():+.2f}**  \n"
                f"Pearson r: **{r:.2f}**"
                if r is not None
                else ""
            )
            st.caption("Above the diagonal: more potent on B. Hover a point for the molecule.")
    top = both.sort_values("delta (B − A)", key=abs, ascending=False, na_position="last")
    top = top.head(200)
    if not top.empty:
        mols = query(
            db,
            """SELECT m.activity_molecule_id,
                      (SELECT string_agg(DISTINCT coalesce(s.chembl_id, 'CCD ' || trim(s.comp_id),
                               'BDBM' || s.bindingdb_monomer_id), ', ')
                       FROM core.activity_molecule_sources s
                       WHERE s.activity_molecule_id = m.activity_molecule_id) AS ids, m.smiles
               FROM core.activity_molecules m WHERE m.activity_molecule_id = ANY(:i)""",
            {"i": [int(x) for x in top.activity_molecule_id]},
        )
        st.markdown("**Shared molecules, largest |Δ| first** (at most 200)")
        show_table(top.merge(mols, on="activity_molecule_id"), key="cmp_shared")
elif a.side == b.side == "structure":
    m = query(
        db,
        """
        SELECT e.structure_molecule_id,
          (SELECT string_agg(trim(s.comp_id), ', ') FROM core.structure_molecule_sources s
           WHERE s.structure_molecule_id = e.structure_molecule_id) AS ccd,
          string_agg(DISTINCT e.pdb_id, ' ') FILTER (WHERE e.structure_target_id = :a) AS pdb_a,
          string_agg(DISTINCT e.pdb_id, ' ') FILTER (WHERE e.structure_target_id = :b) AS pdb_b,
          sm.smiles
        FROM core.structure_entries e JOIN core.structure_molecules sm USING (structure_molecule_id)
        WHERE e.structure_target_id IN (:a, :b)
        GROUP BY e.structure_molecule_id, sm.smiles
        """,
        {"a": ida, "b": idb},
    )
    both = m[m.pdb_a.notna() & m.pdb_b.notna()]
    c = st.columns(3)
    c[0].metric("Ligands of A", int(m.pdb_a.notna().sum()), border=True)
    c[1].metric("Ligands of B", int(m.pdb_b.notna().sum()), border=True)
    c[2].metric("Ligands in both", len(both), border=True)
    if not both.empty:
        show_table(both.head(200), key="cmp_ligands")
else:
    s_id, a_id = (ida, idb) if a.side == "structure" else (idb, ida)
    el = query(
        db,
        """
        SELECT d.pdb_id, trim(d.comp_id) AS ligand, lt.name AS link_type, d.is_best_link,
               d.chembl_activity_id, d.bindingdb_reactant_set_id, d.pdbbind_pdb_id,
               ad.standard_type, ad.standard_relation, ad.standard_value, ad.standard_units,
               ad.pchembl_value, d.has_site_mutation, d.site_mutations, am.smiles AS activity_smiles
        FROM derived.entry_link_details d
        JOIN derived.molecule_link_types lt USING (molecule_link_type_id)
        JOIN core.activity_entry_details ad ON ad.activity_entry_id = d.activity_entry_id
        JOIN core.activity_molecules am ON am.activity_molecule_id = d.activity_molecule_id
        WHERE d.structure_target_id = :s AND d.activity_target_id = :a
        ORDER BY d.molecule_link_type_id, d.entry_link_id LIMIT 200
        """,
        {"s": s_id, "a": a_id},
    )
    st.markdown(f"**Entry links between the two targets:** {len(el)} (at most 200 shown)")
    if not el.empty:
        show_table(el, key="cmp_entry_links")
