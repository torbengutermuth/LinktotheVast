"""Search-as-you-type for the molecule and target search fields.

Most visitors don't know which identifiers exist (CHEMBL941, STI, P00519, VASTMOL…), so
the search fields suggest names while one types: ChEMBL's preferred names and synonyms and
the CCD's component names for molecules; ChEMBL and BindingDB target names and UniProt
genes and protein names for targets. A suggestion fills in the identifier it stands for
(and the search mode, so that a CCD code like ``000`` is not read as a BindingDB ID); Enter
searches the typed text itself, so SMILES, InChIKeys and IDs still work.

The names are read once per database and tier and searched in memory (about 250,000
molecule names, 40,000 target names): a substring search in pandas takes some tens of
milliseconds, while ``ILIKE '%…%'`` over ChEMBL's synonyms has no index to use.
:func:`rank` is pure, so the ordering is unit-tested without a database or Streamlit.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

COLUMNS = ["text", "label", "term", "mode", "weight"]
LIMIT = 12
MIN_LENGTH = 2
LABEL_LENGTH = 70


def shorten(names: pd.Series, length: int = LABEL_LENGTH) -> pd.Series:
    """Names cut to ``length`` characters (with …), for one line in the suggestion list."""
    names = names.fillna("").astype(str)
    return names.where(names.str.len() <= length, names.str[: length - 1].str.rstrip() + "…")


def make_index(frames: list[pd.DataFrame]) -> pd.DataFrame:
    """One searchable table from pieces with ``label``, ``term``, ``mode`` and ``text``, and
    optionally ``weight`` (lower is suggested first among equally good matches; default 0)."""
    frames = [f.assign(weight=f.get("weight", 0))[COLUMNS] for f in frames if not f.empty]
    if not frames:
        return pd.DataFrame(columns=COLUMNS)
    df = pd.concat(frames, ignore_index=True).dropna(subset=["text", "term"])
    df["text"] = df["text"].str.lower()
    return df.drop_duplicates(["text", "term", "mode"]).reset_index(drop=True)


def rank(
    index: pd.DataFrame, q: str, limit: int = LIMIT, modes: set[str] | None = None
) -> pd.DataFrame:
    """The best ``limit`` rows for ``q``: text whose first word is ``q`` (a code, a gene),
    then text starting with it, then a word starting with it, then any substring; within each
    by ``weight``, then shorter texts first; one row per label."""
    q = q.strip().lower()
    if len(q) < MIN_LENGTH or index.empty:
        return index.iloc[0:0]
    if modes is not None:
        index = index[index["mode"].isin(modes)]
    text = index["text"]
    found = index[text.str.contains(q, regex=False)]
    if found.empty:
        return found
    text = found["text"]
    exact = ((text == q) | text.str.startswith(q + " ")).to_numpy()
    starts = text.str.startswith(q).to_numpy()
    word = text.str.contains(r"(?:^|[\s,;:()\[\]/-])" + re.escape(q)).to_numpy()
    score = np.select([exact, starts, word], [0, 1, 2], default=3)
    found = found.assign(score=score, length=text.str.len())
    found = found.sort_values(["score", "weight", "length", "label"]).drop_duplicates("label")
    return found.head(limit).drop(columns=["score", "length"])


def options(
    index: pd.DataFrame, q: str, limit: int = LIMIT, modes: set[str] | None = None
) -> list[dict[str, str]]:
    """The suggestions for ``q`` as the search field shows them: ``label`` (what one reads),
    ``term`` (what is searched) and ``mode`` (how)."""
    q = q.strip()
    if not q:
        return []
    found = rank(index, q, limit, modes)
    return [
        {"label": r.label, "term": r.term, "mode": r.mode} for r in found.itertuples(index=False)
    ]


_HERE = Path(__file__).parent
_FIELD = st.components.v2.component(
    "lttv_search",
    js=(_HERE / "search_box.js").read_text(),
    css=(_HERE / "search_box.css").read_text(),
)


def search_box(
    key: str,
    label: str,
    index: Callable[[], pd.DataFrame],
    *,
    placeholder: str = "",
    help: str | None = None,
    default: str = "",
    modes: set[str] | None = None,
) -> tuple[str, str | None]:
    """A search field with suggestions; returns the search term and, when the term came from
    a suggestion, its search mode.

    ``st.session_state[key]`` holds the submitted term (as the text input did before), so
    other pages can still preset it. The field (``search_box.js``) sends the typed text while
    one types and the term on Enter or a click; Enter searches the typed text at once, even
    before suggestions arrive (pasted IDs). The field runs in a fragment: typing reruns only
    the field, a submitted term reruns the page."""
    st.session_state.setdefault(key, default)
    committed = st.session_state[key] or ""
    query_key, hint_key = f"{key}__query", f"{key}__hint"

    @st.fragment
    def box() -> None:
        query = st.session_state.get(query_key, "")
        result = _FIELD(
            key=f"{key}_searchfield",  # "__" is reserved in component keys
            data={
                "value": committed,
                "label": label,
                "help": help,
                "placeholder": placeholder,
                "query": query,
                "suggestions": options(index(), query, modes=modes) if query else [],
            },
            width="stretch",
            height="content",
            on_query_change=lambda: None,
            on_submit_change=lambda: None,
        )
        submitted = result.get("submit")
        if submitted is not None:
            term = str(submitted.get("term") or "").strip()
            st.session_state[key] = term
            st.session_state[hint_key] = (term, submitted.get("mode"))
            st.session_state[query_key] = ""
            st.rerun()  # the whole page, with the new term
        typed = result.get("query")
        if typed is not None and typed != query:
            st.session_state[query_key] = typed
            st.rerun(scope="fragment")  # the field again, with suggestions for the text

    box()
    term = st.session_state[key] or ""
    hint = st.session_state.get(hint_key)
    return term, (hint[1] if hint and hint[0] == term else None)
