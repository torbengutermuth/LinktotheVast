"""LinktotheVast explorer: ``uv run streamlit run app.py`` from this folder."""

from __future__ import annotations

import streamlit as st

import analytics

st.set_page_config(page_title="LinktotheVast explorer", page_icon="🔗", layout="wide")
st.html("<style>[data-testid='stMetricValue'] { font-size: 1.75rem; }</style>")

pages = [
    st.Page("views/dashboard.py", title="Dashboard", icon=":material/dashboard:", default=True),
    st.Page("views/molecules.py", title="Molecules", icon=":material/hub:"),
    st.Page("views/molecule_links.py", title="Molecule links", icon=":material/join_inner:"),
    st.Page("views/targets.py", title="Targets", icon=":material/genetics:"),
    st.Page("views/pdb_entry.py", title="PDB entry", icon=":material/view_in_ar:"),
    st.Page("views/entry_links.py", title="Entry links", icon=":material/link:"),
    st.Page("views/compare_molecules.py", title="Compare molecules", icon=":material/compare:"),
    st.Page("views/compare_targets.py", title="Compare targets", icon=":material/difference:"),
    st.Page("views/tables.py", title="Tables & SQL", icon=":material/table:"),
    st.Page("views/about.py", title="About & licences", icon=":material/info:"),
    st.Page("views/privacy.py", title="Privacy", icon=":material/policy:"),
]
page = st.navigation(pages)
analytics.track_page(page.title, page.url_path)  # only when MATOMO_URL/_SITE_ID are set
page.run()
