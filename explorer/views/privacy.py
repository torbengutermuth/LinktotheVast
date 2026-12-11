"""Privacy: the site's privacy notice and the switch for the usage statistics.

The notice is a Markdown file kept only on the server (``EXPLORER_PRIVACY_FILE``,
``deploy/legal/privacy.md``, made from ``deploy/legal/privacy.example.md``), because it holds
the operator's address; the repository has only the template.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import streamlit as st

import analytics
from common import public_mode

DEFAULT_FILE = Path(__file__).resolve().parent.parent / "deploy" / "legal" / "privacy.md"
TEMPLATE = DEFAULT_FILE.with_name("privacy.example.md")


def notice(file: Path) -> str:
    """The Markdown without HTML comments (the template's instructions)."""
    return re.sub(r"<!--.*?-->", "", file.read_text(encoding="utf-8"), flags=re.S).strip()


path = Path(os.environ.get("EXPLORER_PRIVACY_FILE") or DEFAULT_FILE)
if path.is_file():
    st.markdown(notice(path))
elif public_mode():
    st.title("Privacy notice")
    st.warning("The privacy notice has not been published yet.")
else:
    st.title("Privacy notice")
    st.info(
        f"No privacy notice at `{path}`. On a public server, copy `{TEMPLATE.name}` to "
        f"`{path.name}` in `deploy/legal/` and fill it in. The template:"
    )
    st.markdown(notice(TEMPLATE))

if analytics.settings() is not None:
    st.divider()
    st.subheader("Usage statistics")
    if analytics.asks_not_to_be_tracked(dict(st.context.headers)):
        st.success(
            "Your browser sends Do Not Track or Global Privacy Control: "
            "your visits are not counted."
        )
    else:
        off = st.toggle(
            "Don't count my visit in the usage statistics",
            value=analytics.opted_out(),
            help="For this browser tab until it is closed or reloaded (there is no cookie to "
            "remember the choice). To leave out every visit, turn on Do Not Track or Global "
            "Privacy Control in your browser.",
        )
        analytics.set_opt_out(off)
