"""Shared helpers: read-only database access, molecule drawing, tables with drawn molecules.

The explorer never writes: every session is opened with
``default_transaction_read_only=on`` and a statement timeout, so a typo in the
SQL tab cannot change or lock the data. Connection details come from the
repository's ``.env`` (``DATABASE_URL``), the same file the CLI reads.

With ``EXPLORER_MODE=public`` the explorer is meant for anyone on the web, and PDBbind
(which may not be redistributed) is shown only after a login (``auth.py``). Each session
then has a *tier*: anonymous sessions connect as ``explorer_public``
(``EXPLORER_PUBLIC_DATABASE_URL``), which can read only the PDBbind-free views in
``pub_core`` / ``pub_derived`` (``deploy/sql/linker_access.sql``), and their SQL is
rewritten from ``core.`` / ``derived.`` to those schemas. Logged-in sessions connect as
``explorer_licensed`` (``EXPLORER_LICENSED_DATABASE_URL``). The tier is part of every
cache key, so a cached licensed result is never served to an anonymous session. The
database, not the rewrite, is what keeps PDBbind out: a query the rewrite misses fails.
"""

from __future__ import annotations

import base64
import os
import re
import time
import zlib
from functools import lru_cache
from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st
from dotenv import dotenv_values
from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D
from sqlalchemy import create_engine, text
from sqlalchemy.engine import URL, Engine, make_url

from suggest import make_index, shorten

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parent.parent
STATEMENT_TIMEOUT_MS = 300_000
#: Anonymous visitors of a public explorer: a query that runs longer is cancelled, so one
#: visitor can't hold a connection and a core for minutes. 30 s on a PDBbind-free copy
#: (``EXPLORER_PUBLIC_DATABASES``, plain tables); 120 s on the filtering views of
#: ``linker_access.sql``, which are slower. Statistics (:func:`stats`) are computed once per
#: process and cached, so they get :data:`STATEMENT_TIMEOUT_MS`.
PUBLIC_STATEMENT_TIMEOUT_MS = 30_000
PUBLIC_VIEWS_STATEMENT_TIMEOUT_MS = 120_000
CACHE_TTL = 6 * 3600
#: Bounds of the in-memory caches (per process): without them every distinct lookup of every
#: visitor stays in memory until the TTL runs out, which many visitors turn into an OOM kill.
QUERY_CACHE_ENTRIES = 2_000
DRAW_CACHE_ENTRIES = 10_000

#: Viridis at eleven evenly spaced stops; every colour in the explorer comes from it.
VIRIDIS = [
    "#440154", "#482475", "#414487", "#355f8d", "#2a788e", "#21918c",
    "#22a884", "#44bf70", "#7ad151", "#bddf26", "#fde725",
]  # fmt: skip


def viridis(t: float) -> str:
    """Viridis at ``t`` in [0, 1], interpolated between the stops."""
    t = min(max(t, 0.0), 1.0) * (len(VIRIDIS) - 1)
    i = min(int(t), len(VIRIDIS) - 2)
    f = t - i
    lo, hi = VIRIDIS[i], VIRIDIS[i + 1]
    rgb = [round(int(lo[k : k + 2], 16) * (1 - f) + int(hi[k : k + 2], 16) * f) for k in (1, 3, 5)]
    return "#" + "".join(f"{c:02x}" for c in rgb)


def is_dark() -> bool:
    theme = getattr(st.context, "theme", None)
    return getattr(theme, "type", None) == "dark"


def palette_color(position: float) -> str:
    """A chart colour: ``position`` in [0, 1] along the part of viridis that reads on the
    current background (no pale yellow on white, no dark purple on black)."""
    lo, hi = (0.3, 1.0) if is_dark() else (0.0, 0.8)
    return viridis(lo + position * (hi - lo))


#: Fixed positions, so an entity keeps its colour on every chart.
SOURCE_POSITIONS = {"chembl": 0.0, "bindingdb": 0.5, "pdbbind": 1.0}
SIDE_POSITIONS = {"activity": 0.15, "structure": 0.8}
MAIN = 0.4  # single-series charts


def source_colors() -> dict[str, str]:
    return {k: palette_color(v) for k, v in SOURCE_POSITIONS.items()}


def side_colors() -> dict[str, str]:
    return {k: palette_color(v) for k, v in SIDE_POSITIONS.items()}


def link_types(database: str) -> list[str]:
    """The molecule link type names, most specific first, as the database names them
    (``parent`` and ``set_subset`` became ``processed_identical`` and ``stereo_subset``
    with migration 0016, so databases at different revisions use different names; ``similar``
    came with migration 0023).

    Not cached: the pages filter on these names, and a name cached from before a rename
    matches no row. The table has six rows."""
    df = run(
        database,
        "SELECT name FROM derived.molecule_link_types ORDER BY molecule_link_type_id",
    )
    return df["name"].tolist()


def link_types_key(prefix: str, database: str, names: list[str]) -> str:
    """Widget key for a link type filter: a new key when the names change, so a
    selection kept in the session from before a rename is not reused."""
    return f"{prefix}_{database}_{','.join(names)}"


def has_column(database: str, schema: str, table: str, column: str) -> bool:
    """Whether ``schema.table`` (as this session sees it, public views included) has ``column``."""
    df = query(database, f"SELECT * FROM {schema}.{table} LIMIT 0")
    return column in df.columns


#: Steps of the Tanimoto slider: the band edges of the best-link ranking (ranking B, D4),
#: so a filter at a step keeps the rank order of the remaining links.
TANIMOTO_STEPS = ("off", 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
TANIMOTO_HELP = (
    "Minimum Tanimoto coefficient of the compared parts (Morgan radius 2, 2048 bits, "
    "stereo-free). Identical to stereo_different links are 1.0; scaffold links carry the "
    "coefficient of their parts, whatever it is; similar links start at 0.5. Other values: "
    "SQL on `tanimoto` or the exports."
)


def tanimoto_slider(container, key: str, database: str) -> float | None:
    """The minimum Tanimoto coefficient chosen on a slider; None for "off" and for
    databases without the column (before migration 0023)."""
    if not has_column(database, "derived", "molecule_links", "tanimoto"):
        return None
    choice = container.select_slider(
        "Min. Tanimoto",
        options=TANIMOTO_STEPS,
        value="off",
        key=key,
        format_func=lambda v: v if v == "off" else f"≥ {v:.1f}",
        help=TANIMOTO_HELP,
    )
    return None if choice == "off" else float(choice)


def best_links_sql(
    alias: str,
    *,
    all_types: bool,
    min_tanimoto: float | None,
    ranked: bool = True,
    scope: str | None = None,
) -> str:
    """Condition for "best links only" on ``derived.entry_link_details`` as ``alias``.

    Unfiltered, the stored best links. With some link types left out (``:types`` holds the
    kept names) or a minimum Tanimoto (``:min_tanimoto``), the best remaining link of each
    ligand copy and activity source: rank 1 (``level_rank``) at the most specific level
    that passes the filters. That is the stored rule applied to the filtered links, because
    the slider's steps are the ranking's band edges (``linking/selection.py``). Databases
    before migration 0023 have no ``level_rank`` (``ranked`` False): the stored best links.

    The levels are found by one grouped pass (a correlated subquery per row is 20 times
    slower); ``scope``, a condition on ``x``, limits that pass to the rows a page shows
    (e.g. ``x.pdb_id = :p``).
    """
    if (all_types and min_tanimoto is None) or not ranked:
        return f"{alias}.is_best_link"
    inner = [
        "x.molecule_link_type_id IN (SELECT molecule_link_type_id "
        "FROM derived.molecule_link_types WHERE name = ANY(:types))"
    ]
    if min_tanimoto is not None:
        inner.append("x.tanimoto >= :min_tanimoto")
    if scope:
        inner.append(scope)
    return (
        f"{alias}.level_rank = 1 AND ({alias}.structure_ligand_instance_id, "
        f"{alias}.activity_source, {alias}.molecule_link_type_id) IN ("
        "SELECT x.structure_ligand_instance_id, x.activity_source, "
        "min(x.molecule_link_type_id) FROM derived.entry_link_details x "
        f"WHERE {' AND '.join(inner)} GROUP BY 1, 2)"
    )


def has_table(database: str, schema: str, table: str) -> bool:
    """Whether ``schema.table`` exists for this session (public mode reads ``pub_<schema>``)."""
    found = scalar(database, f"SELECT to_regclass('{schema}.{table}') IS NOT NULL")
    return bool(found)


def pdb_entries_sql(database: str) -> str:
    """Every PDB entry with its structure target (``pdb_id``, ``structure_target_id``,
    ``n_structure_entries``): ``core.structure_pdb_entries`` (D23, migration 0022), which
    also holds entries without a usable ligand, or for older builds the entries that have
    one, from ``structure_entries``."""
    if has_table(database, "core", "structure_pdb_entries"):
        return "core.structure_pdb_entries"
    return """(SELECT pdb_id, structure_target_id, count(*) AS n_structure_entries
               FROM core.structure_entries GROUP BY 1, 2)"""


#: Display prefixes of the stable public IDs (D20, migration 0018).
PUBLIC_PREFIXES = {
    "public_molecule_id": "VASTMOL",
    "public_target_id": "VASTTAR",
    "public_activity_id": "VASTACT",
}


def public_id_sql(database: str, alias: str, table: str, column: str, label: str) -> str:
    """A select expression for a public ID (``'VASTMOL' || m.public_molecule_id AS label``),
    or ``NULL`` in databases built before migration 0018."""
    if has_column(database, "core", table, column):
        return f"'{PUBLIC_PREFIXES[column]}' || {alias}.{column} AS {label}"
    return f"NULL::text AS {label}"


def target_sequence_sql(alias: str = "t", label: str = "sequence") -> str:
    """Which sequence an activity target stands for (D16): ``variant E255V`` for a variant
    target (ChEMBL's variants, BindingDB's ``[T315I]`` names; several mutations joined by
    ``+``), ``canonical`` for ChEMBL's target without one (its UniProt sequence: the assays
    name no mutation), NULL otherwise. ChEMBL gives one target ID to the protein and all its
    variants, so the ID alone doesn't say which."""
    return (
        f"CASE WHEN {alias}.mutation IS NOT NULL "
        f"THEN 'variant ' || replace({alias}.mutation, ',', ' + ') "
        f"WHEN {alias}.source = 'chembl' THEN 'canonical' END AS {label}"
    )


def target_label(
    chembl_id: str | None,
    name: str | None,
    mutation: str | None,
    source: str,
    target_id: int,
) -> str:
    """``CHEMBL1862 · variant E255V`` / ``CHEMBL1862 · canonical`` / a BindingDB name."""
    known = [x for x in (chembl_id, name) if isinstance(x, str) and x]
    first = known[0] if known else f"target {target_id}"
    if isinstance(mutation, str) and mutation:
        return f"{first} · variant {mutation.replace(',', ' + ')}"
    if source == "chembl":
        return f"{first} · canonical"
    return first


def public_number(term: str, column: str) -> int | None:
    """The number of a public ID like ``VASTMOL12`` (case-insensitive), else None."""
    match = re.fullmatch(rf"(?i){PUBLIC_PREFIXES[column]}(\d+)", term.strip())
    return int(match.group(1)) if match else None


# --------------------------------------------------------------------------- database


@lru_cache(maxsize=1)
def _env() -> dict[str, str | None]:
    """Settings: the environment over the repository's ``.env`` (read once per process)."""
    return {**dotenv_values(REPO_ROOT / ".env"), **os.environ}


def public_mode() -> bool:
    return (_env().get("EXPLORER_MODE") or "local").strip().lower() == "public"


def tier() -> str:
    """``local`` (own machine, everything), ``licensed`` (logged in) or ``public``."""
    if not public_mode():
        return "local"
    return "licensed" if st.session_state.get("auth_user") else "public"


def licensed() -> bool:
    """Whether this session may see PDBbind data (and run free SQL)."""
    return tier() != "public"


_URL_VARIABLES = {
    "local": "DATABASE_URL",
    "licensed": "EXPLORER_LICENSED_DATABASE_URL",
    "public": "EXPLORER_PUBLIC_DATABASE_URL",
}


def _base_url(tier: str) -> URL:
    name = _URL_VARIABLES[tier]
    url = _env().get(name)
    if not url:
        st.error(f"{name} is not set (looked in the environment and {REPO_ROOT / '.env'}).")
        st.stop()
    url = make_url(url)
    if url.drivername in ("postgresql", "postgres"):
        url = url.set(drivername="postgresql+psycopg")
    return url


def _timeout_ms(tier: str) -> int:
    if tier == "public":
        copy = bool(parse_database_map(_env().get("EXPLORER_PUBLIC_DATABASES")))
        default = PUBLIC_STATEMENT_TIMEOUT_MS if copy else PUBLIC_VIEWS_STATEMENT_TIMEOUT_MS
        return int(_env().get("EXPLORER_PUBLIC_STATEMENT_TIMEOUT_MS") or default)
    return int(_env().get("EXPLORER_STATEMENT_TIMEOUT_MS") or STATEMENT_TIMEOUT_MS)


def parse_database_map(value: str | None) -> dict[str, str]:
    """``linker=linker_public,linker_sample=linker_sample_public`` -> a dict (shown name ->
    database anonymous visitors read)."""
    pairs = (item.split("=", 1) for item in (value or "").split(",") if "=" in item)
    return {shown.strip(): actual.strip() for shown, actual in pairs if shown.strip()}


def physical_database(database: str, tier: str) -> str:
    """The database a session of ``tier`` reads for the shown name ``database``.

    ``EXPLORER_PUBLIC_DATABASES`` sends anonymous visitors to a PDBbind-free copy
    (``deploy/export_shareable.sh``, ``deploy/sql/public_db_access.sql``): plain tables
    instead of the filtering views of ``linker_access.sql``, so their queries are cheaper
    and no PDBbind row is in the database they can reach. Logged-in users keep ``database``."""
    if tier != "public":
        return database
    return parse_database_map(_env().get("EXPLORER_PUBLIC_DATABASES")).get(database, database)


def _int_env(name: str, default: int) -> int:
    return int(_env().get(name) or default)


@st.cache_resource
def engine(database: str, tier: str = "local") -> Engine:
    """A read-only engine for one database, connected as the role of ``tier``.

    The pool is per process and tier (``EXPLORER_POOL_SIZE`` + ``EXPLORER_POOL_OVERFLOW``):
    with several explorer replicas, their sum must stay below PostgreSQL's (or PgBouncer's)
    connection limit."""
    options = f"-c default_transaction_read_only=on -c statement_timeout={_timeout_ms(tier)}"
    return create_engine(
        _base_url(tier).set(database=physical_database(database, tier)),
        pool_pre_ping=True,
        pool_size=_int_env("EXPLORER_POOL_SIZE", 5),
        max_overflow=_int_env("EXPLORER_POOL_OVERFLOW", 10),
        pool_timeout=30,
        connect_args={"options": options, "application_name": f"linktothevast-explorer-{tier}"},
    )


_PUBLIC_SCHEMAS = re.compile(r"\b(core|derived|ids)\.")


def public_sql(sql: str) -> str:
    """``core.x`` / ``derived.x`` / ``ids.x`` -> ``pub_core.x`` / … (the PDBbind-free views)."""
    return _PUBLIC_SCHEMAS.sub(r"pub_\1.", sql)


def _run(
    tier: str,
    database: str,
    sql: str,
    params: dict | None = None,
    max_rows: int | None = None,
    timeout_ms: int | None = None,
) -> pd.DataFrame:
    if tier == "public":
        sql = public_sql(sql)
    with engine(database, tier).connect() as conn:
        if timeout_ms is not None:  # this transaction only
            conn.execute(text(f"SET LOCAL statement_timeout = {int(timeout_ms)}"))
        result = conn.execute(text(sql), params or {})
        if not result.returns_rows:
            return pd.DataFrame()
        rows = result.fetchmany(max_rows) if max_rows else result.fetchall()
        return pd.DataFrame(rows, columns=list(result.keys()))


def run(database: str, sql: str, params: dict | None = None, max_rows: int | None = None):
    """Run SQL without caching and return a DataFrame (at most ``max_rows`` rows)."""
    return _run(tier(), database, sql, params, max_rows)


@st.cache_data(ttl=CACHE_TTL, max_entries=QUERY_CACHE_ENTRIES, show_spinner=False)
def _query(tier: str, database: str, sql: str, params: dict | None = None) -> pd.DataFrame:
    return _run(tier, database, sql, params)


@st.cache_data(ttl=CACHE_TTL, max_entries=500, show_spinner=False)
def _stats(tier: str, database: str, sql: str, params: dict | None = None) -> pd.DataFrame:
    return _run(tier, database, sql, params, timeout_ms=STATEMENT_TIMEOUT_MS)


def query(database: str, sql: str, params: dict | None = None) -> pd.DataFrame:
    """Cached :func:`run`, for statistics and lookups that don't change between builds.
    Cached per tier: an anonymous session never gets a result computed for a logged-in one."""
    return _query(tier(), database, sql, params)


def stats(database: str, sql: str, params: dict | None = None) -> pd.DataFrame:
    """Cached query for statistics over whole tables (the dashboard): the same for every
    visitor, computed once per process and TTL, so it may run longer than an anonymous
    visitor's own queries (:data:`PUBLIC_STATEMENT_TIMEOUT_MS`)."""
    return _stats(tier(), database, sql, params)


def scalar(database: str, sql: str, params: dict | None = None):
    df = query(database, sql, params)
    return None if df.empty else df.iat[0, 0]


@st.cache_data(ttl=CACHE_TTL, max_entries=10, show_spinner=False)
def _databases(tier: str) -> list[str]:
    configured = _env().get("EXPLORER_DATABASES")
    if configured:  # public servers list theirs explicitly
        return [d.strip() for d in configured.split(",") if d.strip()]
    df = _run(
        tier,
        "postgres",
        "SELECT datname FROM pg_database WHERE NOT datistemplate AND datname <> 'postgres' "
        "AND has_database_privilege(datname, 'CONNECT') ORDER BY datname",
    )
    return df["datname"].tolist()


def databases() -> list[str]:
    return _databases(tier())


def linker_databases() -> list[str]:
    names = [d for d in databases() if not d.startswith("chembl_") and "test" not in d]
    return sorted(names, key=lambda d: (d != "linker", d))


@st.cache_resource
def _lockout():
    from auth import Lockout

    return Lockout()


def _login_box() -> None:
    from analytics import track_event
    from auth import check_login

    user = st.session_state.get("auth_user")
    if user:
        st.sidebar.caption(f"Logged in as **{user}**; PDBbind data are shown.")
        if st.sidebar.button("Log out", key="auth_logout"):
            track_event("auth", "logout")
            del st.session_state["auth_user"]
            st.rerun()
        return
    with st.sidebar.expander("Log in to see PDBbind data"):
        with st.form("auth_form", clear_on_submit=True, border=False):
            name = st.text_input("User", key="auth_name")
            password = st.text_input("Password", type="password", key="auth_password")
            submitted = st.form_submit_button("Log in", key="auth_submit")
        if submitted and name and password:
            outcome = check_login(name, password, _lockout())
            if outcome == "ok":
                st.session_state["auth_user"] = name.strip().lower()
                track_event("auth", "login")
                st.rerun()
            elif outcome == "locked":
                track_event("auth", "login_locked")
                st.error("Too many failed attempts; try again in 15 minutes.")
            else:
                # No user name: people type their password into the wrong field.
                track_event("auth", "login_failed")
                time.sleep(1)
                st.error("Wrong user or password.")
        st.caption(
            "PDBbind may not be redistributed, so its affinities and links are shown only "
            "to registered users. Everything else is open."
        )


def sidebar() -> str:
    """Database picker shared by all pages; returns the linker database."""
    if public_mode():
        _login_box()
    linkers = linker_databases()
    db = st.sidebar.selectbox("Linker database", linkers, key="linker_db")
    st.sidebar.caption("Read-only connections. Statistics are cached for 6 hours.")
    if licensed() and st.sidebar.button("Clear cache"):
        st.cache_data.clear()
        draw_svg.cache_clear()
        _molecule_index.clear()
        _target_index.clear()
    return db


def pdbbind_hidden_note(what: str = "PDBbind data") -> None:
    """Tell anonymous visitors of a public explorer that something is left out."""
    if not licensed():
        st.caption(f"{what} are hidden: log in (sidebar) to see them.")


# --------------------------------------------------------------------------- molecules


def parse_molecule(representation: str):
    representation = representation.strip()
    if "\n" in representation:  # molfile
        mol = Chem.MolFromMolBlock(representation, sanitize=True)
        return mol or Chem.MolFromMolBlock(representation, sanitize=False)
    if representation.startswith("InChI="):
        return Chem.MolFromInchi(representation)
    mol = Chem.MolFromSmiles(representation)
    if mol is None:
        params = Chem.SmilesParserParams()
        params.sanitize = False
        mol = Chem.MolFromSmiles(representation, params)
        if mol is not None:
            mol.UpdatePropertyCache(strict=False)
    return mol


#: Highlight for atoms and bonds that differ between two drawn molecules (RGBA).
DIFFERENCE_COLOR = (1.0, 0.45, 0.35, 0.55)


@lru_cache(maxsize=DRAW_CACHE_ENTRIES)
def draw_svg(
    representation: str | None,
    width: int = 260,
    height: int = 180,
    atoms: tuple[int, ...] = (),
    bonds: tuple[int, ...] = (),
) -> str | None:
    """SVG drawing of a SMILES/CXSMILES, molfile, or InChI; None if it can't be parsed.

    ``atoms`` and ``bonds`` (indices as :func:`parse_molecule` reads the representation)
    are highlighted in :data:`DIFFERENCE_COLOR`."""
    if not representation or not isinstance(representation, str):
        return None
    try:
        mol = parse_molecule(representation)
        if mol is None:
            return None
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        opts = drawer.drawOptions()
        opts.addStereoAnnotation = True
        opts.clearBackground = True
        opts.padding = 0.08
        rdMolDraw2D.PrepareAndDrawMolecule(
            drawer,
            mol,
            kekulize=False,
            highlightAtoms=list(atoms),
            highlightBonds=list(bonds),
            highlightAtomColors={i: DIFFERENCE_COLOR for i in atoms},
            highlightBondColors={i: DIFFERENCE_COLOR for i in bonds},
        )
        drawer.FinishDrawing()
        return drawer.GetDrawingText()
    except Exception:  # noqa: BLE001 - a bad structure should not break the page
        return None


def data_uri(
    representation: str | None,
    width: int = 260,
    height: int = 180,
    atoms: tuple[int, ...] = (),
    bonds: tuple[int, ...] = (),
) -> str | None:
    svg = draw_svg(representation, width, height, atoms, bonds)
    if svg is None:
        return None
    return svg_uri(svg)


def show_molecule(
    representation: str | None,
    width: int = 360,
    height: int = 260,
    caption=None,
    atoms: tuple[int, ...] = (),
    bonds: tuple[int, ...] = (),
):
    uri = data_uri(representation, width, height, atoms, bonds)
    if uri is None:
        st.caption("(no drawing)")
    else:
        st.image(uri, caption=caption, width=width)


def detect_molecule(t: str) -> str:
    """Guess what kind of molecule identifier ``t`` is (the search modes of the pages)."""
    if re.fullmatch(r"(?i)CHEMBL\d+", t):
        return "ChEMBL ID"
    if re.fullmatch(r"(?i)VASTMOL\d+", t):
        return "VASTMOL ID"
    if re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", t):
        return "InChIKey"
    if re.fullmatch(r"(?i)(BDBM)?\d+", t):
        return "BindingDB monomer ID"
    if re.fullmatch(r"[A-Za-z0-9]{1,5}", t) and t.upper() == t:
        return "CCD code"
    if re.search(r"[=#()\[\]@/\\]|^[BCNOSPFI][a-z]?[0-9cnos(=]", t):
        return "SMILES"
    return "Name (ChEMBL)"


#: Natural size of a drawn molecule relative to its drawing size. The SVG scales without loss,
#: but Streamlit's full-screen view shows an image at most at its natural size: drawings are
#: shown at their drawing size (``st.image(width=...)``, table cells) and fill the screen
#: when enlarged.
ZOOM = 4


def enlarge_svg(svg: str, factor: float = ZOOM) -> str:
    """The root element's width and height times ``factor``; the viewBox keeps the drawing."""
    start = svg.find("<svg")
    if start < 0:
        return svg
    end = svg.index(">", start)

    def scale(m: re.Match) -> str:
        return f"{m.group(1)}='{float(m.group(2)) * factor:g}px'"

    root = re.sub(r"\b(width|height)='([\d.]+)(?:px)?'", scale, svg[start:end])
    return svg[:start] + root + svg[end:]


def svg_uri(svg: str, factor: float = ZOOM) -> str:
    svg = enlarge_svg(svg, factor) if factor != 1 else svg
    return "data:image/svg+xml;base64," + base64.b64encode(svg.encode()).decode()


def molecule_columns(df: pd.DataFrame) -> list[str]:
    """Columns that hold a molecule: SMILES and molfiles, InChI only when nothing else is there."""
    cols = [c for c in df.columns if "smiles" in c.lower() or "molfile" in c.lower()]
    if not cols:
        cols = [c for c in df.columns if c.lower() in ("inchi", "standard_inchi")]
    return [c for c in cols if df[c].dtype == object or pd.api.types.is_string_dtype(df[c])]


def show_table(
    df: pd.DataFrame,
    *,
    draw: bool = True,
    key: str | None = None,
    select: bool = False,
    height: int | str = "auto",
    max_drawn: int = 500,
    column_config: dict | None = None,
):
    """A dataframe in which molecule columns are drawn; returns the selection when ``select``."""
    config = dict(column_config or {})
    shown = df.copy()
    mol_cols = molecule_columns(shown) if draw and len(shown) <= max_drawn else []
    for col in mol_cols:
        image_col = f"{col} ⌬"
        shown.insert(shown.columns.get_loc(col), image_col, shown[col].map(data_uri))
        config[image_col] = st.column_config.ImageColumn(col, width="large")
    if draw and len(shown) > max_drawn and molecule_columns(shown):
        st.caption(f"Molecules are drawn for at most {max_drawn} rows.")
    if mol_cols and height == "auto":
        height = min(40 + 160 * len(shown), 820)
    kwargs = dict(
        hide_index=True,
        column_config=config,
        row_height=160 if mol_cols else None,
        height=height,
        key=key,
    )
    event = (
        st.dataframe(shown, on_select="rerun", selection_mode="single-row", **kwargs)
        if select
        else st.dataframe(shown, **kwargs)
    )
    if mol_cols:
        # A table cell's preview is as small as Streamlit makes it: a dialog draws one large.
        zoom_key = f"{key or zlib.crc32(','.join(map(str, df.columns)).encode())}__zoom"
        if st.button(
            "Enlarge a molecule", key=zoom_key, icon=":material/zoom_in:", type="tertiary"
        ):
            enlarge_dialog(df.reset_index(drop=True), mol_cols)
    return event if select else None


@st.dialog("Molecule", width="large")
def enlarge_dialog(df: pd.DataFrame, mol_cols: list[str]) -> None:
    """One molecule of a table, drawn across the dialog (its full-screen button fills the
    screen); rows are named by their first columns."""
    label_cols = [c for c in df.columns if c not in mol_cols][:3]

    def label(i: int) -> str:
        values = [str(df.at[i, c]) for c in label_cols if pd.notna(df.at[i, c])]
        return f"{i + 1}: " + " · ".join(values)[:120]

    i = st.selectbox("Row", range(len(df)), format_func=label)
    col = st.radio("Column", mol_cols, horizontal=True) if len(mol_cols) > 1 else mol_cols[0]
    representation = df.at[i, col]
    svg = draw_svg(representation, 900, 600)
    if svg is None:
        st.caption("(no drawing)")
        return
    st.image(svg_uri(svg), width="stretch")
    st.caption("The full-screen button at the drawing's top right fills the screen.")
    st.code(representation, language=None, wrap_lines=True)


def selected_row(event, df: pd.DataFrame) -> pd.Series | None:
    rows = event.selection.rows if event is not None else []
    return df.iloc[rows[0]] if rows else None


# --------------------------------------------------------------------------- suggestions


def _labelled(df: pd.DataFrame, label, text, term, mode: str, weight=0) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame(columns=["text", "label", "term", "mode", "weight"])
    weights = weight(df) if callable(weight) else weight
    return pd.DataFrame(
        {"label": label(df), "text": text(df), "term": term(df), "mode": mode, "weight": weights}
    )


def _optional(database: str, sql: str) -> pd.DataFrame:
    """A table that a sample or an older database may not have gives no suggestions."""
    try:
        return query(database, sql)
    except Exception:  # noqa: BLE001
        return pd.DataFrame()


@st.cache_resource(ttl=CACHE_TTL, show_spinner="Reading names for suggestions …")
def _molecule_index(tier: str, database: str, chembl_names: bool) -> pd.DataFrame:
    del tier  # keys the cache: query() reads the tier from the session
    frames = []
    ccd = _optional(
        database,
        """SELECT DISTINCT trim(s.comp_id) AS code, coalesce(c.name, '') AS name
           FROM core.structure_molecule_sources s
           LEFT JOIN pdb_staging.ccd_components c ON c.comp_id = trim(s.comp_id)""",
    )
    frames.append(
        _labelled(
            ccd,
            lambda d: d.code + " · " + shorten(d["name"]) + " (PDB ligand)",
            lambda d: d.code + " " + d["name"],
            lambda d: d.code,
            "CCD code",
        )
    )
    if chembl_names:
        # ChEMBL's names of the build's compounds and their salt forms, copied by
        # ``build activity`` (core.activity_chembl_molecules, activity_molecule_names).
        names = _optional(
            database,
            """SELECT chembl_id, pref_name FROM core.activity_chembl_molecules
               WHERE pref_name IS NOT NULL""",
        )
        frames.append(
            _labelled(
                names,
                lambda d: shorten(d.pref_name) + " · " + d.chembl_id,
                lambda d: d.pref_name + " " + d.chembl_id,
                lambda d: d.chembl_id,
                "ChEMBL ID",
            )
        )
        synonyms = _optional(
            database,
            """SELECT DISTINCT n.name AS synonym, c.chembl_id, c.pref_name
               FROM core.activity_molecule_names n
               JOIN core.activity_chembl_molecules c USING (activity_chembl_molecule_id)
               WHERE n.name_type <> 'PREFERRED'""",
        )
        if not synonyms.empty:
            other = synonyms.pref_name.notna() & (
                synonyms.pref_name.str.lower() != synonyms.synonym.str.lower()
            )
            of = " (" + shorten(synonyms.pref_name, 40) + ")"
            synonyms["of"] = np.where(other, of, "")
        frames.append(
            _labelled(
                synonyms,
                lambda d: shorten(d.synonym) + " · " + d.chembl_id + d["of"],
                lambda d: d.synonym + " " + d.chembl_id,
                lambda d: d.chembl_id,
                "ChEMBL ID",
                weight=1,  # after preferred names and CCD codes that match as well
            )
        )
    return make_index(frames)


@st.cache_resource(ttl=CACHE_TTL, show_spinner="Reading names for suggestions …")
def _target_index(tier: str, database: str) -> pd.DataFrame:
    del tier
    frames = []
    chembl = _optional(
        database,
        """SELECT DISTINCT ON (chembl_id) chembl_id, coalesce(pref_name, name) AS name,
                  coalesce(organism, '') AS organism
           FROM core.activity_targets WHERE source = 'chembl' AND chembl_id IS NOT NULL
           ORDER BY chembl_id, mutation NULLS FIRST""",
    )
    frames.append(
        _labelled(
            chembl,
            lambda d: shorten(d["name"]) + " · " + d.chembl_id + " · " + d.organism,
            lambda d: d["name"] + " " + d.chembl_id,
            lambda d: d.chembl_id,
            "ChEMBL target ID",
        )
    )
    bindingdb = _optional(
        database,
        """SELECT DISTINCT name, coalesce(organism, '') AS organism FROM core.activity_targets
           WHERE source = 'bindingdb' AND name IS NOT NULL""",
    )
    frames.append(
        _labelled(
            bindingdb,
            lambda d: shorten(d["name"]) + " · " + shorten(d.organism, 40) + " (BindingDB)",
            lambda d: d["name"],
            lambda d: d["name"],
            "Name",
            weight=1,
        )
    )
    uniprot = _optional(
        database,
        """SELECT requested_accession AS accession, coalesce(gene, '') AS gene,
                  coalesce(protein_name, '') AS protein, coalesce(reviewed, false) AS reviewed
           FROM uniprot_staging.sequences WHERE sequence IS NOT NULL""",
    )
    if not uniprot.empty:
        # UniProt's protein name, without the alternative names in parentheses.
        uniprot["short"] = shorten(uniprot.protein.str.split(" (", regex=False).str[0])
    frames.append(
        _labelled(
            uniprot,
            lambda d: d.gene + " · " + d.short + " · " + d.accession + " (UniProt)",
            lambda d: d.gene + " " + d.protein + " " + d.accession,
            lambda d: d.accession,
            "UniProt accession",
            weight=lambda d: np.where(d.reviewed, 0, 2),  # Swiss-Prot before TrEMBL
        )
    )
    return make_index(frames)


def molecule_index(database: str, *, chembl_names: bool = True) -> pd.DataFrame:
    """Names for the molecule search fields: CCD components in the build and, unless
    ``chembl_names`` is false, ChEMBL preferred names and synonyms of the build's
    compounds (:mod:`suggest`)."""
    return _molecule_index(tier(), database, chembl_names)


def target_index(database: str) -> pd.DataFrame:
    """Names for the target search fields: ChEMBL targets (canonical), BindingDB target
    names, UniProt genes and protein names of the annotated accessions (:mod:`suggest`)."""
    return _target_index(tier(), database)


# --------------------------------------------------------------------------- charts


def fmt(n) -> str:
    return "–" if n is None or pd.isna(n) else f"{int(n):,}"


def metric(container, label: str, n, help: str | None = None) -> None:
    """A bordered stat tile; ten million and more shortened to fit (exact value in the tooltip)."""
    short = fmt(n) if n is None or pd.isna(n) or n < 10_000_000 else f"{n / 1e6:,.2f} M"
    tip = f"{fmt(n)}" + (f" · {help}" if help else "")
    container.metric(label, short, help=tip, border=True)


def _color(color: str, colors: dict | None, df: pd.DataFrame, orient: str = "top") -> alt.Color:
    domain = [d for d in colors if d in set(df[color])] if colors else sorted(df[color].unique())
    rng = [colors[d] for d in domain] if colors else alt.Undefined
    legend = alt.Legend(orient=orient, title=None, padding=4)
    return alt.Color(f"{color}:N", scale=alt.Scale(domain=domain, range=rng), legend=legend)


def bar_chart(
    df: pd.DataFrame,
    category: str,
    value: str = "n",
    color: str | None = None,
    colors: dict | None = None,
    horizontal: bool = True,
    sort=None,
    title: str | None = None,
    log: bool = False,
):
    """Counts per category; ``color`` names a column split into fixed-colour stacks."""
    df = df.assign(**{value: pd.to_numeric(df[value])})
    order = sort if sort is not None else ("-x" if horizontal else "-y")
    cat_enc = (alt.Y if horizontal else alt.X)(
        f"{category}:N", sort=order, title=None, axis=alt.Axis(labelAngle=0, labelLimit=180)
    )
    val_enc = (alt.X if horizontal else alt.Y)(
        f"sum({value}):Q", title=None, scale=alt.Scale(type="log") if log else alt.Undefined
    )
    tooltip = [alt.Tooltip(category), alt.Tooltip(f"sum({value}):Q", title="count", format=",")]
    enc = {"y": cat_enc, "x": val_enc} if horizontal else {"x": cat_enc, "y": val_enc}
    if color:
        # Inside the plot, in the corner the bars leave empty (largest bars first).
        corner = "bottom-right" if horizontal else "top-right"
        enc["color"] = _color(color, colors, df, corner)
        tooltip.insert(1, alt.Tooltip(color))
        mark = alt.Chart(df, title=title).mark_bar(cornerRadiusEnd=4)
    else:
        mark = alt.Chart(df, title=title).mark_bar(cornerRadiusEnd=4, color=palette_color(MAIN))
    n_cats = df[category].nunique()
    # Streamlit sizes the whole chart (title, axes, legend), so add room for them.
    height = (30 * n_cats if horizontal else 220) + 80
    st.altair_chart(mark.encode(**enc, tooltip=tooltip), width="stretch", height=height)


def histogram(
    df: pd.DataFrame,
    x_title: str | list[str],
    width: float,
    color: str | None = None,
    colors: dict | None = None,
    title: str | None = None,
    bar_color: str | None = None,
    share: bool = False,
):
    """Pre-binned histogram: ``df`` has columns ``bin`` (left edge) and ``n``.

    A list as ``x_title`` is one line per item. With ``color`` and ``share``, each group is a
    step line of its own distribution (% of the group's count) instead of a stacked bar, so a
    small group (PDBbind next to ChEMBL) is as visible as a large one."""
    df = df.assign(bin=pd.to_numeric(df["bin"]).astype(float), n=pd.to_numeric(df["n"]))
    df["bin_end"] = df["bin"] + width
    if color and share:
        _distribution(df, x_title, color, colors, title)
        return
    tooltip = [
        alt.Tooltip("bin:Q", title="from", format=",.4~f"),
        alt.Tooltip("bin_end:Q", title="to", format=",.4~f"),
        alt.Tooltip("n:Q", title="count", format=","),
    ]
    enc = dict(
        x=alt.X("bin:Q", bin="binned", title=x_title),
        x2="bin_end:Q",
        y=alt.Y("n:Q", title="count", stack="zero"),
        tooltip=tooltip,
    )
    if color:
        enc["color"] = _color(color, colors, df)
        tooltip.insert(0, alt.Tooltip(color))
        mark = alt.Chart(df, title=title).mark_bar(binSpacing=1)
    else:
        mark = alt.Chart(df, title=title).mark_bar(
            binSpacing=1, color=bar_color or palette_color(MAIN)
        )
    st.altair_chart(mark.encode(**enc), width="stretch", height=330 if color else 300)


def share_per_group(df: pd.DataFrame, color: str) -> pd.DataFrame:
    """Rows of a pre-binned histogram with ``share`` (% of the group's total), sorted, and one
    closing row per group at the last bin's end, so a step line covers the last bin too."""
    df = df.groupby([color, "bin", "bin_end"], as_index=False).n.sum()
    df["share"] = 100 * df.n / df.groupby(color).n.transform("sum")
    df = df.sort_values([color, "bin"])
    last = df.groupby(color, as_index=False).tail(1).copy()
    last["bin"] = last["bin_end"]
    last["n"] = 0  # the closing point carries no count of its own
    return pd.concat([df.assign(closing=False), last.assign(closing=True)], ignore_index=True)


def _distribution(
    df: pd.DataFrame, x_title, color: str, colors: dict | None, title: str | None
) -> None:
    data = share_per_group(df, color)
    totals = df.groupby(color).n.sum()
    data["group"] = data[color].map(lambda g: f"{g} ({totals[g]:,})")
    domain = (
        [d for d in colors if d in set(data[color])] if colors else sorted(data[color].unique())
    )
    labels = {g: f"{g} ({totals[g]:,})" for g in domain}
    scale = alt.Scale(
        domain=[labels[d] for d in domain],
        range=[colors[d] for d in domain] if colors else alt.Undefined,
    )
    legend = alt.Legend(orient="top", title=None, padding=4)
    base = alt.Chart(data, title=title).encode(
        x=alt.X("bin:Q", title=x_title),
        y=alt.Y("share:Q", title="% of source"),
        color=alt.Color("group:N", scale=scale, legend=legend),
    )
    line = base.mark_line(interpolate="step-after", strokeWidth=2)
    points = (
        base.transform_filter("!datum.closing")
        .mark_point(size=60, opacity=0)
        .encode(
            tooltip=[
                alt.Tooltip(f"{color}:N"),
                alt.Tooltip("bin:Q", title="from", format=",.4~f"),
                alt.Tooltip("bin_end:Q", title="to", format=",.4~f"),
                alt.Tooltip("share:Q", title="%", format=".2f"),
                alt.Tooltip("n:Q", title="count", format=","),
            ]
        )
    )
    st.altair_chart(line + points, width="stretch", height=330)
