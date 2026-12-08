"""Tables & SQL: browse any table of any database, or run read-only SQL.

On a public explorer, anonymous visitors browse what their role may read (the PDBbind-free
pub_core / pub_derived views, staging, ChEMBL) with column filters only; free SQL and the
free WHERE condition need a login."""

from __future__ import annotations

import time

import streamlit as st
from sqlalchemy import exc

from common import databases, licensed, query, run, show_table, sidebar

linker_db, _ = sidebar()
st.title("Tables & SQL")

dbs = databases()
if licensed():
    browse, sql_tab = st.tabs(["Browse a table", "SQL"])
else:
    browse, sql_tab = st.container(), None
    st.caption(
        "core and derived appear as pub_core and pub_derived: the same tables without PDBbind "
        "rows. Free SQL needs a login (sidebar)."
    )


def quote(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


with browse:
    c = st.columns([1, 1, 2])
    db = c[0].selectbox("Database", dbs, index=dbs.index(linker_db), key="tb_db")
    tables = query(
        db,
        """
        SELECT n.nspname AS schema, c.relname AS table,
               greatest(c.reltuples, 0)::bigint AS approx_rows
        FROM pg_class c JOIN pg_namespace n ON n.oid = c.relnamespace
        WHERE c.relkind IN ('r', 'v', 'm', 'p')
          AND n.nspname NOT IN ('pg_catalog', 'information_schema') AND n.nspname NOT LIKE 'pg_%'
          AND has_schema_privilege(n.oid, 'USAGE') AND has_table_privilege(c.oid, 'SELECT')
        ORDER BY 1, 2
        """,
    )
    schemas = tables.schema.unique().tolist()
    preferred = [x for x in ("core", "pub_core") if x in schemas]
    default_schema = schemas.index(preferred[0]) if preferred else 0
    schema = c[1].selectbox("Schema", schemas, index=default_schema, key=f"tb_schema_{db}")
    in_schema = tables[tables.schema == schema]
    labels = [f"{r.table}  (~{r.approx_rows:,})" for r in in_schema.itertuples()]
    table = in_schema.table.iloc[
        c[2].selectbox(
            "Table",
            range(len(labels)),
            format_func=labels.__getitem__,
            key=f"tb_table_{db}_{schema}",
        )
    ]

    cols = query(
        db,
        """SELECT column_name, data_type FROM information_schema.columns
           WHERE table_schema = :s AND table_name = :t ORDER BY ordinal_position""",
        {"s": schema, "t": table},
    )
    with st.expander(f"Columns ({len(cols)})"):
        st.dataframe(cols, hide_index=True)

    c = st.columns([2, 1, 2, 2])
    col = c[0].selectbox("Filter column", ["(none)", *cols.column_name], key="tb_fcol")
    op = c[1].selectbox(
        "Operator",
        ["=", "contains", "starts with", ">", "<", "is null", "is not null"],
        key="tb_op",
    )
    val = c[2].text_input("Value", key="tb_val")
    order = c[3].selectbox("Order by", ["(none)", *cols.column_name], key="tb_order")
    c = st.columns([4, 1, 1, 1, 1])
    raw_where = (
        c[0].text_input(
            "Extra WHERE condition (SQL)", key="tb_where", placeholder="e.g. source = 'bindingdb'"
        )
        if licensed()
        else ""
    )
    desc = c[1].checkbox("Descending", key="tb_desc")
    page_size = c[2].selectbox("Rows", [25, 50, 100, 250, 500], index=2, key="tb_size")
    page = c[3].number_input("Page", 1, 10_000_000, 1, key="tb_page")
    draw = c[4].checkbox("Draw molecules", True, key="tb_draw")

    where, params = [], {}
    if col != "(none)":
        qc = quote(col)
        if op == "is null":
            where.append(f"{qc} IS NULL")
        elif op == "is not null":
            where.append(f"{qc} IS NOT NULL")
        elif val:
            if op == "contains":
                where.append(f"{qc}::text ILIKE :v")
                params["v"] = f"%{val}%"
            elif op == "starts with":
                where.append(f"{qc}::text LIKE :v")
                params["v"] = f"{val}%"
            else:
                # Compare as text unless the column is numeric, so '=' works on any type.
                numeric = cols.set_index("column_name").data_type[col] in (
                    "integer",
                    "bigint",
                    "smallint",
                    "numeric",
                    "double precision",
                    "real",
                )
                where.append(f"{qc} {op} :v" if numeric else f"{qc}::text {op} :v")
                params["v"] = float(val) if numeric else val
    if raw_where.strip():
        where.append(f"({raw_where})")
    where_sql = f"WHERE {' AND '.join(where)}" if where else ""
    order_sql = f"ORDER BY {quote(order)} {'DESC' if desc else 'ASC'}" if order != "(none)" else ""
    sql = (
        f"SELECT * FROM {quote(schema)}.{quote(table)} {where_sql} {order_sql} "
        f"LIMIT {int(page_size)} OFFSET {(int(page) - 1) * int(page_size)}"
    )
    st.code(sql, language="sql", wrap_lines=True)
    try:
        df = run(db, sql, params)
    except exc.DBAPIError as e:
        st.error(str(e.orig).strip())
    else:
        st.caption(f"{len(df)} rows on page {page}")
        show_table(df, draw=draw, key="tb_rows", height=650)
    if st.button("Count matching rows", key="tb_count"):
        with st.spinner("Counting …"):
            n = run(db, f"SELECT count(*) FROM {quote(schema)}.{quote(table)} {where_sql}", params)
        st.write(f"{int(n.iat[0, 0]):,} rows")

if sql_tab is not None:
    with sql_tab:
        c = st.columns([1, 1, 1])
        db = c[0].selectbox("Database", dbs, index=dbs.index(linker_db), key="sql_db")
        max_rows = c[1].number_input("Max rows", 10, 100_000, 1000, step=500, key="sql_max")
        draw = c[2].checkbox("Draw molecules", True, key="sql_draw")
        sql = st.text_area(
            "Read-only SQL",
            height=180,
            key="sql_text",
            placeholder="SELECT pdb_id, comp_id, chembl_activity_id "
            "FROM derived.entry_link_details WHERE is_best_link LIMIT 20",
        )
        st.caption(
            "Sessions are read-only with a 5-minute statement timeout. ChEMBL tables are found "
            "without a schema prefix (the database's search_path covers its topic schemas)."
        )
        if st.button("Run", type="primary", key="sql_run") and sql.strip():
            start = time.time()
            try:
                df = run(db, sql, max_rows=int(max_rows))
            except exc.DBAPIError as e:
                st.error(str(e.orig).strip())
            else:
                st.caption(f"{len(df)} rows in {time.time() - start:.1f} s")
                show_table(df, draw=draw, key="sql_rows", height=650)
