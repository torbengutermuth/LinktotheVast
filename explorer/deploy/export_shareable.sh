#!/usr/bin/env bash
# Dump a linker database WITHOUT PDBbind, to share with others (workstation, repository
# compose.yaml).
#
#   explorer/deploy/export_shareable.sh OUTFILE.sql.gz [DATABASE]    # default: linker
#
# PDBbind may not be redistributed, so this dump holds exactly what anonymous visitors of the
# public explorer see: core, derived and ids through the PDBbind-free views of
# sql/linker_access.sql, plus pdb_staging, bindingdb_staging, uniprot_staging and the Alembic
# version. pdbbind_staging, the pub_* views and the roles are left out.
#
# No filtered copy of the database is needed (the full linker is ~31 GB): one psql session
# creates the views inside a REPEATABLE READ transaction, copies every table's rows out of
# them and rolls back, so the database is left as it was. The result is a plain SQL script
# (pg_dump's pre-data, COPY blocks, sequence values, pg_dump's post-data), gzip-compressed:
#
#   createdb linker_public
#   gunzip -c OUTFILE.sql.gz | psql -X -q -v ON_ERROR_STOP=1 -d linker_public
#
# Indexes and foreign keys come last (post-data), so a restore also checks that the filtered
# rows are consistent. Needs pigz on the host. Ship a README with it: the content is CC BY-SA
# 3.0 because of ChEMBL (example: data/backups/linker_public_2026.12_0022_2026-12-14/README.md).
set -euo pipefail

out=${1:?usage: export_shareable.sh OUTFILE.sql.gz [DATABASE]}
db=${2:-linker}
repo=$(cd "$(dirname "$0")/../.." && pwd)
views_sql="$repo/explorer/deploy/sql/linker_access.sql"
filtered=(core derived ids)                    # read through pub_<schema> views
whole=(pdb_staging bindingdb_staging uniprot_staging public)

dc() { docker compose -f "$repo/compose.yaml" exec -T postgres "$@"; }
q() { dc sh -c 'psql -U "$POSTGRES_USER" -X -q -At -v ON_ERROR_STOP=1 -d "$1" -c "$2"' _ "$db" "$1"; }
dump_section() {
    local args=()
    for s in "${filtered[@]}" "${whole[@]}"; do args+=(-n "$s"); done
    dc sh -c 'db=$1; shift; pg_dump -U "$POSTGRES_USER" --no-owner --no-privileges "$@" -d "$db"' \
        _ "$db" --section="$1" "${args[@]}" < /dev/null
}

# Every schema of the database must be known: a new one could hold PDBbind rows.
# Left out: PDBbind itself, the views, and the D19 cross-check (sample only, all sources).
known=" ${filtered[*]} ${whole[*]} pdbbind_staging pub_core pub_derived pub_ids registry "
for s in $(q "SELECT nspname FROM pg_namespace WHERE nspname !~ '^(pg_|information_schema$)'"); do
    [[ $known == *" $s "* ]] || { echo "unknown schema $s: decide whether it may be shared" >&2; exit 1; }
done

# The view definitions of linker_access.sql: everything between BEGIN; and the privileges.
views=$(awk '/^BEGIN;$/ {on = 1; next} /^-- -+ privileges/ {exit} on' "$views_sql")
[[ $views == *"CREATE VIEW pub_core.activity_entries"* ]] || {
    echo "could not find the view definitions in $views_sql" >&2; exit 1; }

# One COPY block per table; filtered schemas only through their pub_ view. A table without a
# view makes its \copy fail, so psql stops (ON_ERROR_STOP) and OUTFILE is not written.
filtered_in=$(printf "'%s'," "${filtered[@]}"); whole_in=$(printf "'%s'," "${whole[@]}")
tables=$(q "SELECT n.nspname || ' ' || c.relname || ' ' ||
                   string_agg(quote_ident(a.attname), ',' ORDER BY a.attnum)
            FROM pg_class c JOIN pg_namespace n ON n.oid = c.relnamespace
            JOIN pg_attribute a ON a.attrelid = c.oid AND a.attnum > 0 AND NOT a.attisdropped
                                AND a.attgenerated = ''
            WHERE c.relkind IN ('r', 'p') AND NOT c.relispartition
              AND n.nspname IN (${filtered_in}${whole_in%,})
            GROUP BY n.nspname, c.relname ORDER BY 1")
session=$'\\set ON_ERROR_STOP on\nBEGIN ISOLATION LEVEL REPEATABLE READ;\nSET LOCAL client_min_messages = warning;\n'"$views"$'\n'
while read -r schema table columns; do
    source="$schema.$table"
    [[ " ${filtered[*]} " == *" $schema "* ]] && source="pub_$schema.$table"
    session+="\\echo 'COPY $schema.$table ($columns) FROM stdin;'"$'\n'
    session+="\\copy (SELECT $columns FROM $source) TO STDOUT"$'\n'
    session+=$'\\echo \'\\\\.\'\n'
done <<< "$tables"
# Sequence values as in the database (IDs never reused, D20), then leave nothing behind.
session+="SELECT format('SELECT pg_catalog.setval(%L, %s, true);', quote_ident(schemaname) || '.'
                 || quote_ident(sequencename), last_value)
          FROM pg_sequences WHERE last_value IS NOT NULL
           AND schemaname IN (${filtered_in}${whole_in%,}) ORDER BY 1;"$'\n'
session+=$'ROLLBACK;\n'

mkdir -p "$(dirname "$out")"
echo "dumping $db without PDBbind -> $out"
{
    # A new database already has the schema public (only alembic_version is needed from it).
    dump_section pre-data | sed -e '/^CREATE SCHEMA public;$/d' -e '/^COMMENT ON SCHEMA public IS/d'
    printf '%s\n' "$session" | dc sh -c 'psql -U "$POSTGRES_USER" -X -q -At -d "$1" -f -' _ "$db"
    dump_section post-data
} | pigz -6 > "$out.part"
mv "$out.part" "$out"
ls -lh "$out"
