#!/usr/bin/env bash
# Roles, PDBbind-free views and grants for the explorer (sql/*.sql), on the server.
#
#   cd explorer/deploy && ./setup_access.sh
#
# Run after every restore. Reads the passwords, EXPLORER_DATABASES and EXPLORER_PUBLIC_DATABASES
# (shown=public copy, e.g. linker=linker_public) from deploy/.env. A public copy gets
# sql/public_db_access.sql, which refuses a database with PDBbind data.
set -euo pipefail
cd "$(dirname "$0")"
set -a; . ./.env; set +a

psql() { docker compose exec -T postgres psql -U linker -X -q -v ON_ERROR_STOP=1 "$@"; }

psql -d postgres \
    -v public_password="${EXPLORER_PUBLIC_PASSWORD:?}" \
    -v licensed_password="${EXPLORER_LICENSED_PASSWORD:?}" \
    -v connection_limit="${EXPLORER_ROLE_CONNECTION_LIMIT:-40}" \
    -f - < sql/roles.sql
for db in ${EXPLORER_DATABASES//,/ }; do
    echo "$db: sql/linker_access.sql"
    psql -d "$db" -f - < sql/linker_access.sql
done
public_copies=${EXPLORER_PUBLIC_DATABASES:-}  # optional
for pair in ${public_copies//,/ }; do
    db=${pair#*=}
    echo "$db: sql/public_db_access.sql (anonymous visitors of ${pair%%=*})"
    psql -d "$db" -f - < sql/public_db_access.sql
done
