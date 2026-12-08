#!/usr/bin/env bash
# Roles, PDBbind-free views and grants for the explorer (sql/*.sql), on the server.
#
#   cd explorer/deploy && ./setup_access.sh
#
# Run after every restore. Reads the passwords and EXPLORER_DATABASES from deploy/.env.
set -euo pipefail
cd "$(dirname "$0")"
set -a; . ./.env; set +a

psql() { docker compose exec -T postgres psql -U linker -X -q -v ON_ERROR_STOP=1 "$@"; }

psql -d postgres \
    -v public_password="${EXPLORER_PUBLIC_PASSWORD:?}" \
    -v licensed_password="${EXPLORER_LICENSED_PASSWORD:?}" \
    -f - < sql/roles.sql
for db in ${EXPLORER_DATABASES//,/ }; do
    case $db in
        chembl_*) file=sql/chembl_access.sql ;;
        *) file=sql/linker_access.sql ;;
    esac
    echo "$db: $file"
    psql -d "$db" -f - < "$file"
done
