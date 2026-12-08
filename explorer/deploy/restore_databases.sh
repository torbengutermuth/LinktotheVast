#!/usr/bin/env bash
# Restore the dumps in deploy/dumps/ into the server's PostgreSQL (deploy/compose.yaml).
#
#   cd explorer/deploy && docker compose up -d postgres && ./restore_databases.sh
#
# Each <db>.dump replaces the database <db> (pg_restore --clean --create, which also restores
# database settings such as ChEMBL's search_path). Stop the explorer first when updating
# (docker compose stop explorer), then run setup_access.sh: roles keep their passwords, the
# grants and views are made again.
set -euo pipefail
cd "$(dirname "$0")"

shopt -s nullglob
dumps=(dumps/*.dump)
[[ ${#dumps[@]} -gt 0 ]] || { echo "no dumps in deploy/dumps/" >&2; exit 1; }

for f in "${dumps[@]}"; do
    db=$(basename "$f" .dump)
    echo "restoring $db"
    docker compose exec -T postgres \
        pg_restore -U linker -d postgres --clean --if-exists --create --no-owner -j 4 "/dumps/$db.dump"
done
