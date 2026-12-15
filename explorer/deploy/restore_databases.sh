#!/usr/bin/env bash
# Restore the dumps in deploy/dumps/ into the server's PostgreSQL (deploy/compose.yaml).
#
#   cd explorer/deploy && docker compose up -d postgres && ./restore_databases.sh
#
# Each <db>.dump replaces the database <db> (pg_restore --clean --create, which also restores
# database settings). Each <db>.sql.gz (a plain SQL script from export_shareable.sh, e.g.
# linker_public.sql.gz) replaces <db> by dropping it, creating it empty and running the script. Stop the explorer first when updating
# (docker compose stop explorer), then run setup_access.sh: roles keep their passwords, the
# grants and views are made again. Ends with ANALYZE (a restore has no statistics).
set -euo pipefail
cd "$(dirname "$0")"

shopt -s nullglob
dumps=(dumps/*.dump)
scripts=(dumps/*.sql.gz)
[[ ${#dumps[@]} -gt 0 || ${#scripts[@]} -gt 0 ]] || { echo "no dumps in deploy/dumps/" >&2; exit 1; }

for f in "${dumps[@]}"; do
    db=$(basename "$f" .dump)
    echo "restoring $db"
    docker compose exec -T postgres \
        pg_restore -U linker -d postgres --clean --if-exists --create --no-owner -j 4 "/dumps/$db.dump"
done

for f in "${scripts[@]}"; do
    db=$(basename "$f" .sql.gz)
    echo "restoring $db (plain SQL)"
    docker compose exec -T postgres dropdb -U linker --if-exists --force "$db"
    docker compose exec -T postgres createdb -U linker "$db"
    gunzip -c "$f" | docker compose exec -T postgres psql -U linker -X -q -v ON_ERROR_STOP=1 -d "$db" > /dev/null
done

# pg_restore copies no planner statistics: without ANALYZE the first queries plan blindly.
echo "analyzing"
docker compose exec -T postgres vacuumdb -U linker --all --analyze-only -j 4
