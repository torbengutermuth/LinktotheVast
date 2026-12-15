#!/usr/bin/env bash
# Update the public explorer on the server (run on the server, after push_to_server.sh).
#
#   cd ~/LinktotheVast/explorer/deploy && ./update_server.sh [--keep-dumps]
#
# With dumps in deploy/dumps/ (linker.dump, optionally linker_public.sql.gz):
#   1. checks them against their .sha256 files;
#   2. stops the explorer, restores every dump (restore_databases.sh: each replaces its
#      database, then ANALYZE);
#   3. recreates roles, views and grants (setup_access.sh);
#   4. builds and starts the explorer, waits until every replica is healthy;
#   5. deletes the restored dumps (restore_databases.sh would restore them again next time),
#      unless --keep-dumps.
# Without dumps it only does 3 and 4 (a code update). Matomo and the users are not touched.
set -euo pipefail
cd "$(dirname "$0")"

keep=false
[[ ${1:-} == --keep-dumps ]] && keep=true
[[ -f .env ]] || { echo "deploy/.env is missing (cp .env.example .env and fill it in)" >&2; exit 1; }

shopt -s nullglob
dumps=(dumps/*.dump dumps/*.sql.gz)
step() { echo; echo "=== $(date '+%F %T') $*"; }

if [[ ${#dumps[@]} -gt 0 ]]; then
    step "checking ${dumps[*]}"
    for f in "${dumps[@]}"; do
        if [[ -f $f.sha256 ]]; then
            (cd dumps && sha256sum -c "$(basename "$f").sha256")
        else
            echo "no $f.sha256: not checked"
        fi
    done
    df -h / | tail -1

    step "stopping the explorer"
    docker compose up -d postgres
    docker compose stop explorer

    step "restoring (takes a while)"
    ./restore_databases.sh
else
    step "no dumps in deploy/dumps/: code update only"
fi

step "roles, views and grants"
docker compose up -d postgres
./setup_access.sh

step "building and starting"
docker compose up -d --build

step "waiting for the explorer"
healthy=false
for _ in $(seq 60); do
    states=$(docker compose ps --format '{{.Health}}' explorer)
    if [[ -n $states ]] && ! grep -qv '^healthy$' <<< "$states"; then
        healthy=true
        echo "healthy: $(wc -l <<< "$states") replica(s)"
        break
    fi
    sleep 5
done
$healthy || { echo "not healthy after 5 min: docker compose logs explorer" >&2; exit 1; }

if [[ ${#dumps[@]} -gt 0 ]] && ! $keep; then
    step "deleting the restored dumps"
    for f in "${dumps[@]}"; do rm -f "$f" "$f.sha256"; done
fi

step "done"
docker compose ps
