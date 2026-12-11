#!/usr/bin/env bash
# Dump the databases the public explorer serves, on the workstation (repository compose.yaml).
#
#   explorer/deploy/export_databases.sh OUTDIR [DATABASE ...]    # default: linker
#
# One custom-format dump per database (OUTDIR/<db>.dump), for restore_databases.sh on the
# server. linker is ~31 GB in the database (2026-12-11), the dump about 2.5 GB: check the
# free space of OUTDIR first. No ChEMBL database is needed: the explorer reads ChEMBL's names
# and salt forms from linker (core.activity_chembl_molecules, built by build activity).
#
# The linker dump CONTAINS PDBbind data (logged-in users see it), and PDBbind may not be
# redistributed: copy it only to the server (scp/rsync over ssh), never to a shared place.
# The pub_ views are left out; setup_access.sh recreates them on the server.
set -euo pipefail

out=${1:?usage: export_databases.sh OUTDIR [DATABASE ...]}
shift
if [[ $# -gt 0 ]]; then databases=("$@"); else databases=(linker); fi
repo=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$out"

for db in "${databases[@]}"; do
    echo "dumping $db -> $out/$db.dump"
    docker compose -f "$repo/compose.yaml" exec -T postgres \
        sh -c 'pg_dump -U "$POSTGRES_USER" -Fc -Z 6 -N pub_core -N pub_derived -N pub_ids -d "$1"' _ "$db" \
        > "$out/$db.dump.part"
    mv "$out/$db.dump.part" "$out/$db.dump"
done
ls -lh "$out"
