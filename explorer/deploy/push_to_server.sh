#!/usr/bin/env bash
# Copy the explorer and a database dump to the public server (run on the workstation).
#
#   explorer/deploy/push_to_server.sh [--host link] [--dump DIR] [--public-copy DIR]
#
#   --host HOST         ssh host of the server (default: link)
#   --dump DIR          a backup folder with linker.dump (+ .sha256), from export_databases.sh;
#                       without it only the code is copied
#   --public-copy DIR   a folder with linker_public.sql.gz (+ .sha256), from export_shareable.sh,
#                       for EXPLORER_PUBLIC_DATABASES=linker=linker_public (needs ~30 GB more
#                       disk on the server)
#
# Then, on the server: cd ~/LinktotheVast/explorer/deploy && ./update_server.sh
#
# Only the dump files themselves are sent, never a whole backup folder: those also hold the
# file export with PDBbind data. The server's own files are left alone: deploy/.env,
# deploy/dumps/, deploy/legal/privacy.md (and Python caches, virtual environments).
set -euo pipefail

host=link
dump_dir=
public_dir=
while [[ $# -gt 0 ]]; do
    case $1 in
        --host) host=$2; shift 2 ;;
        --dump) dump_dir=$2; shift 2 ;;
        --public-copy) public_dir=$2; shift 2 ;;
        -h|--help) sed -n '2,17p' "$0"; exit 0 ;;
        *) echo "unknown argument $1" >&2; exit 1 ;;
    esac
done
repo=$(cd "$(dirname "$0")/../.." && pwd)
remote=LinktotheVast/explorer

files=()
if [[ -n $dump_dir ]]; then
    files+=("$dump_dir/linker.dump" "$dump_dir/linker.dump.sha256")
fi
if [[ -n $public_dir ]]; then
    files+=("$public_dir/linker_public.sql.gz" "$public_dir/linker_public.sql.gz.sha256")
fi
for f in "${files[@]}"; do
    [[ -f $f ]] || { echo "missing $f" >&2; exit 1; }
done

echo "== code -> $host:$remote/"
rsync -az \
    --exclude '.venv/' --exclude '__pycache__/' --exclude '.pytest_cache/' \
    --exclude '/deploy/.env' --exclude '/deploy/dumps/' --exclude '/deploy/legal/privacy.md' \
    "$repo/explorer/" "$host:$remote/"

if [[ ${#files[@]} -gt 0 ]]; then
    echo "== dumps -> $host:$remote/deploy/dumps/"
    ssh "$host" "mkdir -p $remote/deploy/dumps && df -h ~ | tail -1"
    rsync -av --progress --partial "${files[@]}" "$host:$remote/deploy/dumps/"
fi

echo
echo "Done. On the server:  ssh $host, then  cd ~/$remote/deploy && ./update_server.sh"
