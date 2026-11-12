#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo 'Usage: run.sh manifest.tsv out.fa threads' >&2
  exit 2
fi
root=$(cd -- "$(dirname -- "$0")" && pwd)
export OMP_NUM_THREADS="$3"
export OMP_DYNAMIC=FALSE
exec "$root/assembler" "$1" "$2" "$3"
