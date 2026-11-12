#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo "usage: $0 <genome.fna> <out.gff3> <threads>" >&2
    exit 2
fi
here="$(cd "$(dirname "$0")" && pwd)"
exec "$here/orchid" "$1" "$2" "$3"
