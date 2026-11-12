#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
g++ -O3 -DNDEBUG -std=c++17 -pthread "$here/orchid.cpp" -o "$here/orchid.tmp"
mv "$here/orchid.tmp" "$here/orchid"
