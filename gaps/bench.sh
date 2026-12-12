#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} OMP_DYNAMIC=FALSE OMP_PROC_BIND=true
export OMP_PLACES=${OMP_PLACES:-'{0}:16:1'}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -march=native -std=c++17 -Wall -Wextra -Wno-maybe-uninitialized -Wno-return-type -fopenmp bench.cpp -o "$tmp/bench"
"$tmp/bench" "$@"
