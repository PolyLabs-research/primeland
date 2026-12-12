#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} OMP_DYNAMIC=FALSE OMP_PROC_BIND=true
export OMP_PLACES=${OMP_PLACES:-'{0}:16:1'}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra -Wno-maybe-uninitialized "$1.cpp" -o "$work/test"
"$work/test" <"$2"
