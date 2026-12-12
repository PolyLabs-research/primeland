#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=true
export OMP_PLACES=${OMP_PLACES:-'{0}:16:1'}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for method in "$@"; do
    g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra "$method.cpp" -o "$work/$method"
    "$work/$method" <inputs.txt
done
