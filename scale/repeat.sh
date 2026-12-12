#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=true
export OMP_PLACES=${OMP_PLACES:-'{0}:16:1'}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for m in tiled refine; do
    g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra "$m.cpp" -o "$work/$m"
done
echo trial,id,method,clear,sparse,dense,seconds,whole
for trial in 0 1 2; do
    for i in 3 6 12 17; do
        if [ $(((trial+i)%2)) = 0 ]; then methods='refine tiled'; else methods='tiled refine'; fi
        for m in $methods; do
            awk -v id="$i" '$1==id' inputs.txt | "$work/$m" | sed "s/^/$trial,/"
        done
    done
done
