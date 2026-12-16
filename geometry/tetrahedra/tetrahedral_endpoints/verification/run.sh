#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -f "$d/verify"; rmdir "$d"' EXIT
g++ -std=c++17 -O3 -march=native -fopenmp \
    -fsanitize=signed-integer-overflow,shift,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off verify.cpp -o "$d/verify"
OMP_NUM_THREADS=${1:-9} "$d/verify"
