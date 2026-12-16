#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -f "$d/check"; rmdir "$d"' EXIT
g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off verify.cpp -o "$d/check"
OMP_NUM_THREADS=${1:-8} "$d/check"
