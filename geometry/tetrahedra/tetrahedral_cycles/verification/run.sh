#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -f "$d/verify"; rmdir "$d"' EXIT
bits=
case "${2:-32}" in
  32) ;;
  34) bits=-DEXTRA_PRECISION ;;
  *) echo "Choose 32 or 34 fractional bits" >&2; exit 1 ;;
esac
g++ $bits -std=c++17 -O3 -march=native -fopenmp \
    -fsanitize=signed-integer-overflow,shift,float-cast-overflow \
    -fno-sanitize-recover=all -ffp-contract=off verify.cpp -o "$d/verify"
OMP_NUM_THREADS=${1:-9} "$d/verify"
